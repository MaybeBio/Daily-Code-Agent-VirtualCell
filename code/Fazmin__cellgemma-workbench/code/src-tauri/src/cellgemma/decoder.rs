//! Stage 2 `ExpressionDecoder`: a small per-dataset MLP that maps CellGemma's ranked
//! +GENE / -GENE output to continuous residuals. Ported line-for-line from the model
//! card's PyTorch reference (eval mode), computed in f32 like torch.

use safetensors::{Dtype, SafeTensors};
use serde::Deserialize;

use crate::error::{AppError, Result};

const BN_EPS: f32 = 1e-5; // torch.nn.BatchNorm1d default
const EPS: f32 = 1e-6;
const MAX_EXP_ARG: f32 = 88.0;
/// Task one-hot used for inference: `[0.0]*7 + [1.0]` (mean_global residual task).
const TASK_ONE_HOT: [f32; 8] = [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0];

#[derive(Debug, Deserialize)]
pub struct DecoderConfig {
    pub input_dim: usize,
    pub hidden_dims: Vec<usize>,
}

struct Linear {
    w: Vec<f32>, // [out, in] row-major (torch layout)
    b: Vec<f32>,
    n_in: usize,
    n_out: usize,
}

impl Linear {
    fn forward(&self, x: &[f32], out: &mut Vec<f32>) {
        out.clear();
        for o in 0..self.n_out {
            let row = &self.w[o * self.n_in..(o + 1) * self.n_in];
            let mut acc = 0f32;
            for (wi, xi) in row.iter().zip(x) {
                acc += wi * xi;
            }
            out.push(acc + self.b[o]);
        }
    }
}

pub struct ExpressionDecoder {
    bn_scale: Vec<f32>, // weight / sqrt(var + eps)
    bn_shift: Vec<f32>, // bias - mean * scale
    hidden: Vec<Linear>,
    head: Linear,
    width: usize, // input_dim + 1
}

fn tensor_f32(st: &SafeTensors, name: &str) -> Result<(Vec<f32>, Vec<usize>)> {
    let t = st.tensor(name).map_err(|e| AppError::msg(format!("decoder tensor {name}: {e}")))?;
    let data = t.data();
    let v = match t.dtype() {
        Dtype::F32 => data.chunks_exact(4).map(|c| f32::from_le_bytes([c[0], c[1], c[2], c[3]])).collect(),
        Dtype::F64 => data
            .chunks_exact(8)
            .map(|c| f64::from_le_bytes([c[0], c[1], c[2], c[3], c[4], c[5], c[6], c[7]]) as f32)
            .collect(),
        Dtype::BF16 => data.chunks_exact(2).map(|c| f32::from_bits((u16::from_le_bytes([c[0], c[1]]) as u32) << 16)).collect(),
        other => return Err(AppError::msg(format!("decoder tensor {name}: unsupported dtype {other:?}"))),
    };
    Ok((v, t.shape().to_vec()))
}

impl ExpressionDecoder {
    pub fn from_bytes(config_json: &str, weights: &[u8]) -> Result<Self> {
        let cfg: DecoderConfig = serde_json::from_str(config_json)?;
        if cfg.input_dim != 4 + TASK_ONE_HOT.len() {
            return Err(AppError::msg(format!("decoder: unsupported input_dim {}", cfg.input_dim)));
        }
        let st =SafeTensors::deserialize(weights).map_err(|e| AppError::msg(format!("decoder weights: {e}")))?;
        let width = cfg.input_dim + 1;

        let (w, _) = tensor_f32(&st, "bn0.weight")?;
        let (b, _) = tensor_f32(&st, "bn0.bias")?;
        let (mean, _) = tensor_f32(&st, "bn0.running_mean")?;
        let (var, _) = tensor_f32(&st, "bn0.running_var")?;
        if w.len() != width {
            return Err(AppError::msg(format!("decoder: bn0 width {} != {width}", w.len())));
        }
        let bn_scale: Vec<f32> = (0..width).map(|i| w[i] / (var[i] + BN_EPS).sqrt()).collect();
        let bn_shift: Vec<f32> = (0..width).map(|i| b[i] - mean[i] * bn_scale[i]).collect();

        // nn.Sequential(bn0, [Linear, ReLU]*, Linear): linears sit at odd indices.
        let mut layers = Vec::new();
        let mut n_in = width;
        for (i, &h) in cfg.hidden_dims.iter().chain(std::iter::once(&1)).enumerate() {
            let idx = 1 + 2 * i;
            let (w, shape) = tensor_f32(&st, &format!("mlp.{idx}.weight"))?;
            let (b, _) = tensor_f32(&st, &format!("mlp.{idx}.bias"))?;
            if shape != [h, n_in] {
                return Err(AppError::msg(format!("decoder: mlp.{idx} shape {shape:?}, expected [{h}, {n_in}]")));
            }
            layers.push(Linear { w, b, n_in, n_out: h });
            n_in = h;
        }
        let head = layers.pop().expect("at least one layer");
        Ok(Self { bn_scale, bn_shift, hidden: layers, head, width })
    }

    /// One row: `features` (input_dim) and the control value fed to the decoder
    /// (the reference passes the mean-shift *baseline* here).
    fn forward_one(&self, features: &[f32], ctrl: f32, a: &mut Vec<f32>, b: &mut Vec<f32>) -> f32 {
        a.clear();
        a.extend_from_slice(features);
        a.push(ctrl);
        for i in 0..self.width {
            a[i] = a[i] * self.bn_scale[i] + self.bn_shift[i];
        }
        for layer in &self.hidden {
            layer.forward(a, b);
            for v in b.iter_mut() {
                *v = v.max(0.0);
            }
            std::mem::swap(a, b);
        }
        self.head.forward(a, b);
        let x = b[0];

        let ctrl_safe = ctrl - if x >= 0.0 { EPS } else { -EPS };
        let exp_term = (x / ctrl_safe).min(MAX_EXP_ARG);
        let neg_delta = ctrl_safe * (exp_term.exp() - 1.0);
        (if x > 0.0 { x } else { neg_delta }) + EPS
    }

    /// Residual per listed gene, in the order given (mirrors `reconstruct` in the model card).
    /// `up` / `down` are dataset gene indices in model output order (duplicates kept).
    pub fn residuals(&self, up: &[usize], down: &[usize], baseline: &[f32]) -> Vec<(usize, f32)> {
        let (n_up, n_down) = (up.len() as f32, down.len() as f32);
        let mut out = Vec::with_capacity(up.len() + down.len());
        let (mut a, mut b) = (Vec::with_capacity(64), Vec::with_capacity(64));
        let mut feat = [0f32; 12];
        for (is_up, list) in [(1.0f32, up), (0.0f32, down)] {
            for (rank, &idx) in list.iter().enumerate() {
                feat[0] = is_up;
                feat[1] = rank as f32;
                feat[2] = n_up;
                feat[3] = n_down;
                feat[4..].copy_from_slice(&TASK_ONE_HOT);
                out.push((idx, self.forward_one(&feat, baseline[idx], &mut a, &mut b)));
            }
        }
        out
    }
}
