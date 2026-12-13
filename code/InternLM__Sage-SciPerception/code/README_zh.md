<h1 align="center">书生·元征</h1>
<p align="center"><strong>Sage-SciPerception · 让大模型感知科学数据</strong></p>
<p align="center">标准化科学表征、轻量投影模块、语言底座注入与可复现评测，将晶体、谱图、生物序列与生理信号接入语言模型。</p>

<p align="center">
  <a href="https://pypi.org/project/scipkit/"><img src="https://img.shields.io/pypi/v/scipkit?style=flat&amp;labelColor=4B5563&amp;color=00866F" alt="PyPI scipkit"></a>
  <a href="https://internlm.github.io/Sage-SciPerception/zh/modalities/"><img src="https://img.shields.io/badge/%E6%A8%A1%E6%80%81-9%20%E7%B1%BB%20(10%20%E4%BB%BB%E5%8A%A1)-00866F?style=flat&amp;labelColor=4B5563" alt="支持模态"></a>
  <a href="https://internlm.github.io/Sage-SciPerception/zh/"><img src="https://img.shields.io/badge/%E6%96%87%E6%A1%A3-%E5%AE%98%E7%BD%91-00866F?style=flat&amp;labelColor=4B5563" alt="文档站"></a>
  <a href="https://huggingface.co/internlm/Sage-SciPerception"><img src="https://img.shields.io/badge/%F0%9F%A4%97-%E6%A8%A1%E5%9E%8B%E6%9D%83%E9%87%8D-00866F?style=flat&amp;labelColor=4B5563" alt="Hugging Face 权重"></a>
  <a href="https://huggingface.co/datasets/internlm/Sage-SciPerception-Training"><img src="https://img.shields.io/badge/%F0%9F%A4%97-%E8%AE%AD%E7%BB%83%E6%A0%B7%E4%BE%8B-00866F?style=flat&amp;labelColor=4B5563" alt="训练样例"></a>
  <a href="https://github.com/InternLM/Sage-SciPerception/actions/workflows/ci.yml"><img src="https://img.shields.io/github/actions/workflow/status/InternLM/Sage-SciPerception/ci.yml?branch=main&amp;style=flat&amp;labelColor=4B5563&amp;label=CI" alt="CI 状态"></a>
  <a href="https://github.com/InternLM/Sage-SciPerception/blob/HEAD/LICENSE"><img src="https://img.shields.io/badge/License-Apache_2.0-6B7280?style=flat&amp;labelColor=4B5563" alt="Apache 2.0 许可证"></a>
  <a href="https://github.com/InternLM/Sage-SciPerception/blob/HEAD/pyproject.toml"><img src="https://img.shields.io/badge/Python-3.12%2B-6B7280?style=flat&amp;logo=python&amp;logoColor=FFD43B&amp;labelColor=4B5563" alt="Python 3.12+"></a>
</p>

<p align="center">
  <a href="https://internlm.github.io/Sage-SciPerception/zh/modalities/">支持模态</a> ·
  <a href="https://internlm.github.io/Sage-SciPerception/zh/">文档站</a> ·
  <a href="#快速开始">快速开始</a> ·
  <a href="#评测结果">评测结果</a> ·
  <a href="https://github.com/InternLM/Sage-SciPerception/blob/HEAD/CONTRIBUTING.md">参与贡献</a> ·
  <a href="https://github.com/InternLM/Sage-SciPerception/issues">Roadmap 与 Issue</a> ·
  <a href="https://github.com/InternLM/Sage-SciPerception/blob/HEAD/README.md">English</a>
</p>

<p align="center">
  <img src="https://github.com/InternLM/Sage-SciPerception/raw/HEAD/assets/branding/sage-sciprojector-hero-zh.png" alt="书生在科学花园中探索分子、核酸、晶格与谱图表征。" width="640">
</p>

书生·元征（Sage-SciPerception）将“科学模态接入大模型”抽象并标准化为四个正交接缝：

| 接缝 | 接口与规范 | 标准化内容 |
| --- | --- | --- |
| **1. `Encoder`（科学输入）** | `sage-training-data-v1` / `FeatureCache` | 统一变长状态（`nodes`、`offsets`）、离散通道（`modality.npy`）与科学读出侧通道（`side.npy`） |
| **2. `Projector`（跨模态桥）** | `sage-projector-v1`（`modeling_projector.py`） | 轻量化 `.safetensors` + `config.json` 组件规范，支持热插拔、严格加载与共享导出 |
| **3. `Backbone`（底座注入）** | `ProjectorSession` / `prompt_embeds` | 不改推理与训练引擎源码，经 `/v1/completions` `prompt_embeds` 与 XTuner 注入科学向量 |
| **4. `Task / Verifier`（评测与奖励）** | `EvalKit`（`EvalDataset`、`scip eval`） | 版本化冻结保留集协议、可断点续跑的 `run_id` 日志与纯 CPU 确定性打分 / RL 奖励 |

## 最新动态

- **2026-12（`v0.2.2`）**：新增第 10 项任务 / 第 9 类模态 **`sc-rna/hpancreas`**（B0 scGPT 读出与 side-only 投影模块：11 类 Macro-F1 **79.73%**、准确率 **94.93%**）、纯 PyTorch 客户端 [`examples/hpancreas/`](https://github.com/InternLM/Sage-SciPerception/blob/HEAD/examples/hpancreas/README.md) 及单节点 EP8 冻结 FP8 训练配方（`trainkit`）；全量 10 模态镜像与 B0 编码器权重暂托管于 [`yuhangzang/Sage-SciPerception`](https://huggingface.co/yuhangzang/Sage-SciPerception)。
- **2026-12（`v0.2.1`）**：发布 PyPI 包 **`scipkit`**（`pip install scipkit`、统一 `scip` 命令入口）、泛化支持非 GLM 底座的 **`ProjectorSession`**、全九模态通用示例 [`examples/vllm_projector.py`](https://github.com/InternLM/Sage-SciPerception/blob/HEAD/examples/vllm_projector.py) 与官网[支持模态总览](https://internlm.github.io/Sage-SciPerception/zh/modalities/)。
- **2026-11**：公开全部 9 项 `EvalKit` 基准评测、统一 `TrainKit` 配方及 [Hugging Face 训练样例切片](https://huggingface.co/datasets/internlm/Sage-SciPerception-Training)。

## 示例展示

<table width="100%">
  <tr>
    <td width="50%" align="center">
      <img src="https://github.com/InternLM/Sage-SciPerception/raw/HEAD/assets/spectra-zh.gif" alt="三谱联合输入、流式解析与预测的分子结构。" width="100%"><br>
      <b>三谱联合 → 分子结构</b><br>
      <sub>红外、拉曼与紫外—可见光谱，配合流式解析和历史预测回放。</sub>
    </td>
    <td width="50%" align="center">
      <img src="https://github.com/InternLM/Sage-SciPerception/raw/HEAD/assets/protein-zh.gif" alt="蛋白质序列位置与界面参考标注。" width="100%"><br>
      <b>蛋白质界面位点</b><br>
      <sub>序列位置与逐残基界面参考标注。</sub>
    </td>
  </tr>
  <tr>
    <td width="50%" align="center">
      <img src="https://github.com/InternLM/Sage-SciPerception/raw/HEAD/assets/crystal-zh.gif" alt="晶体几何结构及其形成能参考值。" width="100%"><br>
      <b>晶体结构与形成能</b><br>
      <sub>原子几何结构与材料性质参考值。</sub>
    </td>
    <td width="50%" align="center">
      <img src="https://github.com/InternLM/Sage-SciPerception/raw/HEAD/assets/rna-iterations-zh.gif" alt="RNA 接入方案实验与评测反馈回放。" width="100%"><br>
      <b>RNA 接入方案迭代</b><br>
      <sub>根据实验反馈修订接入方案。</sub>
    </td>
  </tr>
</table>

## 快速开始

通过 PyPI 安装 `scipkit`（或从源码执行 `pip install -e ".[infer]"`），检查本地环境并下载验证任务权重：

```bash
pip install "scipkit[infer]"   # 若仅做 CPU 评分与排查：pip install scipkit

scip doctor
scip list
scip download glm-5.3-flash/cif/jarvis --local-dir ./checkpoints
```

```python
from load_projector import load_projector

projector, config = load_projector(
    "checkpoints/projectors/glm-5.3-flash/cif/jarvis", device="cpu"
)
print(config["task"], sum(p.numel() for p in projector.parameters()), config["output_dim"])
# cif/jarvis 4314304 4096
```

## 文档与指南

| 主题 | 文档站页面 | 仓库入口 |
|---|---|---|
| 支持模态 | [模态总览](https://internlm.github.io/Sage-SciPerception/zh/modalities/) | 按学科浏览 9 类模态介绍、常见数据与实测效果（10 项任务） |
| 快速开始 | [快速开始](https://internlm.github.io/Sage-SciPerception/zh/docs/start/) | [`load_projector.py`](https://github.com/InternLM/Sage-SciPerception/blob/HEAD/load_projector.py)、[`modeling_projector.py`](https://github.com/InternLM/Sage-SciPerception/blob/HEAD/modeling_projector.py) |
| 通过 vLLM 推理 | [推理指南](https://internlm.github.io/Sage-SciPerception/zh/docs/guides/inference/) | [`examples/README.md`](https://github.com/InternLM/Sage-SciPerception/blob/HEAD/examples/README.md)、[`examples/vllm_projector.py`](https://github.com/InternLM/Sage-SciPerception/blob/HEAD/examples/vllm_projector.py)、[`examples/vllm_cif.py`](https://github.com/InternLM/Sage-SciPerception/blob/HEAD/examples/vllm_cif.py) |
| 训练投影模块 | [训练指南](https://internlm.github.io/Sage-SciPerception/zh/docs/guides/training/) | [`trainkit/README.md`](https://github.com/InternLM/Sage-SciPerception/blob/HEAD/trainkit/README.md) · [训练样例](https://huggingface.co/datasets/internlm/Sage-SciPerception-Training) |
| 评测 | [评测指南](https://internlm.github.io/Sage-SciPerception/zh/docs/guides/evaluation/) | [`evalkit/`](https://github.com/InternLM/Sage-SciPerception/blob/HEAD/evalkit)、[`examples/neu06/README.md`](https://github.com/InternLM/Sage-SciPerception/blob/HEAD/examples/neu06/README.md) |
| 教程 | [完整教程](https://internlm.github.io/Sage-SciPerception/zh/book/) | 端到端实操与[全模态推理示例章节](https://internlm.github.io/Sage-SciPerception/zh/book/06-inference-examples/) |

## 评测结果

得分来自各任务选定 checkpoint 的生成答案。每个任务页列出对应的科学编码器、`scientific_inputs` 与训练步数。

| 榜单 / 任务 | 指标 ↑ | 得分 | 权重 | 评测 |
|---|---|---:|---|---|
| [JARVIS-DFT](https://internlm.github.io/Sage-SciPerception/zh/docs/tasks/cif-jarvis/)<br>形成能预测 | MAD/MAE | **15.03** | [文件](https://huggingface.co/internlm/Sage-SciPerception/tree/main/projectors/glm-5.3-flash/cif/jarvis) | [`llm4mat-jarvis`](https://github.com/InternLM/Sage-SciPerception/blob/HEAD/evalkit/README.md#registered-datasets) |
| [MPBind](https://internlm.github.io/Sage-SciPerception/zh/docs/tasks/protein-seq-mpbind/)<br>PPI 界面位点 | 逐蛋白 F1（%） | **61.12** | [文件](https://huggingface.co/internlm/Sage-SciPerception/tree/main/projectors/glm-5.3-flash/protein-seq/mpbind) | [`mpbind-ba1`](https://github.com/InternLM/Sage-SciPerception/blob/HEAD/evalkit/README.md#registered-datasets) |
| [QM9S](https://internlm.github.io/Sage-SciPerception/zh/docs/tasks/spectra-qm9s/)<br>分子结构识别 | Acc@1（%） | **49.75** | [文件](https://huggingface.co/internlm/Sage-SciPerception/tree/main/projectors/glm-5.3-flash/spectra/qm9s) | [`qm9s-allspectra`](https://github.com/InternLM/Sage-SciPerception/blob/HEAD/evalkit/README.md#registered-datasets) |
| [SciTS PHU01](https://internlm.github.io/Sage-SciPerception/zh/docs/tasks/ecg-phu01/)<br>心电分类 | 宏平均 F1（%） | **71.53** | [文件](https://huggingface.co/internlm/Sage-SciPerception/tree/main/projectors/glm-5.3-flash/ecg/phu01) | [`scits-phu01`](https://github.com/InternLM/Sage-SciPerception/blob/HEAD/evalkit/README.md#registered-datasets) |
| [GUE splice](https://internlm.github.io/Sage-SciPerception/zh/docs/tasks/dna-splice/)<br>剪接位点分类 | MCC（%） | **87.87** | [文件](https://huggingface.co/internlm/Sage-SciPerception/tree/main/projectors/glm-5.3-flash/dna/splice) | [`gue-splice`](https://github.com/InternLM/Sage-SciPerception/blob/HEAD/evalkit/README.md#registered-datasets) |
| [SciTS NEU06](https://internlm.github.io/Sage-SciPerception/zh/docs/tasks/eeg-neu06/)<br>睡眠分期 | 宏平均 F1（%） | **72.01** | [文件](https://huggingface.co/internlm/Sage-SciPerception/tree/main/projectors/glm-5.3-flash/eeg/neu06) | [`scits-neu06`](https://github.com/InternLM/Sage-SciPerception/blob/HEAD/evalkit/README.md#registered-datasets) · [NEU06 指南](https://github.com/InternLM/Sage-SciPerception/blob/HEAD/examples/neu06/README.md) |
| [BEACON ncRNA](https://internlm.github.io/Sage-SciPerception/zh/docs/tasks/rna-ncrna/)<br>RNA 家族分类 | 准确率（%） | **97.35** | [文件](https://huggingface.co/internlm/Sage-SciPerception/tree/main/projectors/glm-5.3-flash/rna/ncrna) | [`beacon-ncrna`](https://github.com/InternLM/Sage-SciPerception/blob/HEAD/evalkit/README.md#registered-datasets) |
| [SimXRD OL](https://internlm.github.io/Sage-SciPerception/zh/docs/tasks/xrd-simxrd/)<br>晶系分类 | 准确率（%） | **63.60** | [文件](https://huggingface.co/internlm/Sage-SciPerception/tree/main/projectors/glm-5.3-flash/xrd/simxrd) | [`simxrd-ol`](https://github.com/InternLM/Sage-SciPerception/blob/HEAD/evalkit/README.md#registered-datasets) |
| [ATOM3D PSR](https://internlm.github.io/Sage-SciPerception/zh/docs/tasks/protein-struct-psr/)<br>蛋白质结构排序 | Spearman（%） | **35.36** | [文件](https://huggingface.co/internlm/Sage-SciPerception/tree/main/projectors/glm-5.3-flash/protein-struct/psr) | [`atom3d-psr`](https://github.com/InternLM/Sage-SciPerception/blob/HEAD/evalkit/README.md#registered-datasets) |
| [hPancreas](https://internlm.github.io/Sage-SciPerception/zh/docs/tasks/sc-rna-hpancreas/)<br>单细胞注释 | 宏平均 F1（%） | **79.73** | [文件](https://huggingface.co/yuhangzang/Sage-SciPerception/tree/main/projectors/glm-5.3-flash/sc-rna/hpancreas) | [`hpancreas`](https://github.com/InternLM/Sage-SciPerception/blob/HEAD/evalkit/README.md#registered-datasets) · [hPancreas 指南](https://github.com/InternLM/Sage-SciPerception/blob/HEAD/examples/hpancreas/README.md) |

不同任务的指标不能直接比较：**MAD/MAE 是越高越好的比值。** MPBind 使用 assembly-1 重建评测集及逐蛋白平均 F1；PSR 使用平均 Spearman；下载 `sc-rna/hpancreas` 与 `encoders/sc-rna/hpancreas/` 请加 `--repo-id yuhangzang/Sage-SciPerception`。表中成绩来自分别训练的任务模块。

## 参与贡献与 Roadmap

我们正在持续扩展更多语言模型底座（Qwen、InternLM、Llama）、端到端开源科学编码器，以及前沿模态（分子图、核磁共振 NMR、质谱、单细胞、显微成像、天文与气候）：

- 阅读 [`CONTRIBUTING.md`](https://github.com/InternLM/Sage-SciPerception/blob/HEAD/CONTRIBUTING.md) 与最小示例 [`tests/test_contributor_fixtures.py`](https://github.com/InternLM/Sage-SciPerception/blob/HEAD/tests/test_contributor_fixtures.py)，几行代码即可接入新评测集、编码器或底座。
- 欢迎认领 [`good first issue`](https://github.com/InternLM/Sage-SciPerception/issues?q=is%3Aopen+label%3A%22good+first+issue%22) 或在 [Issues](https://github.com/InternLM/Sage-SciPerception/issues) 中留言参与共建。

## Contributors

<table>
  <tr>
    <td align="center">
      <a href="https://github.com/yuhangzang"><img src="https://github.com/yuhangzang.png?size=128" width="64" height="64" alt="yuhangzang"><br><sub><b>yuhangzang</b></sub></a>
    </td>
  </tr>
</table>

## 许可证

本仓库代码与文档采用 [Apache License 2.0](https://github.com/InternLM/Sage-SciPerception/blob/HEAD/LICENSE) 开源。上游数据集、底座语言模型与科学编码器分别遵循各自的原许可证。

## 引用

如果你在研究或项目中使用了书生·元征（Sage-SciPerception / `scipkit`），请引用：

```bibtex
@misc{sage_sciperception,
  author       = {{InternLM}},
  title        = {{Sage-SciPerception}},
  version      = {0.2.2},
  note         = {GitHub repository},
  year         = {2026},
  url          = {https://github.com/InternLM/Sage-SciPerception}
}
```
