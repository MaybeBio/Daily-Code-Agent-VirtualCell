# ContexST

Our model is pretrained on **69,355,092 cells** from **1,610 slices**.
**Spatial transcriptomics** assay technologies: MERFISH, Slide-seq, Stereo-seq, ISS, Xenium, CosMx (Details are in Techical Appendix)


![Overview](https://github.com/DMCB-GIST/ContexST/raw/HEAD/main_figure/Overview_figure.png)

## 💽 Corpus from

- **SpatialCorpus-110M**: [https://huggingface.co/datasets/theislab/SpatialCorpus-110M]
- **SToCorpus-88M**: [https://huggingface.co/datasets/Toycat/SToCorpus-88M]
- 
---

## 💽 Pre-processed training datasets, checkpoints, embeddings and Technical Appendix

Access requests will be approved as quickly as possible (Google Drive).

- **Drive**: [https://drive.google.com/drive/folders/1gCTkEyb-jOqYOqf77NiYlQr59qITuRpx?usp=sharing]

---

## 🌏 Environment Setup

Clone the repository and build the environment.

```bash
git clone https://github.com/DMCB-GIST/ContexST.git
cd ContexST

conda create -n contexst_env python=3.10.18
conda activate contexst_env

bash build_env.sh
```

---

## 🚀 Dataset Preparation

### 1. Download the pre-training datasets

```bash
python ./pt_dataset/1_SpatialCorpus_download.py
python ./pt_dataset/1_SToCorpus_download.py
```

## 2. Prepare the datasets

Create the directory for processed ST datasets.

```bash
mkdir -p ./pt_dataset/st
```

Rename the pancreas dataset.

```bash
mv ./pt_dataset/SToCorpus-88M/nano/pancreas.h5ad \
   ./pt_dataset/SToCorpus-88M/nano/nano_pancreas.h5ad
```

Run the following notebooks in order:

```
pt_dataset/2_move_to_st.ipynb
pt_dataset/3_split_per_slice.ipynb
```

Then execute

```bash
python ./pt_dataset/4_convert_ensmusg_to_ensg.py
python ./pt_dataset/5_preprocess_st_vocab.py
python ./pt_dataset/6_move_ft_files.py
python ./pt_dataset/7_convert_to_zarr.py
```

Prepare downstream datasets.

```bash
python ./ft_dataset/1_align_obs_to_filter.py
python ./ft_dataset/2_mask_liver_genes.py
```

---

## Pre-training

Run

```bash
bash run_pretrain_full.sh
```

---

## Extract Embeddings

Extract embeddings for all downstream datasets.

```bash
CUDA_VISIBLE_DEVICES=0 python -u get_embedding.py \
    --checkpoint ./checkpoints/ContexST_full/checkpoint_epoch_2.pt \
    --output_dir ./emb_output/contexst/ContexST_full \
    --h5ad_dir ./ft_dataset/st_vocab_filter \
    --batch_size 32
```

---

## Downstream Evaluation

### Mouse Brain Aging (Multi-Granularity Cell-Type Annotation)

```bash
CUDA_VISIBLE_DEVICES=0 python -u ./evaluations/run_contexst_mlp_probing.py \
    --checkpoint ContexST_full \
    --only msbrain_cross
```

### Mouse Brain EAE (Multi-Granularity Cell-Type Annotation)

```bash
CUDA_VISIBLE_DEVICES=0 python -u ./evaluations/run_contexst_mlp_probing.py \
    --checkpoint ContexST_full \
    --only iss_mouse
```

---

### Mouse Brain Aging (Rare Cell-Type Identification)

Run all cells in

```
MsBrain_1_0_COP.ipynb
MsBrain_4_0_COP.ipynb
```

---

### Human Bowel (Crohn's Disease) (Niche-Level Prediction)

```bash
CUDA_VISIBLE_DEVICES=0 python -u ./evaluations/run_contexst_mlp_probing.py \
    --checkpoint ContexST_full \
    --only human_bowel
```

### Human Lung NSCLC (Niche-Level Prediction)

```bash
CUDA_VISIBLE_DEVICES=0 python -u ./evaluations/run_contexst_mlp_probing.py \
    --checkpoint ContexST_full \
    --only nanostring_lung
```

---

### Human Embryo (Organ-Level Prediction)

```bash
CUDA_VISIBLE_DEVICES=0 python -u ./evaluations/run_contexst_mlp_probing.py \
    --checkpoint ContexST_full \
    --only stds243_loo
```

---

### Mouse Liver (Cell-Type Signature Score Prediction)

```bash
CUDA_VISIBLE_DEVICES=0 python -u ./evaluations/run_contexst_mlp_probing.py \
    --checkpoint ContexST_full \
    --only liver
```

---

### Mouse Retina (Cell-Type Annotation)

```bash
CUDA_VISIBLE_DEVICES=0 python -u ./evaluations/run_contexst_mlp_probing.py \
    --checkpoint ContexST_full \
    --only retina
```

---

### Mouse Hepatocellular Carcinoma (Spatial Imputation)

```bash
CUDA_VISIBLE_DEVICES=0 python -u ./evaluations/run_contexst_mlp_probing.py \
    --checkpoint ContexST_full \
    --only liver_genepred
```
