from huggingface_hub import snapshot_download

SAVE_DIR = "pt_dataset/SpatialCorpus-110M"


snapshot_download(
    repo_id="theislab/SpatialCorpus-110M",
    repo_type="dataset",
    local_dir=SAVE_DIR,
    max_workers=16
)