from huggingface_hub import snapshot_download

SAVE_DIR = "pt_dataset/SToCorpus-88M"


snapshot_download(
    repo_id="Toycat/SToCorpus-88M",
    repo_type="dataset",
    local_dir=SAVE_DIR,
    max_workers=16  
)