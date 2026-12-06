pip install numpy==2.2.6

conda install -c nvidia cuda-toolkit=12.9.0
pip install torch==2.8.0+cu129 --index-url https://download.pytorch.org/whl/cu129

pip install tqdm==4.67.3 argparse==1.4.0 wandb==0.25.1 \
    anndata==0.11.4 scanpy==1.11.5 transformers==5.3.0 \
    scikit-learn==1.7.2 igraph==1.0.0 leidenalg==0.11.0 \
    zarr==2.18.3 ipykernel umap-learn==0.5.11 openpyxl==3.1.5

pip install mamba-ssm==2.3.1 --no-build-isolation --no-cache-dir
pip install causal-conv1d==1.6.1 --no-build-isolation --no-cache-dir