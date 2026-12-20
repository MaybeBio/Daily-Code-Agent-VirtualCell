# Runtime image for SpatialFormer inference / fine-tuning (NVIDIA GPUs, CUDA 12.1).
#
#   docker build -t spatialformer -f docker/Dockerfile .
#   docker run --gpus all -it -v /path/to/data:/data spatialformer
#
# FlashAttention is optional; install it inside the container if needed:
#   pip install flash-attn --no-build-isolation
FROM pytorch/pytorch:2.3.1-cuda12.1-cudnn8-runtime

WORKDIR /opt/spatialformer
COPY pyproject.toml README.md LICENSE ./
COPY spatialformer ./spatialformer
COPY train ./train

RUN pip install --no-cache-dir ".[finetune]" && python -c "import spatialformer; print(spatialformer.__version__)"

WORKDIR /workspace
CMD ["python"]
