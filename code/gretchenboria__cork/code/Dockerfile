FROM pytorch/pytorch:2.6.0-cuda12.4-cudnn9-runtime

ENV PYTHONDONTWRITEBYTECODE=1 \
    PYTHONUNBUFFERED=1 \
    PIP_NO_CACHE_DIR=1

RUN pip install --no-cache-dir \
    "transformers>=5.18.0" \
    "accelerate>=1.1.0" \
    "safetensors>=0.4.5" \
    "huggingface-hub>=2.4.0" \
    "pylance>=2.0.0"

WORKDIR /app
COPY configs /app/configs
COPY src /app/src
COPY cloud_worker /app/cloud_worker

ENV PYTHONPATH=/app/src

ENTRYPOINT ["python3", "/app/cloud_worker/run_live_cellgemma.py"]
