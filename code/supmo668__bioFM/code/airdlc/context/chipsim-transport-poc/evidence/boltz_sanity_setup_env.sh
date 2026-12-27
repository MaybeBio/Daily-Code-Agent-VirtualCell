set -e
export UV_LINK_MODE=copy
export UV_CACHE_DIR=/marimo/chipsim_boltz_measure/uvcache
export HF_HOME=/marimo/chipsim_boltz_measure/hf
cd /marimo/chipsim_boltz_measure
echo "[$(date -u +%H:%M:%S)] creating venv py3.12"
uv venv --python 3.12 /marimo/chipsim_boltz_measure/venv
echo "[$(date -u +%H:%M:%S)] installing boltz (+cuda torch)"
uv pip install --python /marimo/chipsim_boltz_measure/venv/bin/python boltz
echo "[$(date -u +%H:%M:%S)] versions:"
/marimo/chipsim_boltz_measure/venv/bin/python -c "import boltz,sys; print('boltz',boltz.__version__ if hasattr(boltz,'__version__') else '?'); import torch; print('torch',torch.__version__,'cuda',torch.cuda.is_available(),torch.cuda.get_device_name(0) if torch.cuda.is_available() else '')"
echo "SETUP_DONE_OK"
