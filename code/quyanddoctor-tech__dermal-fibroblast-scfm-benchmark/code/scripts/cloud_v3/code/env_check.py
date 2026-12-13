import sys, os, platform
print("python", sys.version.split()[0], platform.platform())
try:
    import torch
    print("torch", torch.__version__, "| cuda", torch.version.cuda, "| available", torch.cuda.is_available())
    if torch.cuda.is_available():
        p = torch.cuda.get_device_properties(0)
        print("gpu", torch.cuda.get_device_name(0), "| vram_MB", round(p.total_memory / 1024 ** 2))
except Exception as e:
    print("torch FAIL", e)
for m in ["transformers", "scanpy", "anndata", "sklearn", "numpy", "pandas", "h5py", "huggingface_hub"]:
    try:
        mod = __import__(m)
        print(m, getattr(mod, "__version__", "?"))
    except Exception as e:
        print(m, "MISSING", type(e).__name__)
for f in ["data/gse195452_fib_raw.h5ad", "data/splits_gse195452_5fold.json",
          "data/token_dictionary_gc104M.pkl", "scgpt_weights/best_model.pt",
          "scgpt_weights/vocab.json", "scgpt_weights/gene_info.csv", "scgpt_weights/args.json"]:
    print(f, "OK" if os.path.exists(f) else "MISSING")
