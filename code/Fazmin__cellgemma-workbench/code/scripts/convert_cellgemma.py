"""Convert google/cellgemma-e4b to GGUF with llama.cpp's converter.

Why a wrapper: CellGemma extends the Gemma 4 vocabulary with ~20K gene-symbol
tokens. They are stored in tokenizer.json as non-special *added tokens*, but they
also live inside the base BPE vocab, so `tokenizer.vocab_size == len(tokenizer)`
and llama.cpp's `LlamaHfVocab` sees zero added tokens and types every gene as a
NORMAL BPE piece. llama.cpp would then BPE-merge " MYC" instead of emitting the
single `MYC` token that HF produces.

HF matches added tokens before BPE. llama.cpp does the same for USER_DEFINED
tokens (`tokenizer_st_partition`), so we re-type every non-special added token as
USER_DEFINED. Nothing in the llama.cpp checkout is modified.

Usage:
    python convert_cellgemma.py <llama.cpp dir> <hf model dir> <out.gguf> [--outtype bf16]
"""

from __future__ import annotations

import json
import sys
from pathlib import Path


def main() -> None:
    if len(sys.argv) < 4:
        print(__doc__)
        sys.exit(2)

    llama_dir = Path(sys.argv[1]).resolve()
    model_dir = Path(sys.argv[2]).resolve()
    out_file = Path(sys.argv[3]).resolve()
    extra = sys.argv[4:] or ["--outtype", "bf16"]

    sys.path.insert(0, str(llama_dir / "gguf-py"))
    sys.path.insert(0, str(llama_dir))

    import gguf  # noqa: E402  (path set above)

    tok_json = json.loads((model_dir / "tokenizer.json").read_text(encoding="utf-8"))
    user_ids = {t["id"] for t in tok_json["added_tokens"] if not t["special"]}
    print(f"[cellgemma] re-typing {len(user_ids)} non-special added tokens as USER_DEFINED")

    original = gguf.LlamaHfVocab.get_token_type

    def get_token_type(self, token_id, token_text, special_ids):  # type: ignore[no-untyped-def]
        if token_id in user_ids:
            return gguf.TokenType.USER_DEFINED
        return original(self, token_id, token_text, special_ids)

    gguf.LlamaHfVocab.get_token_type = get_token_type  # type: ignore[method-assign]

    import convert_hf_to_gguf  # noqa: E402

    sys.argv = ["convert_hf_to_gguf.py", str(model_dir), "--outfile", str(out_file), *extra]
    convert_hf_to_gguf.main()


if __name__ == "__main__":
    main()
