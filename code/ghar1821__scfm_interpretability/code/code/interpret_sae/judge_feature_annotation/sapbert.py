"""SapBERT semantic similarity between annotation texts, scored as in Hu et al. 2025
(Nature Methods 22:82-91, doi:10.1038/s41592-024-02525-x).

As in their code (idekerlab/llm_evaluation_for_gene_set_interpretation):
  - the model is cambridgeltl/SapBERT-from-PubMedBERT-fulltext;
  - a text's embedding is the mean of its token embeddings, padding excluded;
  - two texts' similarity is the cosine similarity of their embeddings;
  - a similarity is calibrated against a background: the same text's similarity
    to every other term name in the library. Its rank is 1 plus the number of
    background terms scoring higher, and its percentile is
    100 * (1 - rank / (background size + 1)), the percentage of library terms less
    similar to the text than the term in question. A percentile of at least
    CLOSE_MATCH_PERCENTILE counts as a close match.
"""

import re

import numpy as np
import torch
from transformers import AutoModel, AutoTokenizer

MODEL_NAME = "cambridgeltl/SapBERT-from-PubMedBERT-fulltext"
CLOSE_MATCH_PERCENTILE = 95

# The GO ID Enrichr appends to each GO term name, e.g. "DNA Repair (GO:0006281)".
GO_ID_SUFFIX = re.compile(r" \(GO:\d{7}\)$")


def strip_go_id(term: str) -> str:
    """Return a term name without its trailing GO ID, if it has one."""
    return GO_ID_SUFFIX.sub("", term)


def load_model(device: str) -> tuple[AutoTokenizer, AutoModel]:
    """Load SapBERT's tokenizer and model, the model on device in eval mode."""
    tokenizer = AutoTokenizer.from_pretrained(MODEL_NAME)
    model = AutoModel.from_pretrained(MODEL_NAME).to(device).eval()
    return tokenizer, model


def embed(texts: list[str], tokenizer: AutoTokenizer, model: AutoModel, batch_size: int = 64) -> np.ndarray:
    """Return each text's mean token embedding (texts x hidden size), padding excluded."""
    batch_embeddings = []
    with torch.no_grad():
        for start in range(0, len(texts), batch_size):
            encoded = tokenizer(
                texts[start : start + batch_size], padding=True, truncation=True, return_tensors="pt"
            ).to(model.device)
            token_embeddings = model(**encoded).last_hidden_state
            # Average over the real tokens only, so padding added to match the
            # batch's longest text doesn't change a text's embedding.
            mask = encoded["attention_mask"].unsqueeze(-1).to(token_embeddings.dtype)
            mean_embeddings = (token_embeddings * mask).sum(dim=1) / mask.sum(dim=1).clamp(min=1e-9)
            batch_embeddings.append(mean_embeddings.cpu().numpy())
    return np.concatenate(batch_embeddings)


def cosine_similarities(query: np.ndarray, embeddings: np.ndarray) -> np.ndarray:
    """Return the cosine similarity of one embedding to each row of embeddings."""
    return embeddings @ query / (np.linalg.norm(embeddings, axis=1) * np.linalg.norm(query))


def similarity_percentile(similarity: float, background_similarities: np.ndarray) -> float:
    """Return similarity's percentile against the background, as Hu et al. define it
    (module docstring). The background must not include the term itself."""
    rank = 1 + int((background_similarities > similarity).sum())
    return 100 * (1 - rank / (len(background_similarities) + 1))
