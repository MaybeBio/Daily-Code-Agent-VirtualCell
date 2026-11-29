
import numpy as np
import torch
import torch.nn as nn


class LateFusionEmbedding(nn.Module):
    def __init__(self, original_tokens, lf_embeddings, token_indices):
        super().__init__()

        # Preserve original ESM-2 tokens as frozen fallback vectors.
        self.register_buffer("original_tokens", original_tokens, persistent=False)

        # Store Late Fusion vectors as frozen inputs.
        self.register_buffer(
            "lf_embeddings",
            torch.as_tensor(lf_embeddings, dtype=torch.float32),
            persistent=False
        )

        # Map each UCE token index to a Late Fusion embedding row.
        lookup = torch.full(
            (original_tokens.shape[0],), -1, dtype=torch.long
        )
        lookup[torch.as_tensor(token_indices, dtype=torch.long)] = (
            torch.arange(len(token_indices))
        )
        self.register_buffer("lookup", lookup, persistent=False)

        # Trainable projection from Late Fusion space to UCE input space.
        self.projection = nn.Linear(256, original_tokens.shape[1])

    def forward(self, token_indices):
        device = self.projection.weight.device
        indices = token_indices.cpu()

        original = self.original_tokens[indices].to(device)
        lf_rows = self.lookup[indices]
        matched = lf_rows >= 0

        if not matched.any():
            return original

        lf_vectors = self.lf_embeddings[lf_rows[matched]].to(device)
        projected = self.projection(lf_vectors)

        output = original.clone()
        output[matched.to(device)] = projected
        return output


if __name__ == "__main__":
    from pathlib import Path

    uce = Path.home() / "projects/UCE/model_files"

    original_tokens = torch.load(
        uce / "all_tokens.torch",
        map_location="cpu",
        weights_only=True
    )

    lf_embeddings = np.load("matched_lf_embeddings.npy")
    token_indices = np.load("matched_token_indices.npy")

    layer = LateFusionEmbedding(
        original_tokens, lf_embeddings, token_indices
    )

    test_indices = torch.tensor([
        int(token_indices[0]),
        int(token_indices[1]),
        0
    ])

    output = layer(test_indices)

    print("Output shape:", output.shape)
    print("Projection trainable:",
          layer.projection.weight.requires_grad)
    print("Fallback token unchanged:",
          torch.equal(output[2], original_tokens[0]))

