"""Collate scientific-payload packs: native text context plus the pack's frozen encoder states.

`build_text_ctx_labels` handles native packing, shifting and padding. When optional `discrete` or
`side` channels exist on the sample items, they are validated per sample and packed along the last
axis of `seq_ctx.pixel_values` so native `SequenceContext` serialization and SP splitting stay intact;
ordinary tasks without those channels incur zero overhead and keep the original tensor untouched.
"""

import torch
from xtuner.v1.datasets.collator import ColateItem, build_text_ctx_labels
from xtuner.v1.datasets.data_item import Glm53VLDataItem
from xtuner.v1.utils.pad import pad_to_max_length

from trainkit.xtuner_ext.data import PAYLOAD_MODALITY


def _pack_channels(kept: list[Glm53VLDataItem], states: list[torch.Tensor]) -> torch.Tensor:
    has_discrete = "discrete" in kept[0]
    has_side = "side" in kept[0]
    if not has_discrete and not has_side:
        if any("discrete" in item or "side" in item for item in kept):
            raise ValueError("mixed discrete/side channels within a single pack")
        return states[0] if len(states) == 1 else torch.cat(states, dim=0)

    parts = [torch.cat(states, dim=0).float()]
    for key in ("discrete", "side"):
        present = key in kept[0]
        if any((key in item) != present for item in kept):
            raise ValueError(f"mixed {key!r} channels within a single pack")
        if present:
            tensors = []
            for item, state in zip(kept, states, strict=True):
                tensor = item[key]
                if tensor.shape[0] != state.shape[0]:
                    raise ValueError(f"{key} rows {tensor.shape[0]} != state rows {state.shape[0]}")
                tensors.append(tensor)
            parts.append(torch.cat(tensors, dim=0).float())
    return torch.cat(parts, dim=-1)


def sci_payload_collator(
    instances: list[list[Glm53VLDataItem]],
    pack_max_length: int,
    padding_token_idx: int,
    pack_to_max_length: bool = True,
    pad_chunk_size: int = 256,
) -> list[ColateItem]:
    batch: list[ColateItem] = []
    for pack in instances:
        seq_ctx, shifted_labels, kept = build_text_ctx_labels(
            pack, pack_max_length, padding_token_idx, pack_to_max_length, pad_chunk_size
        )
        kept = list(kept)

        modality = torch.cat([item["mm_token_type_ids"][:, : len(item["input_ids"])] for item in kept], dim=-1)
        modality = modality[:, :-1]
        if seq_ctx.num_padding > 0:
            modality = pad_to_max_length(modality, 0, max_length=pack_max_length, dim=-1)
        assert seq_ctx.input_ids is not None
        if modality.shape[-1] != seq_ctx.input_ids.shape[-1]:
            raise ValueError(
                f"payload modality length {modality.shape[-1]} != pack length {seq_ctx.input_ids.shape[-1]}"
            )

        states: list[torch.Tensor] = []
        counts: list[list[int]] = []
        for item in kept:
            expected = list(item["num_img_tokens"])
            placeholders = int((item["mm_token_type_ids"][:, : len(item["input_ids"])] == PAYLOAD_MODALITY).sum())
            if placeholders != sum(expected) or item["pixel_values"].shape[0] != sum(expected):
                raise ValueError(
                    f"sample with {item['num_tokens']} tokens has {placeholders} payload placeholders "
                    f"and {item['pixel_values'].shape[0]} states, expected {sum(expected)}; "
                    "pack_max_length is too small to hold this sample's payload"
                )
            states.append(item["pixel_values"])
            counts.append(expected)
        total = int((modality == PAYLOAD_MODALITY).sum())
        if total != sum(sum(count) for count in counts):
            raise ValueError(f"pack holds {total} payload placeholders but {sum(map(sum, counts))} states")

        seq_ctx.pixel_values = _pack_channels(kept, states)
        seq_ctx.mm_token_type_ids = modality
        seq_ctx.num_img_tokens = counts
        batch.append({"seq_ctx": seq_ctx, "shifted_labels": shifted_labels})
    return batch
