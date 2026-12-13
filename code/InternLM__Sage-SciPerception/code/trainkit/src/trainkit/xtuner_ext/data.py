"""XTuner tokenize function for `sage-training-data-v1` rows with a frozen scientific payload.

One `sage-training-data-v1` row becomes one XTuner sample: `input_ids` with payload placeholders, `labels`
supervising the assistant continuation, `mm_token_type_ids` marking the placeholder positions with
`PAYLOAD_MODALITY`, the row's frozen encoder states in `pixel_values` and the per-object state
counts in `num_img_tokens`. Optional `discrete` and `side` channels are included only when present.
"""

import hashlib
import inspect
from pathlib import Path
from typing import Annotated, Any

from cyclopts import Parameter
import numpy as np
from pydantic import BaseModel, ConfigDict
import torch
from xtuner.v1.datasets.data_item import CacheItem, Glm53VLDataItem
from xtuner.v1.datasets.utils import (
    CachableTokenizeFunction,
    tokenizer_xxhash,
    with_proxy_attention_flops,
)

from trainkit import prompt as prompt_lib
from trainkit.dataset import FeatureCache

PAYLOAD_MODALITY = 1
TRANSPORT_DTYPE = torch.float16


class SciPayloadTokenizeFunction(CachableTokenizeFunction[Glm53VLDataItem]):
    """Tokenize one scientific SFT row against a DataKit feature cache."""

    def __init__(
        self,
        tokenizer: Any,
        features: Path,
        prompt: dict[str, Any],
        tokenizer_hash: str | None = None,
        *,
        side_features: Path | None = None,
        side_per_object: bool = False,
        side_zero: bool = False,
    ) -> None:
        super().__init__(tokenizer)
        self.prompt = prompt
        self.features_path = Path(features)
        self.side_features = Path(side_features) if side_features is not None else None
        self.side_per_object = side_per_object
        self.side_zero = side_zero
        self._tokenizer_hash = tokenizer_hash
        self._cache: FeatureCache | None = None
        self._hash: str | None = None

    @property
    def features(self) -> FeatureCache:
        # Opened lazily so forked dataloader workers map the cache themselves.
        if self._cache is None:
            self._cache = FeatureCache(
                self.features_path,
                side_features=self.side_features,
                side_per_object=self.side_per_object,
                side_zero=self.side_zero,
            )
        return self._cache

    @with_proxy_attention_flops
    def __call__(self, item: dict[str, Any], **kwargs: Any) -> Glm53VLDataItem | CacheItem:
        lengths = self.features.lengths(item)
        encoded = prompt_lib.encode(self.tokenizer, item, self.prompt, lengths)
        num_tokens = len(encoded["input_ids"])
        if self.state == "cache":
            return CacheItem(num_tokens=num_tokens)

        modality = torch.zeros((1, num_tokens), dtype=torch.long)
        for start, length in encoded["payload_spans"]:
            modality[0, start : start + length] = PAYLOAD_MODALITY
        indices = item["array_index"]
        states = np.concatenate([self.features.states(index) for index in indices])
        sample: dict[str, Any] = {
            "input_ids": encoded["input_ids"],
            "labels": encoded["labels"],
            "num_tokens": num_tokens,
            "num_imgs": [len(lengths)],
            "num_img_tokens": lengths,
            "mm_token_type_ids": modality,
            "pixel_values": torch.from_numpy(states).to(TRANSPORT_DTYPE),
        }
        if self.features.has_discrete:
            sample["discrete"] = torch.from_numpy(
                np.concatenate([self.features.discrete(index) for index in indices])
            )
        if self.features.has_side:
            sample["side"] = torch.from_numpy(
                np.concatenate([self.features.side(index) for index in indices])
            )
        return Glm53VLDataItem(**sample)

    def hash(self) -> str:
        if self._hash is None:
            tokenizer_hash = self._tokenizer_hash or tokenizer_xxhash(self.tokenizer)[:16]
            parts = [
                repr(sorted(self.prompt.items())),
                str(self.features_path),
                inspect.getsource(prompt_lib.encode),
                inspect.getsource(type(self).__call__),
            ]
            if self.side_features is not None:
                parts.append(repr((str(self.side_features), self.side_per_object, self.side_zero)))
            digest = hashlib.sha256("\n".join(parts).encode()).hexdigest()[:32]
            self._hash = f"{tokenizer_hash}_{digest}"
        return self._hash


class SciPayloadTokenizeFnConfig(BaseModel):
    model_config = ConfigDict(title="Scientific payload tokenize function", extra="forbid")
    features: Annotated[Path, Parameter(group="tokenize_fn")]
    prompt: Annotated[dict[str, Any], Parameter(group="tokenize_fn")]
    side_features: Annotated[Path | None, Parameter(group="tokenize_fn")] = None
    side_per_object: bool = False
    side_zero: bool = False

    def build(
        self,
        tokenizer: Any,
        tokenizer_hash: str | None = None,
        anno_name: str | None = None,
        **kwargs: Any,
    ) -> SciPayloadTokenizeFunction:
        return SciPayloadTokenizeFunction(
            tokenizer,
            self.features,
            self.prompt,
            tokenizer_hash=tokenizer_hash,
            side_features=self.side_features,
            side_per_object=self.side_per_object,
            side_zero=self.side_zero,
        )
