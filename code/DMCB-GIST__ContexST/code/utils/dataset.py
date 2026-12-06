import os
import pickle
import zarr
import numpy as np
import torch
import torch.distributed as dist
from torch.utils.data import IterableDataset, get_worker_info


def sparse_collate_fn(batch):
    batch_size = len(batch)
    seq_len, n_genes = batch[0]["expression"].shape

    expression = torch.stack([s["expression"] for s in batch])
    expression = expression.view(batch_size * seq_len, n_genes).contiguous()

    return {
        "expression": expression, # [seq_len, n_genes]
        "target_expr": torch.stack([s["target_expr"] for s in batch]), # [n_genes]
        "gene_indices": batch[0]["gene_indices"], # [n_genes]
        "rel_coords": torch.stack([s["rel_coords"] for s in batch]), # [seq_len, 2]
        "neighbor_mask": torch.stack([s["neighbor_mask"] for s in batch]), # [seq_len]
        "batch_idx": torch.stack([s["batch_idx"] for s in batch]), # scalar
    }


class SpatialZarrDataset(IterableDataset):
    def __init__(
        self,
        zarr_dir: str,
        vocab_path: str,
        n_neighbors: int = 1023,
        cells_per_shard: int = 0,
        seed: int = 42,
    ):
        meta_path = os.path.join(zarr_dir, "metadata.pkl")
        if not os.path.exists(meta_path):
            raise FileNotFoundError(
                f"metadata.pkl not found in {zarr_dir}. "
                f"Run: python pt_dataset/convert_to_zarr.py ..."
            )

        with open(meta_path, "rb") as f:
            meta = pickle.load(f)

        self.zarr_dir = zarr_dir
        self.gene_indices = torch.from_numpy(meta["gene_indices"]).long()
        self.shard_info = meta["shard_info"]
        self.max_neighbors = meta["n_neighbors"]
        self.n_neighbors = min(n_neighbors, self.max_neighbors)
        self.n_genes = meta["n_genes"]
        self.cells_per_shard = cells_per_shard
        self.seed = seed
        self.epoch = 0

        self.total_cells = sum(s["n_cells"] for s in self.shard_info)

        if dist.is_available() and dist.is_initialized():
            self.world_size = dist.get_world_size()
            self.rank = dist.get_rank()
        else:
            self.world_size, self.rank = 1, 0

        self._compute_min_cells_per_rank(epoch=0) 
        self._full_zarr_cache = {}

        if self.rank == 0:
            print(
                f"ZarrDataset: {len(self.shard_info)} sub-shards, "
                f"{self.total_cells:,} total cells, n_neighbors={self.n_neighbors}"
            )
            print(
                f"  cells/rank @epoch0: min={min(self._all_cells_per_rank):,}, "
                f"max={max(self._all_cells_per_rank):,} "
                f"(using min for __len__ to prevent DDP hang)"
            )

    def _compute_min_cells_per_rank(self, epoch):
        if self.cells_per_shard > 0:
            n_shards = (len(self.shard_info) // self.world_size) * self.world_size
            shards_per_rank = n_shards // self.world_size
            self.min_cells_per_rank = shards_per_rank * self.cells_per_shard
            self._all_cells_per_rank = [self.min_cells_per_rank] * self.world_size
            return

        n_shards = (len(self.shard_info) // self.world_size) * self.world_size
        infos = self.shard_info[:n_shards]

        rng = np.random.default_rng(self.seed + epoch)
        perm = rng.permutation(len(infos))
        infos = [infos[i] for i in perm]

        cells_per_rank = []
        for r in range(self.world_size):
            rank_shards = infos[r::self.world_size]
            cells_per_rank.append(sum(s["n_cells"] for s in rank_shards))

        self._all_cells_per_rank = cells_per_rank 
        self.min_cells_per_rank = min(cells_per_rank)

    def set_epoch(self, epoch):
        self.epoch = epoch
        self._compute_min_cells_per_rank(epoch)

        if self.rank == 0:
            print(
                f"[Epoch {epoch}] cells/rank: "
                f"min={min(self._all_cells_per_rank):,}, "
                f"max={max(self._all_cells_per_rank):,}"
            )

    def _get_full_zarr(self, file_idx):
        if file_idx not in self._full_zarr_cache:
            path = os.path.join(self.zarr_dir, f"full_{file_idx:05d}.zarr")
            self._full_zarr_cache[file_idx] = zarr.open(path, mode="r")
        return self._full_zarr_cache[file_idx]

    def _get_rank_shards(self):
        if dist.is_available() and dist.is_initialized():
            rank = dist.get_rank()
            world_size = dist.get_world_size()
        else:
            rank, world_size = 0, 1

        n_shards = (len(self.shard_info) // world_size) * world_size
        infos = self.shard_info[:n_shards]

        rng = np.random.default_rng(self.seed + self.epoch)
        perm = rng.permutation(len(infos))
        infos = [infos[i] for i in perm]

        rank_infos = infos[rank::world_size]
        return rank_infos, rank

    def _get_shards_for_this_worker(self):
        rank_infos, rank = self._get_rank_shards()

        worker_info = get_worker_info()
        if worker_info is not None:
            rank_infos = rank_infos[worker_info.id::worker_info.num_workers] 

        return rank_infos, rank

    def _iter_shard(self, shard_info, rng, read_chunk_size=64):
        file_idx = shard_info["file_idx"]
        batch_id = shard_info["batch_id"]

        shard_path = os.path.join(self.zarr_dir, shard_info["shard_name"])
        shard = zarr.open(shard_path, mode="r")

        cell_indices = shard["cell_indices"][:] 
        knn_idx = shard["knn_idx"]
        knn_rel = shard["knn_rel_coords"]
        n_valid = shard["n_valid_neighbors"][:]

        full = self._get_full_zarr(file_idx)
        X = full["X"]

        n_cells_sub = len(cell_indices)

        if self.cells_per_shard > 0 and self.cells_per_shard < n_cells_sub:
            selected = rng.choice(n_cells_sub, size=self.cells_per_shard, replace=False) 
        else:
            selected = rng.permutation(n_cells_sub)

        for chunk_start in range(0, len(selected), read_chunk_size):
            chunk_cells = selected[chunk_start:chunk_start + read_chunk_size]

            all_row_ids = set() 
            cell_data = []
            for local_idx in chunk_cells:
                global_idx = int(cell_indices[local_idx])
                neighbors = knn_idx[local_idx, :self.n_neighbors]
                n_actual = min(int(n_valid[local_idx]), self.n_neighbors)

                seq_ids = np.concatenate([neighbors, [global_idx]]) 
                all_row_ids.update(seq_ids.tolist())

                rel_coords_neighbors = knn_rel[local_idx, :self.n_neighbors]
                rel_coords = np.concatenate([rel_coords_neighbors, [[0.0, 0.0]]], axis=0)

                neighbor_mask = np.zeros(self.n_neighbors + 1, dtype=np.float32)
                neighbor_mask[:n_actual] = 1.0
                neighbor_mask[-1] = 1.0 

                cell_data.append((seq_ids, rel_coords, neighbor_mask))

            unique_ids = np.array(sorted(all_row_ids))
            expr_block = X[unique_ids]

            id_to_pos = np.empty(unique_ids[-1] + 1, dtype=np.int64)
            id_to_pos[unique_ids] = np.arange(len(unique_ids))

            for seq_ids, rel_coords, neighbor_mask in cell_data:
                positions = id_to_pos[seq_ids]
                expr = expr_block[positions] 
                target_expr = expr[-1].astype(np.float32) 

                yield {
                    "expression": torch.from_numpy(expr.astype(np.float16)),
                    "target_expr": torch.from_numpy(target_expr), 
                    "gene_indices": self.gene_indices,
                    "rel_coords": torch.from_numpy(rel_coords.astype(np.float32)), 
                    "neighbor_mask": torch.from_numpy(neighbor_mask),
                    "batch_idx": torch.tensor(batch_id, dtype=torch.long),
                }

    def __iter__(self):
        infos, rank = self._get_shards_for_this_worker()

        worker_info = get_worker_info()
        wid = worker_info.id if worker_info is not None else 0
        num_workers = worker_info.num_workers if worker_info is not None else 1

        rng = np.random.default_rng(
            hash((self.seed, self.epoch, rank, wid)) & 0xFFFFFFFF 
        )

        self._full_zarr_cache = {}

        rank_quota = self.min_cells_per_rank

        base = rank_quota // num_workers
        rem = rank_quota % num_workers
        worker_quota = base + (1 if wid < rem else 0)

        emitted = 0
                
        if len(infos) == 0:
            return

        while True:
            for info in infos:
                for sample in self._iter_shard(info, rng):
                    if emitted >= worker_quota:
                        return
                    yield sample
                    emitted += 1

    def __len__(self):
        return self.min_cells_per_rank