import torch
import torch.nn as nn
import torch.nn.functional as F
import torch.distributed as dist
import numpy as np


class CLIPLoss(nn.Module):
    def __init__(self, temperature=0.07, learnable_temperature=False):
        super().__init__()
        
        if learnable_temperature:
            self.logit_scale = nn.Parameter(torch.ones([]) * np.log(1.0 / temperature))
        else:
            self.register_buffer('logit_scale', torch.tensor(np.log(1.0 / temperature)))

    def forward(self, modality1_features, modality2_features):
        modality1_features = F.normalize(modality1_features, dim=-1)
        modality2_features = F.normalize(modality2_features, dim=-1)

        logit_scale = self.logit_scale.exp().clamp(max=100) # less than 100

        logits_per_modality1 = torch.matmul(modality1_features, modality2_features.T) * logit_scale

        logits_per_modality2 = logits_per_modality1.T 

        batch_size = modality1_features.shape[0]
        labels = torch.arange(batch_size, device=modality1_features.device)

        loss_modality1_to_modality2 = F.cross_entropy(logits_per_modality1, labels)
        loss_modality2_to_modality1 = F.cross_entropy(logits_per_modality2, labels)

        loss = (loss_modality1_to_modality2 + loss_modality2_to_modality1) / 2 

        return loss 


class SigLIPLoss(nn.Module):
    def __init__(self, temperature=10.0, bias=0.0, learnable_temperature=True, learnable_bias=False,
                 use_ring_chunked=False, local_loss=False, ring_use_barrier=True):
        super().__init__()

        if learnable_temperature:
            self.logit_scale = nn.Parameter(torch.ones([]) * np.log(temperature))
        else:
            self.register_buffer('logit_scale', torch.tensor(np.log(temperature)))

        if learnable_bias:
            self.bias = nn.Parameter(torch.ones([]) * bias)
        else:
            self.register_buffer('bias', torch.tensor(bias))

        self.use_ring_chunked = use_ring_chunked
        self.local_loss = local_loss
        self.ring_use_barrier = ring_use_barrier

    def forward(self, modality1_features, modality2_features):
        modality1_features = F.normalize(modality1_features, dim=-1)
        modality2_features = F.normalize(modality2_features, dim=-1)

        temperature = self.logit_scale.exp()

        if self.local_loss:
            return self._local_forward(modality1_features, modality2_features, temperature)

        elif self.use_ring_chunked and dist.is_available() and dist.is_initialized():
            return self._ring_chunked_forward(modality1_features, modality2_features, temperature)

        else:
            return self._standard_forward(modality1_features, modality2_features, temperature)

    def _standard_forward(self, modality1_features, modality2_features, temperature):
        batch_size = modality1_features.shape[0]

        logits = torch.matmul(modality1_features, modality2_features.T) * temperature

        labels = torch.eye(batch_size, device=modality1_features.device) * 2 - 1

        loss = -F.logsigmoid(labels * (logits + self.bias))

        loss = loss.mean()

        return loss

    def _local_forward(self, modality1_features, modality2_features, temperature):
        return self._standard_forward(modality1_features, modality2_features, temperature)

    def _ring_chunked_forward(self, modality1_features, modality2_features, temperature):
        if not dist.is_available() or not dist.is_initialized():
            # Fallback to standard if not in distributed mode
            return self._standard_forward(modality1_features, modality2_features, temperature)

        world_size = dist.get_world_size()
        rank = dist.get_rank()
        local_batch_size = modality1_features.shape[0]

        scaled_bias = self.bias

        total_loss = 0.0
        num_loss_chunks = 0

        logits_local = torch.matmul(modality1_features, modality2_features.T) * temperature

        labels_local = torch.eye(local_batch_size, device=modality1_features.device) * 2 - 1

        loss_local = -F.logsigmoid(labels_local * (logits_local + scaled_bias))
        total_loss += loss_local.sum()
        num_loss_chunks += local_batch_size * local_batch_size

        modality2_features_permuted = modality2_features.clone()

        for step in range(1, world_size):
            modality2_features_permuted = self._collective_permute(modality2_features_permuted)
            
            logits_remote = torch.matmul(modality1_features, modality2_features_permuted.T) * temperature

            labels_remote = torch.full((local_batch_size, local_batch_size), -1.0,
                                       device=modality1_features.device)

            loss_remote = -F.logsigmoid(labels_remote * (logits_remote + scaled_bias))
            total_loss += loss_remote.sum()
            num_loss_chunks += local_batch_size * local_batch_size

        global_batch_size = world_size * local_batch_size
        loss = total_loss / (global_batch_size * global_batch_size)

        return loss

    def _collective_permute(self, tensor):
        if not dist.is_available() or not dist.is_initialized():
            return tensor

        world_size = dist.get_world_size()
        rank = dist.get_rank()

        if world_size == 1:
            return tensor

        send_to = (rank + 1) % world_size
        recv_from = (rank - 1 + world_size) % world_size

        recv_tensor = torch.zeros_like(tensor)

        if self.ring_use_barrier:
            dist.barrier()

            if rank % 2 == 0:
                dist.send(tensor.contiguous(), dst=send_to)
                dist.recv(recv_tensor, src=recv_from)
            else:
                dist.recv(recv_tensor, src=recv_from)
                dist.send(tensor.contiguous(), dst=send_to)

            dist.barrier()

        else:
            recv_op = dist.irecv(recv_tensor, src=recv_from)
            send_op = dist.isend(tensor.contiguous(), dst=send_to)

            recv_op.wait()
            send_op.wait()

        return recv_tensor


class SimCLRLoss(nn.Module):   
    def __init__(self, temperature=0.07, learnable_temperature=False):
        super().__init__()
        
        if learnable_temperature:
            self.log_temperature = nn.Parameter(torch.ones([]) * np.log(temperature))
        else:
            self.register_buffer('log_temperature', torch.tensor(np.log(temperature)))
    
    def forward(self, z_i, z_j):
        batch_size = z_i.shape[0]
        
        z_i = F.normalize(z_i, dim=-1)
        z_j = F.normalize(z_j, dim=-1)
        
        representations = torch.cat([z_i, z_j], dim=0)
        
        temperature = self.log_temperature.exp()
        similarity_matrix = torch.matmul(representations, representations.T) / temperature
        
        pos_mask = torch.zeros(2 * batch_size, 2 * batch_size, dtype=torch.bool, device=z_i.device)
        pos_mask[torch.arange(batch_size), batch_size + torch.arange(batch_size)] = True
        pos_mask[batch_size + torch.arange(batch_size), torch.arange(batch_size)] = True
        
        neg_mask = torch.ones(2 * batch_size, 2 * batch_size, dtype=torch.bool, device=z_i.device)
        neg_mask[torch.arange(2 * batch_size), torch.arange(2 * batch_size)] = False 
        neg_mask = neg_mask & ~pos_mask 
        
        pos_sim = similarity_matrix[pos_mask].view(2 * batch_size, 1)       
        neg_sim = similarity_matrix[neg_mask].view(2 * batch_size, -1)
        
        logits = torch.cat([pos_sim, neg_sim], dim=1)
        
        labels = torch.zeros(2 * batch_size, dtype=torch.long, device=z_i.device)
        
        loss = F.cross_entropy(logits, labels) 
        
        return loss


def get_contrastive_loss(loss_type, **kwargs):
    loss_type = loss_type.lower()

    if loss_type == 'clip':
        return CLIPLoss(**kwargs)
    elif loss_type == 'siglip':
        return SigLIPLoss(**kwargs)
    elif loss_type == 'simclr' or loss_type == 'ntxent':
        return SimCLRLoss(**kwargs)
    else:
        raise ValueError(f"Unknown loss type: {loss_type}. Choose 'clip', 'siglip', or 'simclr'.")
