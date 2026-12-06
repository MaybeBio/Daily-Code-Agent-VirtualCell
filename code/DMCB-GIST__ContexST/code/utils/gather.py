import torch
import torch.distributed as dist
from typing import List, Optional


# autograd function for gradient flow all-gather
class GatherLayer(torch.autograd.Function):
    
    @staticmethod
    def forward(ctx, input):

        ctx.save_for_backward(input) 

        if not dist.is_available() or not dist.is_initialized():
            return input

        world_size = dist.get_world_size()

        gather_list = [torch.zeros_like(input) for _ in range(world_size)] # [world_size, batch_size, emb_size]
 
        dist.all_gather(gather_list, input)

        output = torch.cat(gather_list, dim=0)

        return output # concatenated tensors of all embeddings [world_size * batch_size, emb_size]

    @staticmethod
    def backward(ctx, grad_output): # grad_output = gradient for forward output

        input, = ctx.saved_tensors 

        if not dist.is_available() or not dist.is_initialized():
            return grad_output

        rank = dist.get_rank()

        batch_size = input.shape[0]

        grad_input = grad_output[rank * batch_size : (rank + 1) * batch_size]

        return grad_input


# wrapper
def all_gather_with_grad(tensor):

    return GatherLayer.apply(tensor)


# no gradient flow all-gather
def concat_all_gather(tensor):

    if not dist.is_available() or not dist.is_initialized():
        return tensor

    world_size = dist.get_world_size()

    tensors_gather = [torch.ones_like(tensor) for _ in range(world_size)]
    dist.all_gather(tensors_gather, tensor, async_op=False) # dist.al

    output = torch.cat(tensors_gather, dim=0)
    return output


# final fuction for gathering query/key embedding and labels
def gather_embeddings_for_contrastive(query_emb, key_emb, labels=None):

    if not dist.is_available() or not dist.is_initialized():
        if labels is not None:
            return query_emb, key_emb, labels, 0
        return query_emb, key_emb, None, 0

    all_query_emb = all_gather_with_grad(query_emb)
    all_key_emb = all_gather_with_grad(key_emb)

    all_labels = None
    if labels is not None:
        all_labels = concat_all_gather(labels)

    rank = dist.get_rank() 
    batch_size = query_emb.shape[0]
    rank_offset = rank * batch_size

    return all_query_emb, all_key_emb, all_labels, rank_offset