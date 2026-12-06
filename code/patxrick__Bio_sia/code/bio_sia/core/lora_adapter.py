"""
LoRA (Low-Rank Adaptation) Implementation
W = W0 + B * A
"""

import torch
import torch.nn as nn
from typing import List, Tuple

class LoRALayer(nn.Module):
    """
    Low-rank adaptation layer
    
    W = W0 + B * A
    where A ∈ R^(r×k), B ∈ R^(d×r), r << min(d, k)
    """
    
    def __init__(self, original_layer: nn.Linear, rank: int = 8, alpha: int = 16):
        super().__init__()
        self.original = original_layer
        self.rank = rank
        self.alpha = alpha
        
        # Freeze original weights
        for param in self.original.parameters():
            param.requires_grad = False
        
        # Initialize LoRA matrices
        in_features = original_layer.in_features
        out_features = original_layer.out_features
        
        self.A = nn.Parameter(torch.randn(rank, in_features) * 0.01)
        self.B = nn.Parameter(torch.randn(out_features, rank) * 0.01)
        
        # Scaling factor
        self.scaling = alpha / rank
    
    def forward(self, x):
        """Forward pass with LoRA"""
        # Original forward
        original_output = self.original(x)
        
        # LoRA contribution: x * A^T * B^T
        lora_output = (x @ self.A.T) @ self.B.T
        
        return original_output + self.scaling * lora_output

class LoRAAdapter:
    """Apply LoRA to all linear layers in a model"""
    
    def __init__(self, model, rank: int = 8, alpha: int = 16):
        self.model = model
        self.rank = rank
        self.alpha = alpha
        self.lora_layers = []
        
        # Replace linear layers with LoRA layers
        self._apply_lora(model)
        print(f"✅ Applied LoRA to {len(self.lora_layers)} layers")
    
    def _apply_lora(self, module):
        for name, child in module.named_children():
            if isinstance(child, nn.Linear):
                # Replace with LoRA layer
                lora_layer = LoRALayer(child, self.rank, self.alpha)
                setattr(module, name, lora_layer)
                self.lora_layers.append(lora_layer)
            else:
                self._apply_lora(child)
    
    def get_trainable_parameters(self) -> List[nn.Parameter]:
        """Get only LoRA parameters for training"""
        params = []
        for layer in self.lora_layers:
            params.append(layer.A)
            params.append(layer.B)
        return params
    
    def get_trainable_param_count(self) -> int:
        """Count trainable parameters"""
        total = 0
        for layer in self.lora_layers:
            total += layer.A.numel() + layer.B.numel()
        return total
