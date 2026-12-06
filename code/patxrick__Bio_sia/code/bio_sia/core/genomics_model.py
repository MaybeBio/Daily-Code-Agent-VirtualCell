"""
Genomics Foundation Model - Geneformer/scGPT Backbone
"""

import torch
import torch.nn as nn
from typing import Optional, Dict, Any
import warnings

try:
    from transformers import AutoModel, AutoTokenizer
    HAS_TRANSFORMERS = True
except ImportError:
    HAS_TRANSFORMERS = False

class GenomicsTransformer(nn.Module):
    """Wrapper for pretrained genomics transformer with LoRA support"""
    
    def __init__(self, model_name: str = "geneformer-2.0", device: str = "cuda",
                 use_pretrained: bool = True):
        super().__init__()
        self.device = device if torch.cuda.is_available() else "cpu"
        self.model_name = model_name
        
        if use_pretrained and HAS_TRANSFORMERS:
            try:
                self.model = AutoModel.from_pretrained(model_name)
                self.tokenizer = AutoTokenizer.from_pretrained(model_name)
                print(f"✅ Loaded model: {model_name}")
            except Exception as e:
                print(f"⚠️ Model not found: {e}")
                print("   Using linear projection model")
                self.model = nn.Linear(1024, 1024)
        else:
            print("⚠️ Using linear projection model")
            self.model = nn.Linear(1024, 1024)
        
        self.model.to(self.device)
    
    def forward(self, x, gene_embeddings: Optional[torch.Tensor] = None):
        """Forward pass through transformer"""
        x = x.to(self.device)
        
        if HAS_TRANSFORMERS and hasattr(self.model, 'config'):
            if gene_embeddings is not None:
                outputs = self.model(inputs_embeds=x)
            else:
                outputs = self.model(x)
            return outputs.last_hidden_state
        else:
            return self.model(x)
    
    def get_embedding_dim(self) -> int:
        """Get embedding dimension of the model"""
        if hasattr(self.model, 'config'):
            return self.model.config.hidden_size
        return 1024
