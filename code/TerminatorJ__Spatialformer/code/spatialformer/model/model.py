import torch
import torch.nn as nn
import torch.nn.functional as F

from .submodules.alibi import get_alibi
from .submodules.masked_conv import MaskedConv2d
from .submodules.modules import AltBlock, Conv1DBlock


class SqueezeformerBlock(nn.Module):
    def __init__(self,
                 dim=256,
                 kernel_size=17,
                 groups=4,
                 num_heads=4,
                 conv_expand=4,
                 attn_expand=4,
                 num_conv_block=1,
                 num_attn_block=1,
                 conv_dropout=0.1,
                 attn_dropout=0.1,
                 mlp_dropout=0.1,
                 drop_path=0.1,
                 activation='swish',
                 prenorm=True,
                 flash_attn=False,
                 attention_variant=None,
                 **kwargs):
        super().__init__(**kwargs)
        self.conv_blocks = nn.ModuleList([Conv1DBlock(dim,kernel_size,groups,1,1,conv_dropout,mlp_dropout,drop_path,conv_expand,activation,prenorm) for _ in range(num_conv_block)])
        self.attn_blocks = nn.ModuleList([AltBlock(dim,num_heads,attn_expand,attn_dropout,mlp_dropout,drop_path,activation,prenorm,flash_attn,attention_variant=attention_variant) for _ in range(num_attn_block)])


    def forward(self, inputs, mask=None, alibi_bias=None):
        x = inputs #(B,N,C)
        for block in self.conv_blocks:
            x = block(x, mask=mask)
        for block in self.attn_blocks:
            x = block(x, mask=mask, alibi_bias=alibi_bias)
        return x
    def get_attn(self):
        for block in self.attn_blocks:
            attns = block.self_attn.attn_score
        return attns

class BPPConvnet(nn.Module):
    def __init__(self, out_ch=4, **kwargs):
        super().__init__(**kwargs)
        self.conv1 = MaskedConv2d(1,64,kernel_size=7,bias=True)
        self.act1 = nn.ReLU()
        self.conv2 = MaskedConv2d(64,out_ch,kernel_size=7,bias=True)
        self.final_act = nn.Identity()

    def forward(self, bpp, mask=None):
        x = bpp
        x = self.conv1(x,mask)
        x = self.act1(x)
        x = self.conv2(x,mask)
        x = self.final_act(x)
        return x
        
class SpaEncoder(nn.Module):
    def __init__(self,
                 dim=384,
                 kernel_size=17,
                 groups=4,
                 num_heads=4,
                 num_layers=12,
                 conv_expand=4,
                 attn_expand=4,
                 num_conv_block=1,
                 num_attn_block=1,
                 conv_dropout=0.1,
                 attn_dropout=0.1,
                 mlp_dropout=0.1,
                 drop_path=0.1,
                 activation='swish',
                 prenorm=False,
                 bpp_size=None,
                 bpp=True,
                 bpp_scale=None,
                 flash_attn=False,
                 attention_variant=None,
                 **kwargs):
        super().__init__(**kwargs)
        self.dim = dim
        self.bpp = bpp
        self.bpp_scale = bpp_scale
        self.prenorm = prenorm
        self.emb_proj = nn.Linear(5*dim, dim)
        self.emb_dropout = nn.Dropout(0.1)
        self.norm = nn.LayerNorm(dim)
        # self.alibi_bias = nn.Parameter(get_alibi(512, num_heads), requires_grad=False)
        self.bpp_feature_proj = nn.Linear(3, dim)
        self.bpp_convnet = BPPConvnet(num_heads)
        self.num_heads = num_heads
        if bpp:
            self.bpp_weight = nn.Parameter(torch.ones(bpp_size))
            # self.contrl_weight = nn.Parameter(torch.ones(bpp_size))
        else:
            self.bpp_weight = None
            # self.contrl_weight = None
        self.layers = nn.ModuleList(
                    [SqueezeformerBlock(dim,kernel_size,groups,num_heads,conv_expand,attn_expand,num_conv_block,num_attn_block,conv_dropout,attn_dropout,mlp_dropout,drop_path,activation,prenorm,flash_attn,attention_variant=attention_variant) for _ in range(num_layers)])
    
    def forward(self, seq_embed, bpp=None, mask=None):
        x = seq_embed
        x = self.emb_dropout(x)
        x = self.norm(x)
        # Apply the learned weight to the bpp matrix
        if self.bpp:
            bpp = bpp * self.bpp_weight * self.bpp_scale
            # bpp = bpp * self.bpp_weight
            bpp = self.bpp_convnet(bpp.unsqueeze(1))

            # bpp = bpp * self.contrl_weight
            alibi_bias = get_alibi(x.size(1), self.num_heads).to(dtype=x.dtype, device=x.device).repeat(x.size(0), 1, 1, 1)
            alibi_bias = alibi_bias + bpp
            # bias = bpp 
        else:
            # bias = None
            alibi_bias = get_alibi(x.size(1), self.num_heads).to(dtype=x.dtype, device=x.device).repeat(x.size(0), 1, 1, 1)

        outputs = []
        attn_scores = []
        for layer in self.layers:
            x = layer(x, mask=mask, alibi_bias=alibi_bias)
            # x = layer(x, mask=mask, alibi_bias=bias)
            attn_score = layer.get_attn()
            if mask is not None and hasattr(layer, 'compute_mask'):
                mask = layer.compute_mask(x, mask)

            outputs.append(x)
            attn_scores.append(attn_score)
        
        return outputs, attn_scores

