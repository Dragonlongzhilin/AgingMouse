import torch
import torch.nn as nn
from vendor import train_eat_5fold_v3 as core

class CrossModalityBlock(nn.Module):
    def __init__(self):
        super().__init__()
        self.attention = nn.MultiheadAttention(128, 4, dropout=.1, batch_first=True)
        self.norm1, self.norm2 = nn.LayerNorm(128), nn.LayerNorm(128)
        self.drop1, self.drop2 = nn.Dropout(.1), nn.Dropout(.1)
        self.ff = nn.Sequential(nn.Linear(128, 256), nn.GELU(), nn.Dropout(.1), nn.Linear(256, 128))

    def forward(self, embeds, present):
        # Each mark is one token: QK^T is [batch, heads, 6, 6].
        embeds = embeds.masked_fill(~present.unsqueeze(-1), 0.)
        safe_present = present.clone()
        safe_present[~present.any(1), 0] = True  # avoid an all-masked softmax
        update, weights = self.attention(embeds, embeds, embeds,
            key_padding_mask=~safe_present, need_weights=True, average_attn_weights=False)
        mixed = self.norm1(embeds + self.drop1(update))
        mixed = self.norm2(mixed + self.drop2(self.ff(mixed)))
        mixed = mixed.masked_fill(~present.unsqueeze(-1), 0.)
        weights = weights.masked_fill(~present[:, None, :, None], 0.)
        weights = weights.masked_fill(~present[:, None, None, :], 0.)
        return mixed, weights


class V4Model(core.EATHistoneTransformer):
    def __init__(self, marks):
        # Construct all original parameters first, preserving their seeded initialization.
        super().__init__(marks=marks, input_dim=5, d_model=128, nhead=4,
            num_layers=2, ff_dim=256, dropout=.1, mlp_hidden=128, num_classes=3)
        self.cross_modality = CrossModalityBlock()

    def forward(self, batch_modalities):
        embeds = torch.stack([self.modality_nets[mark](batch_modalities[mark]['x'],
            batch_modalities[mark]['padding_mask']) for mark in self.marks], dim=1)
        present = torch.stack([batch_modalities[mark]['modality_present'] for mark in self.marks], dim=1)
        output = {}
        if hasattr(self, 'cross_modality'):
            embeds, output['cross_attention'] = self.cross_modality(embeds, present)
        gene_embed, weights = self.aggregator(embeds, present)
        output.update(logits=self.classifier(gene_embed), gene_embed=gene_embed,
                      modality_embeds=embeds, attn_weights=weights)
        return output

