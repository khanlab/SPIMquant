#
# The MIT License (MIT)
#
# Copyright (c) 2022 Cyril Achard, Maxime Vidal, Mackenzie Mathis
#
# Permission is hereby granted, free of charge, to any person obtaining a copy
# of this software and associated documentation files (the "Software"), to deal
# in the Software without restriction, including without limitation the rights
# to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
# copies of the Software, and to permit persons to whom the Software is
# furnished to do so, subject to the following conditions:
#
# The above copyright notice and this permission notice shall be included in
# all copies or substantial portions of the Software.
#
# THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
# IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
# FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
# AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
# LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
# OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN
# THE SOFTWARE.
"""CellSeg3D's WNet3D encoder (the other CellSeg3D networks are MONAI's own).

Vendored from AdaptiveMotorControlLab/CellSeg3D (MIT, above), commit
81c620c40afd7ec2d7c32835632c1817d2c8749d,
``napari_cellseg3d/code_models/models/wnet/model.py``: a 3D version of W-Net
(Xia & Kulis 2017, arXiv:1711.08506).

Changes from the source:
  * Only the encoder UNet is kept; the decoder is used in training only, and
    its weights (``decoder.*``) are dropped when loading.
  * Commented-out layers (a fifth level, batch norm, device handling) and the
    unused fifth channel count are removed.
  * The final softmax is left to the caller, as in CellSeg3D's inference
    wrapper (``softmax=False``), so ``forward`` returns the class scores.
  * Module names, nesting and order are unchanged, so the published state dict
    loads with ``strict=True``.
"""

import torch
import torch.nn as nn

NUM_GROUPS = 4


def _norm_block(convs, out_channels, dropout):
    return [
        *convs,
        nn.ReLU(),
        nn.Dropout(p=dropout),
        nn.GroupNorm(num_groups=NUM_GROUPS, num_channels=out_channels),
    ]


class InBlock(nn.Module):
    def __init__(self, in_channels, out_channels, dropout):
        super().__init__()
        self.module = nn.Sequential(
            *_norm_block(
                [nn.Conv3d(in_channels, out_channels, 3, padding=1)],
                out_channels,
                dropout,
            ),
            *_norm_block(
                [nn.Conv3d(out_channels, out_channels, 3, padding=1)],
                out_channels,
                dropout,
            ),
        )

    def forward(self, x):
        return self.module(x)


class Block(nn.Module):
    """Two stages, each a 3x3x3 then a 1x1x1 convolution."""

    def __init__(self, in_channels, out_channels, dropout):
        super().__init__()
        self.module = nn.Sequential(
            *_norm_block(
                [
                    nn.Conv3d(in_channels, in_channels, 3, padding=1),
                    nn.Conv3d(in_channels, out_channels, 1),
                ],
                out_channels,
                dropout,
            ),
            *_norm_block(
                [
                    nn.Conv3d(out_channels, out_channels, 3, padding=1),
                    nn.Conv3d(out_channels, out_channels, 1),
                ],
                out_channels,
                dropout,
            ),
        )

    def forward(self, x):
        return self.module(x)


class OutBlock(nn.Module):
    def __init__(self, in_channels, out_channels, dropout):
        super().__init__()
        self.module = nn.Sequential(
            *_norm_block(
                [nn.Conv3d(in_channels, 64, 3, padding=1)],
                64,
                dropout,
            ),
            *_norm_block([nn.Conv3d(64, 64, 3, padding=1)], 64, dropout),
            nn.Conv3d(64, out_channels, 1),
        )

    def forward(self, x):
        return self.module(x)


class UNet(nn.Module):
    """One half of W-Net: three down / up steps. Returns class scores."""

    def __init__(
        self, in_channels, out_channels, channels=(64, 128, 256, 512), dropout=0.65
    ):
        super().__init__()
        c0, c1, c2, c3 = channels
        self.max_pool = nn.MaxPool3d(2)
        self.in_b = InBlock(in_channels, c0, dropout)
        self.conv1 = Block(c0, c1, dropout)
        self.conv2 = Block(c1, c2, dropout)
        self.bot = Block(c2, c3, dropout)
        self.deconv2 = Block(c3, c2, dropout)
        self.deconv3 = Block(c2, c1, dropout)
        self.out_b = OutBlock(c1, out_channels, dropout)
        self.conv_trans2 = nn.ConvTranspose3d(c3, c2, 2, stride=2)
        self.conv_trans3 = nn.ConvTranspose3d(c2, c1, 2, stride=2)
        self.conv_trans_out = nn.ConvTranspose3d(c1, c0, 2, stride=2)

    def forward(self, x):
        in_b = self.in_b(x)
        c1 = self.conv1(self.max_pool(in_b))
        c2 = self.conv2(self.max_pool(c1))
        x = self.bot(self.max_pool(c2))
        x = self.deconv2(torch.cat([c2, self.conv_trans2(x)], dim=1))
        x = self.deconv3(torch.cat([c1, self.conv_trans3(x)], dim=1))
        return self.out_b(torch.cat([in_b, self.conv_trans_out(x)], dim=1))


class WNetEncoder(nn.Module):
    """WNet3D's segmentation half: (B, 1, x, y, z) -> (B, 2, x, y, z) scores."""

    def __init__(self, in_channels=1, out_channels=2, dropout=0.65):
        super().__init__()
        self.encoder = UNet(in_channels, out_channels, dropout=dropout)

    def forward(self, x):
        return self.encoder(x)
