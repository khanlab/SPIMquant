# Copyright (c) MONAI Consortium
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#     http://www.apache.org/licenses/LICENSE-2.0
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.
#
# Vendored unchanged from khanlab/spim-adapt, src/spim_adapt/segmenters/ace_arch.py (commit 36e991c), where it is
# tested against MIRACL's container (tests/test_ace_arch.py). Edit it there, not here.
"""MIRACL ACE's network architectures (UNet, UNETR), copied from MONAI 0.9.dev2202.

ACE's models were built and trained with ``monai-weekly==0.9.dev2202``, the version
in the MIRACL container. Newer MONAI changed these classes; a rebuild with
MONAI 1.x gives a different UNETR (relative error ~0.9). This module freezes
the 0.9 definitions as plain PyTorch, so ACE's original ``.pth`` weights load with
``strict=True`` and compute what ACE computes, on current torch, without MIRACL,
MONAI or einops.

Source: ``monai_weekly-0.9.dev2202-py3-none-any.whl`` from PyPI (sha256 prefix
29348367a487d358), files ``networks/nets/{unet,unetr,vit}.py`` and
``networks/blocks/{convolutions,acti_norm,dynunet_block,unetr_block,patchembedding,
transformerblock,selfattention,mlp}.py``, ``networks/layers/{convutils,simplelayers,utils}.py``.

Changes from the MONAI 0.9 source (Apache-2.0 section 4b):
  * Only the code paths ACE uses are kept. These are 3D only; UNETR uses
    ``pos_embed="conv"`` without classification; norm, activation and dropout
    choices are as in ACE.
  * MONAI's layer factories (``Conv[...]``, ``Norm[...]``, ``Act[...]``,
    ``Dropout[...]``) are replaced by the torch classes they return for these
    arguments: ``nn.Conv3d``, ``nn.ConvTranspose3d``, ``nn.BatchNorm3d`` /
    ``nn.InstanceNorm3d``, ``nn.PReLU`` / ``nn.LeakyReLU``, and ``nn.Dropout``
    (dropout_dim=1).
  * ``einops.rearrange`` in the self-attention block is replaced by the same
    ``reshape``/``permute``, which is exact.
  * Deprecated ``dimensions`` arguments, docstrings and weight initialisation
    (irrelevant when weights are loaded) are removed; type hints are simplified.
  * Module names, nesting and order are unchanged, so state_dict keys are
    identical to ACE's checkpoints.

Note on UnetResBlock: in 0.9 it ALWAYS creates ``conv3``/``norm3`` (so the
checkpoint has them), but applies them only if the channels or stride change.
Newer MONAI creates them only when used, so they must not be "restored" as
active layers.
"""

from typing import Optional, Sequence, Tuple, Union

import numpy as np
import torch
import torch.nn as nn

IntOrSeq = Union[Sequence[int], int]

# ACE's settings, from MIRACL's seg/config_unetr.yml and ace_prepare_model_transform.py
ACE_UNET = dict(
    spatial_dims=3,
    in_channels=1,
    out_channels=2,
    channels=(16, 32, 64, 128, 256),
    strides=(2, 2, 2, 2),
    num_res_units=2,
    dropout=0.2,
    norm="batch",
)
ACE_UNETR = dict(
    in_channels=1,
    out_channels=2,
    img_size=(96, 96, 96),
    feature_size=16,
    hidden_size=768,
    mlp_dim=3072,
    num_heads=12,
    dropout_rate=0.2,
    res_block=True,
    norm_name="batch",
)


# ----------------------------------------------------------------------------
# layer factories (monai/networks/layers/factories.py, utils.py), resolved
# ----------------------------------------------------------------------------


def _split_args(args):
    if isinstance(args, str):
        return args, {}
    name, kw = args
    return name, dict(kw)


def get_norm_layer(name, spatial_dims=3, channels=1):
    name, kw = _split_args(name)
    if spatial_dims != 3:
        raise NotImplementedError("3D only")
    cls = {"batch": nn.BatchNorm3d, "instance": nn.InstanceNorm3d}[name.lower()]
    kw.setdefault("num_features", channels)
    return cls(**kw)


def get_act_layer(name):
    name, kw = _split_args(name)
    cls = {"prelu": nn.PReLU, "leakyrelu": nn.LeakyReLU, "relu": nn.ReLU}[name.lower()]
    return cls(**kw)


def get_dropout_layer(p, dropout_dim=1):
    if not isinstance(p, (int, float)):
        raise NotImplementedError("only a dropout probability is supported")
    return (nn.Dropout, nn.Dropout2d, nn.Dropout3d)[dropout_dim - 1](p=float(p))


# ----------------------------------------------------------------------------
# monai/networks/layers/convutils.py, simplelayers.py
# ----------------------------------------------------------------------------


def same_padding(kernel_size, dilation=1):
    k = np.atleast_1d(kernel_size)
    d = np.atleast_1d(dilation)
    if np.any((k - 1) * dilation % 2 == 1):
        raise NotImplementedError(
            "Same padding not available for kernel_size=%s and dilation=%s." % (k, d)
        )
    p = tuple(int(v) for v in (k - 1) / 2 * d)
    return p if len(p) > 1 else p[0]


def stride_minus_kernel_padding(kernel_size, stride):
    p = tuple(int(v) for v in np.atleast_1d(stride) - np.atleast_1d(kernel_size))
    return p if len(p) > 1 else p[0]


class SkipConnection(nn.Module):
    """Concatenate the input with the output of ``submodule`` (mode 'cat', dim 1)."""

    def __init__(self, submodule, dim=1):
        super().__init__()
        self.submodule = submodule
        self.dim = dim

    def forward(self, x):
        return torch.cat([x, self.submodule(x)], dim=self.dim)


# ----------------------------------------------------------------------------
# monai/networks/blocks/acti_norm.py, convolutions.py
# ----------------------------------------------------------------------------


class ADN(nn.Sequential):
    """Norm / Dropout / Activation in the given order (submodules named 'N', 'D', 'A')."""

    def __init__(
        self,
        ordering="NDA",
        in_channels=None,
        act="RELU",
        norm=None,
        norm_dim=None,
        dropout=None,
        dropout_dim=None,
    ):
        super().__init__()
        op = {"A": None, "D": None, "N": None}
        if norm is not None:
            op["N"] = get_norm_layer(
                norm, spatial_dims=norm_dim or dropout_dim, channels=in_channels
            )
        if act is not None:
            op["A"] = get_act_layer(act)
        if dropout is not None:
            op["D"] = get_dropout_layer(dropout, dropout_dim=dropout_dim or norm_dim)
        for item in ordering.upper():
            if op[item] is not None:
                self.add_module(item, op[item])


class Convolution(nn.Sequential):
    """Conv (or transposed conv) as submodule 'conv', then optional ADN as 'adn'."""

    def __init__(
        self,
        spatial_dims,
        in_channels,
        out_channels,
        strides: IntOrSeq = 1,
        kernel_size: IntOrSeq = 3,
        adn_ordering="NDA",
        act="PRELU",
        norm="INSTANCE",
        dropout=None,
        dropout_dim=1,
        dilation: IntOrSeq = 1,
        groups=1,
        bias=True,
        conv_only=False,
        is_transposed=False,
        padding=None,
        output_padding=None,
    ):
        super().__init__()
        if spatial_dims != 3:
            raise NotImplementedError("3D only")
        self.dimensions = spatial_dims
        self.in_channels = in_channels
        self.out_channels = out_channels
        self.is_transposed = is_transposed
        if padding is None:
            padding = same_padding(kernel_size, dilation)
        if is_transposed:
            if output_padding is None:
                output_padding = stride_minus_kernel_padding(1, strides)
            conv = nn.ConvTranspose3d(
                in_channels,
                out_channels,
                kernel_size=kernel_size,
                stride=strides,
                padding=padding,
                output_padding=output_padding,
                groups=groups,
                bias=bias,
                dilation=dilation,
            )
        else:
            conv = nn.Conv3d(
                in_channels,
                out_channels,
                kernel_size=kernel_size,
                stride=strides,
                padding=padding,
                dilation=dilation,
                groups=groups,
                bias=bias,
            )
        self.add_module("conv", conv)
        if not conv_only:
            self.add_module(
                "adn",
                ADN(
                    ordering=adn_ordering,
                    in_channels=out_channels,
                    act=act,
                    norm=norm,
                    norm_dim=self.dimensions,
                    dropout=dropout,
                    dropout_dim=dropout_dim,
                ),
            )


class ResidualUnit(nn.Module):
    def __init__(
        self,
        spatial_dims,
        in_channels,
        out_channels,
        strides: IntOrSeq = 1,
        kernel_size: IntOrSeq = 3,
        subunits=2,
        adn_ordering="NDA",
        act="PRELU",
        norm="INSTANCE",
        dropout=None,
        dropout_dim=1,
        dilation: IntOrSeq = 1,
        bias=True,
        last_conv_only=False,
        padding=None,
    ):
        super().__init__()
        self.dimensions = spatial_dims
        self.in_channels = in_channels
        self.out_channels = out_channels
        self.conv = nn.Sequential()
        self.residual = nn.Identity()
        if not padding:
            padding = same_padding(kernel_size, dilation)
        schannels, sstrides = in_channels, strides
        subunits = max(1, subunits)
        for su in range(subunits):
            conv_only = last_conv_only and su == (subunits - 1)
            unit = Convolution(
                self.dimensions,
                schannels,
                out_channels,
                strides=sstrides,
                kernel_size=kernel_size,
                adn_ordering=adn_ordering,
                act=act,
                norm=norm,
                dropout=dropout,
                dropout_dim=dropout_dim,
                dilation=dilation,
                bias=bias,
                conv_only=conv_only,
                padding=padding,
            )
            self.conv.add_module("unit%d" % su, unit)
            schannels, sstrides = out_channels, 1
        if np.prod(strides) != 1 or in_channels != out_channels:
            rkernel_size, rpadding = kernel_size, padding
            if (
                np.prod(strides) == 1
            ):  # only the number of channels changes: 1x1 kernel, no padding
                rkernel_size, rpadding = 1, 0
            self.residual = nn.Conv3d(
                in_channels, out_channels, rkernel_size, strides, rpadding, bias=bias
            )

    def forward(self, x):
        res = self.residual(x)
        cx = self.conv(x)
        return cx + res


# ----------------------------------------------------------------------------
# monai/networks/nets/unet.py
# ----------------------------------------------------------------------------


class UNet(nn.Module):
    def __init__(
        self,
        spatial_dims,
        in_channels,
        out_channels,
        channels: Sequence[int],
        strides: Sequence[int],
        kernel_size: IntOrSeq = 3,
        up_kernel_size: IntOrSeq = 3,
        num_res_units=0,
        act="PRELU",
        norm="INSTANCE",
        dropout=0.0,
        bias=True,
    ):
        super().__init__()
        if len(channels) < 2:
            raise ValueError("the length of `channels` should be no less than 2.")
        if len(strides) < len(channels) - 1:
            raise ValueError(
                "the length of `strides` should equal to `len(channels) - 1`."
            )
        self.dimensions = spatial_dims
        self.in_channels = in_channels
        self.out_channels = out_channels
        self.channels = channels
        self.strides = strides
        self.kernel_size = kernel_size
        self.up_kernel_size = up_kernel_size
        self.num_res_units = num_res_units
        self.act = act
        self.norm = norm
        self.dropout = dropout
        self.bias = bias

        def _create_block(inc, outc, channels, strides, is_top):
            c, s = channels[0], strides[0]
            if len(channels) > 2:
                subblock = _create_block(c, c, channels[1:], strides[1:], False)
                upc = c * 2
            else:
                subblock = self._get_bottom_layer(c, channels[1])
                upc = c + channels[1]
            down = self._get_down_layer(inc, c, s, is_top)
            up = self._get_up_layer(upc, outc, s, is_top)
            return nn.Sequential(down, SkipConnection(subblock), up)

        self.model = _create_block(
            in_channels, out_channels, self.channels, self.strides, True
        )

    def _get_down_layer(self, in_channels, out_channels, strides, is_top):
        if self.num_res_units > 0:
            return ResidualUnit(
                self.dimensions,
                in_channels,
                out_channels,
                strides=strides,
                kernel_size=self.kernel_size,
                subunits=self.num_res_units,
                act=self.act,
                norm=self.norm,
                dropout=self.dropout,
                bias=self.bias,
            )
        return Convolution(
            self.dimensions,
            in_channels,
            out_channels,
            strides=strides,
            kernel_size=self.kernel_size,
            act=self.act,
            norm=self.norm,
            dropout=self.dropout,
            bias=self.bias,
        )

    def _get_bottom_layer(self, in_channels, out_channels):
        return self._get_down_layer(in_channels, out_channels, 1, False)

    def _get_up_layer(self, in_channels, out_channels, strides, is_top):
        conv = Convolution(
            self.dimensions,
            in_channels,
            out_channels,
            strides=strides,
            kernel_size=self.up_kernel_size,
            act=self.act,
            norm=self.norm,
            dropout=self.dropout,
            bias=self.bias,
            conv_only=is_top and self.num_res_units == 0,
            is_transposed=True,
        )
        if self.num_res_units > 0:
            ru = ResidualUnit(
                self.dimensions,
                out_channels,
                out_channels,
                strides=1,
                kernel_size=self.kernel_size,
                subunits=1,
                act=self.act,
                norm=self.norm,
                dropout=self.dropout,
                bias=self.bias,
                last_conv_only=is_top,
            )
            conv = nn.Sequential(conv, ru)
        return conv

    def forward(self, x):
        return self.model(x)


# ----------------------------------------------------------------------------
# monai/networks/blocks/dynunet_block.py
# ----------------------------------------------------------------------------


def get_padding(kernel_size, stride):
    p = (np.atleast_1d(kernel_size) - np.atleast_1d(stride) + 1) / 2
    if np.min(p) < 0:
        raise AssertionError(
            "padding value should not be negative, please change the kernel size and/or stride."
        )
    p = tuple(int(v) for v in p)
    return p if len(p) > 1 else p[0]


def get_output_padding(kernel_size, stride, padding):
    p = 2 * np.atleast_1d(padding) + np.atleast_1d(stride) - np.atleast_1d(kernel_size)
    if np.min(p) < 0:
        raise AssertionError(
            "out_padding value should not be negative, please change the kernel size and/or stride."
        )
    p = tuple(int(v) for v in p)
    return p if len(p) > 1 else p[0]


def get_conv_layer(
    spatial_dims,
    in_channels,
    out_channels,
    kernel_size: IntOrSeq = 3,
    stride: IntOrSeq = 1,
    act="PRELU",
    norm="INSTANCE",
    dropout=None,
    bias=False,
    conv_only=True,
    is_transposed=False,
):
    padding = get_padding(kernel_size, stride)
    output_padding = (
        get_output_padding(kernel_size, stride, padding) if is_transposed else None
    )
    return Convolution(
        spatial_dims,
        in_channels,
        out_channels,
        strides=stride,
        kernel_size=kernel_size,
        act=act,
        norm=norm,
        dropout=dropout,
        bias=bias,
        conv_only=conv_only,
        is_transposed=is_transposed,
        padding=padding,
        output_padding=output_padding,
    )


LEAKY = ("leakyrelu", {"inplace": True, "negative_slope": 0.01})


class UnetResBlock(nn.Module):
    def __init__(
        self,
        spatial_dims,
        in_channels,
        out_channels,
        kernel_size,
        stride,
        norm_name,
        act_name=LEAKY,
        dropout=None,
    ):
        super().__init__()
        self.conv1 = get_conv_layer(
            spatial_dims,
            in_channels,
            out_channels,
            kernel_size=kernel_size,
            stride=stride,
            dropout=dropout,
            conv_only=True,
        )
        self.conv2 = get_conv_layer(
            spatial_dims,
            out_channels,
            out_channels,
            kernel_size=kernel_size,
            stride=1,
            dropout=dropout,
            conv_only=True,
        )
        # always created (present in ACE's checkpoints), applied only if self.downsample
        self.conv3 = get_conv_layer(
            spatial_dims,
            in_channels,
            out_channels,
            kernel_size=1,
            stride=stride,
            dropout=dropout,
            conv_only=True,
        )
        self.lrelu = get_act_layer(act_name)
        self.norm1 = get_norm_layer(
            norm_name, spatial_dims=spatial_dims, channels=out_channels
        )
        self.norm2 = get_norm_layer(
            norm_name, spatial_dims=spatial_dims, channels=out_channels
        )
        self.norm3 = get_norm_layer(
            norm_name, spatial_dims=spatial_dims, channels=out_channels
        )
        self.downsample = in_channels != out_channels
        if not np.all(np.atleast_1d(stride) == 1):
            self.downsample = True

    def forward(self, inp):
        residual = inp
        out = self.conv1(inp)
        out = self.norm1(out)
        out = self.lrelu(out)
        out = self.conv2(out)
        out = self.norm2(out)
        if self.downsample:
            residual = self.conv3(residual)
            residual = self.norm3(residual)
        out += residual
        out = self.lrelu(out)
        return out


class UnetBasicBlock(nn.Module):
    def __init__(
        self,
        spatial_dims,
        in_channels,
        out_channels,
        kernel_size,
        stride,
        norm_name,
        act_name=LEAKY,
        dropout=None,
    ):
        super().__init__()
        self.conv1 = get_conv_layer(
            spatial_dims,
            in_channels,
            out_channels,
            kernel_size=kernel_size,
            stride=stride,
            dropout=dropout,
            conv_only=True,
        )
        self.conv2 = get_conv_layer(
            spatial_dims,
            out_channels,
            out_channels,
            kernel_size=kernel_size,
            stride=1,
            dropout=dropout,
            conv_only=True,
        )
        self.lrelu = get_act_layer(act_name)
        self.norm1 = get_norm_layer(
            norm_name, spatial_dims=spatial_dims, channels=out_channels
        )
        self.norm2 = get_norm_layer(
            norm_name, spatial_dims=spatial_dims, channels=out_channels
        )

    def forward(self, inp):
        out = self.lrelu(self.norm1(self.conv1(inp)))
        return self.lrelu(self.norm2(self.conv2(out)))


class UnetOutBlock(nn.Module):
    def __init__(self, spatial_dims, in_channels, out_channels, dropout=None):
        super().__init__()
        self.conv = get_conv_layer(
            spatial_dims,
            in_channels,
            out_channels,
            kernel_size=1,
            stride=1,
            dropout=dropout,
            bias=True,
            conv_only=True,
        )

    def forward(self, inp):
        return self.conv(inp)


# ----------------------------------------------------------------------------
# monai/networks/blocks/unetr_block.py
# ----------------------------------------------------------------------------


class UnetrUpBlock(nn.Module):
    def __init__(
        self,
        spatial_dims,
        in_channels,
        out_channels,
        kernel_size,
        upsample_kernel_size,
        norm_name,
        res_block=False,
    ):
        super().__init__()
        self.transp_conv = get_conv_layer(
            spatial_dims,
            in_channels,
            out_channels,
            kernel_size=upsample_kernel_size,
            stride=upsample_kernel_size,
            conv_only=True,
            is_transposed=True,
        )
        block = UnetResBlock if res_block else UnetBasicBlock
        self.conv_block = block(
            spatial_dims,
            out_channels + out_channels,
            out_channels,
            kernel_size=kernel_size,
            stride=1,
            norm_name=norm_name,
        )

    def forward(self, inp, skip):
        out = self.transp_conv(inp)
        out = torch.cat((out, skip), dim=1)
        return self.conv_block(out)


class UnetrPrUpBlock(nn.Module):
    def __init__(
        self,
        spatial_dims,
        in_channels,
        out_channels,
        num_layer,
        kernel_size,
        stride,
        upsample_kernel_size,
        norm_name,
        conv_block=False,
        res_block=False,
    ):
        super().__init__()
        up = dict(
            kernel_size=upsample_kernel_size,
            stride=upsample_kernel_size,
            conv_only=True,
            is_transposed=True,
        )
        self.transp_conv_init = get_conv_layer(
            spatial_dims, in_channels, out_channels, **up
        )
        if conv_block:
            block = UnetResBlock if res_block else UnetBasicBlock
            self.blocks = nn.ModuleList(
                [
                    nn.Sequential(
                        get_conv_layer(spatial_dims, out_channels, out_channels, **up),
                        block(
                            spatial_dims=spatial_dims,
                            in_channels=out_channels,
                            out_channels=out_channels,
                            kernel_size=kernel_size,
                            stride=stride,
                            norm_name=norm_name,
                        ),
                    )
                    for _ in range(num_layer)
                ]
            )
        else:
            self.blocks = nn.ModuleList(
                [
                    get_conv_layer(spatial_dims, out_channels, out_channels, **up)
                    for _ in range(num_layer)
                ]
            )

    def forward(self, x):
        x = self.transp_conv_init(x)
        for blk in self.blocks:
            x = blk(x)
        return x


class UnetrBasicBlock(nn.Module):
    def __init__(
        self,
        spatial_dims,
        in_channels,
        out_channels,
        kernel_size,
        stride,
        norm_name,
        res_block=False,
    ):
        super().__init__()
        block = UnetResBlock if res_block else UnetBasicBlock
        self.layer = block(
            spatial_dims=spatial_dims,
            in_channels=in_channels,
            out_channels=out_channels,
            kernel_size=kernel_size,
            stride=stride,
            norm_name=norm_name,
        )

    def forward(self, inp):
        return self.layer(inp)


# ----------------------------------------------------------------------------
# monai/networks/blocks/{patchembedding,mlp,selfattention,transformerblock}.py, nets/vit.py
# ----------------------------------------------------------------------------


class PatchEmbeddingBlock(nn.Module):
    """Conv patch embedding ('conv' mode) + learned position embeddings + dropout."""

    def __init__(
        self,
        in_channels,
        img_size,
        patch_size,
        hidden_size,
        num_heads,
        pos_embed="conv",
        dropout_rate=0.0,
        spatial_dims=3,
    ):
        super().__init__()
        if pos_embed != "conv":
            raise NotImplementedError("ACE uses pos_embed='conv'")
        if hidden_size % num_heads != 0:
            raise ValueError("hidden size should be divisible by num_heads.")
        img_size = _rep(img_size, spatial_dims)
        patch_size = _rep(patch_size, spatial_dims)
        for m, p in zip(img_size, patch_size):
            if m < p:
                raise ValueError("patch_size should be smaller than img_size.")
        self.pos_embed = pos_embed
        self.n_patches = int(np.prod([i // p for i, p in zip(img_size, patch_size)]))
        self.patch_dim = in_channels * int(np.prod(patch_size))
        self.patch_embeddings = nn.Conv3d(
            in_channels, hidden_size, kernel_size=patch_size, stride=patch_size
        )
        self.position_embeddings = nn.Parameter(
            torch.zeros(1, self.n_patches, hidden_size)
        )
        self.dropout = nn.Dropout(dropout_rate)

    def forward(self, x):
        x = self.patch_embeddings(x)
        x = x.flatten(2).transpose(-1, -2)
        return self.dropout(x + self.position_embeddings)


class MLPBlock(nn.Module):
    def __init__(self, hidden_size, mlp_dim, dropout_rate=0.0):
        super().__init__()
        self.linear1 = nn.Linear(hidden_size, mlp_dim)
        self.linear2 = nn.Linear(mlp_dim, hidden_size)
        self.fn = nn.GELU()
        self.drop1 = nn.Dropout(dropout_rate)
        self.drop2 = nn.Dropout(dropout_rate)

    def forward(self, x):
        x = self.drop1(self.fn(self.linear1(x)))
        return self.drop2(self.linear2(x))


class SABlock(nn.Module):
    def __init__(self, hidden_size, num_heads, dropout_rate=0.0):
        super().__init__()
        if hidden_size % num_heads != 0:
            raise ValueError("hidden size should be divisible by num_heads.")
        self.num_heads = num_heads
        self.out_proj = nn.Linear(hidden_size, hidden_size)
        self.qkv = nn.Linear(hidden_size, hidden_size * 3, bias=False)
        self.drop_output = nn.Dropout(dropout_rate)
        self.drop_weights = nn.Dropout(dropout_rate)
        self.head_dim = hidden_size // num_heads
        self.scale = self.head_dim**-0.5

    def forward(self, x):
        b, n, _ = x.shape
        # einops: "b h (qkv l d) -> qkv b l h d" with qkv=3, l=num_heads (h = tokens here)
        q, k, v = (
            self.qkv(x)
            .reshape(b, n, 3, self.num_heads, self.head_dim)
            .permute(2, 0, 3, 1, 4)
        )
        att_mat = (torch.einsum("blxd,blyd->blxy", q, k) * self.scale).softmax(dim=-1)
        att_mat = self.drop_weights(att_mat)
        x = torch.einsum("bhxy,bhyd->bhxd", att_mat, v)
        # einops: "b h l d -> b l (h d)" (h = heads, l = tokens here)
        x = x.permute(0, 2, 1, 3).reshape(b, n, self.num_heads * self.head_dim)
        return self.drop_output(self.out_proj(x))


class TransformerBlock(nn.Module):
    def __init__(self, hidden_size, mlp_dim, num_heads, dropout_rate=0.0):
        super().__init__()
        self.mlp = MLPBlock(hidden_size, mlp_dim, dropout_rate)
        self.norm1 = nn.LayerNorm(hidden_size)
        self.attn = SABlock(hidden_size, num_heads, dropout_rate)
        self.norm2 = nn.LayerNorm(hidden_size)

    def forward(self, x):
        x = x + self.attn(self.norm1(x))
        return x + self.mlp(self.norm2(x))


class ViT(nn.Module):
    """Segmentation backbone (classification=False): returns (normed tokens, per-block hidden states)."""

    def __init__(
        self,
        in_channels,
        img_size,
        patch_size,
        hidden_size=768,
        mlp_dim=3072,
        num_layers=12,
        num_heads=12,
        pos_embed="conv",
        dropout_rate=0.0,
        spatial_dims=3,
    ):
        super().__init__()
        self.classification = False
        self.patch_embedding = PatchEmbeddingBlock(
            in_channels,
            img_size,
            patch_size,
            hidden_size,
            num_heads,
            pos_embed,
            dropout_rate,
            spatial_dims,
        )
        self.blocks = nn.ModuleList(
            [
                TransformerBlock(hidden_size, mlp_dim, num_heads, dropout_rate)
                for _ in range(num_layers)
            ]
        )
        self.norm = nn.LayerNorm(hidden_size)

    def forward(self, x):
        x = self.patch_embedding(x)
        hidden_states_out = []
        for blk in self.blocks:
            x = blk(x)
            hidden_states_out.append(x)
        return self.norm(x), hidden_states_out


def _rep(v, n):
    return tuple(v) if isinstance(v, (tuple, list)) else (v,) * n


# ----------------------------------------------------------------------------
# monai/networks/nets/unetr.py
# ----------------------------------------------------------------------------


class UNETR(nn.Module):
    def __init__(
        self,
        in_channels,
        out_channels,
        img_size,
        feature_size=16,
        hidden_size=768,
        mlp_dim=3072,
        num_heads=12,
        pos_embed="conv",
        norm_name="instance",
        conv_block=True,
        res_block=True,
        dropout_rate=0.0,
        spatial_dims=3,
    ):
        super().__init__()
        if not (0 <= dropout_rate <= 1):
            raise ValueError("dropout_rate should be between 0 and 1.")
        if hidden_size % num_heads != 0:
            raise ValueError("hidden_size should be divisible by num_heads.")
        self.num_layers = 12
        img_size = _rep(img_size, spatial_dims)
        self.patch_size = _rep(16, spatial_dims)
        self.feat_size = tuple(i // p for i, p in zip(img_size, self.patch_size))
        self.hidden_size = hidden_size
        self.classification = False
        self.vit = ViT(
            in_channels,
            img_size,
            self.patch_size,
            hidden_size,
            mlp_dim,
            self.num_layers,
            num_heads,
            pos_embed,
            dropout_rate,
            spatial_dims,
        )
        d = spatial_dims
        self.encoder1 = UnetrBasicBlock(
            d,
            in_channels,
            feature_size,
            kernel_size=3,
            stride=1,
            norm_name=norm_name,
            res_block=res_block,
        )
        pr = dict(
            kernel_size=3,
            stride=1,
            upsample_kernel_size=2,
            norm_name=norm_name,
            conv_block=conv_block,
            res_block=res_block,
        )
        self.encoder2 = UnetrPrUpBlock(
            d, hidden_size, feature_size * 2, num_layer=2, **pr
        )
        self.encoder3 = UnetrPrUpBlock(
            d, hidden_size, feature_size * 4, num_layer=1, **pr
        )
        self.encoder4 = UnetrPrUpBlock(
            d, hidden_size, feature_size * 8, num_layer=0, **pr
        )
        upk = dict(
            kernel_size=3,
            upsample_kernel_size=2,
            norm_name=norm_name,
            res_block=res_block,
        )
        self.decoder5 = UnetrUpBlock(d, hidden_size, feature_size * 8, **upk)
        self.decoder4 = UnetrUpBlock(d, feature_size * 8, feature_size * 4, **upk)
        self.decoder3 = UnetrUpBlock(d, feature_size * 4, feature_size * 2, **upk)
        self.decoder2 = UnetrUpBlock(d, feature_size * 2, feature_size, **upk)
        self.out = UnetOutBlock(d, feature_size, out_channels)

    def proj_feat(self, x, hidden_size, feat_size):
        x = x.view((x.size(0),) + tuple(feat_size) + (hidden_size,))
        axes = (0, len(x.shape) - 1) + tuple(d + 1 for d in range(len(feat_size)))
        return x.permute(axes).contiguous()

    def forward(self, x_in):
        x, hidden_states_out = self.vit(x_in)
        enc1 = self.encoder1(x_in)
        enc2 = self.encoder2(
            self.proj_feat(hidden_states_out[3], self.hidden_size, self.feat_size)
        )
        enc3 = self.encoder3(
            self.proj_feat(hidden_states_out[6], self.hidden_size, self.feat_size)
        )
        enc4 = self.encoder4(
            self.proj_feat(hidden_states_out[9], self.hidden_size, self.feat_size)
        )
        dec4 = self.proj_feat(x, self.hidden_size, self.feat_size)
        dec3 = self.decoder5(dec4, enc4)
        dec2 = self.decoder4(dec3, enc3)
        dec1 = self.decoder3(dec2, enc2)
        out = self.decoder2(dec1, enc1)
        return self.out(out)


# ----------------------------------------------------------------------------
# ACE builders
# ----------------------------------------------------------------------------


def build_ace(name):
    """ACE's 'unet' or 'unetr' with ACE's settings (untrained)."""
    if name == "unet":
        return UNet(**ACE_UNET)
    if name == "unetr":
        return UNETR(**ACE_UNETR)
    raise ValueError("name must be 'unet' or 'unetr', got %r" % (name,))


def load_ace_state(path, map_location="cpu"):
    """Read an ACE checkpoint (a plain state_dict, or {'state_dict': ...})."""
    try:
        sd = torch.load(str(path), map_location=map_location, weights_only=True)
    except TypeError:  # torch < 1.13 has no weights_only
        sd = torch.load(str(path), map_location=map_location)
    if (
        isinstance(sd, dict)
        and "state_dict" in sd
        and isinstance(sd["state_dict"], dict)
    ):
        sd = sd["state_dict"]
    return sd


def load_ace(name, path, device="cpu"):
    """ACE model with weights loaded strictly, in eval mode, parameters frozen."""
    m = build_ace(name)
    m.load_state_dict(load_ace_state(path), strict=True)
    m.eval()
    for p in m.parameters():
        p.requires_grad_(False)
    return m.to(device)
