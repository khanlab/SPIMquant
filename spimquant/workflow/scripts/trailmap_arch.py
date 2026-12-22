"""TRAILMAP's 3D U-Net in PyTorch, and the conversion of its Keras weights.

The architecture is that of ``models/model.py`` in github.com/albert597/TRAILMAP
(MIT), checked against the ``model_config`` stored in the published weights:

- 64^3 input, 36^3 output: the network's centre, 14 voxels in from each face;
- every 3x3x3 conv is Conv -> ReLU -> BatchNorm (in that order, eps 1e-3);
- encoder convs are zero-padded (``same``), decoder convs are not (``valid``),
  so the skips are cropped by 0, 4 and 12 voxels per side;
- each decoder level concatenates ``[upsampled, skip]``, in that order.

Neither TensorFlow nor Keras is needed: the weights file is read with h5py.
"""

import json

import torch
import torch.nn.functional as F
from torch import nn

#: (in, out) channels of the 3x3x3 convs, in the order Keras stores them:
#: 8 padded encoder convs, then 6 unpadded decoder convs
CONVS = [
    (1, 32),
    (32, 64),
    (64, 64),
    (64, 128),
    (128, 128),
    (128, 256),
    (256, 256),
    (256, 512),
    (512 + 256, 256),
    (256, 256),
    (256 + 128, 128),
    (128, 128),
    (128 + 64, 64),
    (64, 64),
]
N_ENCODER = 8
#: channels of the 2x2x2 transposed convs, and the crop of the skip each joins
UPS = [512, 256, 128]
SKIP_CROPS = [0, 4, 12]
#: voxels per side that the output is smaller than the input by
MARGIN = 14


class TrailmapUNet(nn.Module):
    """(B, 1, t, t, t) scaled intensities -> (B, 1, t-28, t-28, t-28) logits.

    `t` is 64 in TRAILMAP.  The Keras model ends in a sigmoid; it is left to
    the caller here.
    """

    def __init__(self):
        super().__init__()
        self.convs = nn.ModuleList(
            nn.Conv3d(i, o, 3, padding=1 if n < N_ENCODER else 0)
            for n, (i, o) in enumerate(CONVS)
        )
        self.norms = nn.ModuleList(nn.BatchNorm3d(o, eps=1e-3) for _, o in CONVS)
        self.ups = nn.ModuleList(nn.ConvTranspose3d(c, c, 2, stride=2) for c in UPS)
        self.head = nn.Conv3d(CONVS[-1][1], 1, 1)

    def _double_conv(self, x, first):
        for n in (first, first + 1):
            x = self.norms[n](F.relu(self.convs[n](x)))
        return x

    def forward(self, x):
        skips = []
        for level in range(3):
            x = self._double_conv(x, 2 * level)
            skips.append(x)
            x = F.max_pool3d(x, 2)
        x = self._double_conv(x, 6)
        for level, (up, crop) in enumerate(zip(self.ups, SKIP_CROPS)):
            x = F.relu(up(x))
            skip = skips.pop()
            if crop:
                skip = skip[(...,) + (slice(crop, -crop),) * 3]
            x = self._double_conv(torch.cat([x, skip], dim=1), N_ENCODER + 2 * level)
        return self.head(x)


# ----------------------------------------------------------------- conversion


def _check(ok, what):
    if not ok:
        raise ValueError(f"not TRAILMAP's published architecture: {what}")


def _inbound(layer):
    return [node[0] for node in layer["inbound_nodes"][0]]


def _check_config(layers):
    """Raise if a Keras model_config differs from TrailmapUNet in anything the
    weight shapes would not reveal (padding, activations, crops, BN eps, and
    the order of the concatenations)."""
    by_name = {layer["name"]: layer for layer in layers}

    def of(cls):
        return [la for la in layers if la["class_name"] == cls]

    convs, ups = of("Conv3D"), of("Conv3DTranspose")
    concats, norms = of("Concatenate"), of("BatchNormalization")
    n = (len(convs), len(ups), len(concats), len(norms))
    _check(n == (15, 3, 3, 14), f"{n} conv, transposed, concat and norm layers")
    for i, la in enumerate(convs):
        want = ("sigmoid" if i == 14 else "relu", "same" if i < N_ENCODER else "valid")
        got = (la["config"]["activation"], la["config"]["padding"])
        _check(got == want, f"{la['name']} is {got}, expected {want}")
        if i < 14:
            _check(_inbound(norms[i]) == [la["name"]], f"{norms[i]['name']} input")
    for la in ups:
        _check(la["config"]["activation"] == "relu", f"{la['name']} activation")
    for la in norms:
        _check(abs(la["config"]["epsilon"] - 1e-3) < 1e-9, f"{la['name']} epsilon")
    for i, la in enumerate(concats):
        up, skip = _inbound(la)
        _check(up == ups[i]["name"], f"{la['name']} does not start with the upsampled")
        crop = 0
        if by_name[skip]["class_name"] == "Cropping3D":
            crop = by_name[skip]["config"]["cropping"]
            _check(crop == [[crop[0][0]] * 2] * 3, f"{skip} is not symmetric")
            crop, skip = crop[0][0], _inbound(by_name[skip])[0]
        _check(crop == SKIP_CROPS[i], f"{la['name']} skip cropped by {crop}")
        # the skips are the last norm of encoder levels 3, 2, 1
        _check(skip == norms[5 - 2 * i]["name"], f"{la['name']} skip is {skip}")


def convert_keras(path):
    """TrailmapUNet's state dict from TRAILMAP's Keras .hdf5 (a full model:
    config and weights).  Layers are matched by type and order, so it does not
    matter how Keras numbered them."""
    import h5py
    import numpy as np

    state = {}
    with h5py.File(path, "r") as f:
        layers = json.loads(f.attrs["model_config"])["config"]["layers"]
        _check_config(layers)
        weights = f["model_weights"]

        def read(layer):
            group = weights[layer["name"]]
            names = [
                n.decode() if isinstance(n, bytes) else n
                for n in group.attrs["weight_names"]
            ]
            return {
                n.split("/")[-1].split(":")[0]: torch.from_numpy(
                    np.asarray(group[n], dtype=np.float32)
                )
                for n in names
            }

        counts = dict.fromkeys(("Conv3D", "Conv3DTranspose", "BatchNormalization"), 0)
        for layer in layers:
            cls = layer["class_name"]
            if cls not in counts:
                continue
            i = counts[cls]
            counts[cls] += 1
            w = read(layer)
            if cls == "BatchNormalization":
                state[f"norms.{i}.weight"] = w["gamma"]
                state[f"norms.{i}.bias"] = w["beta"]
                state[f"norms.{i}.running_mean"] = w["moving_mean"]
                state[f"norms.{i}.running_var"] = w["moving_variance"]
                state[f"norms.{i}.num_batches_tracked"] = torch.tensor(0)
                continue
            if cls == "Conv3DTranspose":
                name = f"ups.{i}"
            else:
                name = "head" if i == len(CONVS) else f"convs.{i}"
            # Conv3D (z, y, x, in, out) -> (out, in, z, y, x); Conv3DTranspose
            # (z, y, x, out, in) -> (in, out, z, y, x): the same permutation
            kernel = w["kernel"].permute(4, 3, 0, 1, 2).contiguous()
            state[f"{name}.weight"] = kernel
            state[f"{name}.bias"] = w["bias"]
    TrailmapUNet().load_state_dict(state, strict=True)  # all there, right shapes
    return state


def load_trailmap(path, device):
    """The network from a converted state dict, frozen, in eval mode."""
    net = TrailmapUNet()
    state = torch.load(str(path), map_location="cpu", weights_only=True)
    net.load_state_dict(state, strict=True)
    for p in net.parameters():
        p.requires_grad_(False)
    return net.to(device).eval()
