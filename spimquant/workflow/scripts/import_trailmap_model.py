"""Convert TRAILMAP's Keras weights (.hdf5) to a torch state dict.

Checks the file's sha256 (``models.trailmap.sha256``, if set) and that its
stored architecture is the one in ``trailmap_arch.py``.  Needs h5py only, not
TensorFlow.
"""

import hashlib

import torch

from trailmap_arch import convert_keras


def check_sha256(path, expected):
    if not expected:
        return
    digest = hashlib.sha256()
    with open(path, "rb") as f:
        for part in iter(lambda: f.read(1 << 20), b""):
            digest.update(part)
    if digest.hexdigest() != str(expected).lower():
        raise ValueError(
            f"{path}: sha256 {digest.hexdigest()}, expected {expected} "
            "(models.trailmap.sha256)"
        )


def main():
    check_sha256(snakemake.input.model, snakemake.params.sha256)
    torch.save(convert_keras(snakemake.input.model), snakemake.output.model)


if __name__ == "__main__":
    main()
