"""The greedy affine must converge, or registrations don't repeat (#297)."""

from pathlib import Path

import pytest
import yaml

CONFIG = Path(__file__).parent.parent / "spimquant" / "config" / "snakebids.yml"
config = yaml.safe_load(CONFIG.read_text())
greedy = config["registration"]["presets"]["greedy"]
masking = config["masking"]


@pytest.mark.parametrize(
    "iters, jitter",
    [
        (greedy["affine_iters"], greedy["affine_jitter"]),
        (masking["init_affine_iters"], masking["init_affine_jitter"]),
    ],
)
def test_affine_converges(iters, jitter):
    levels = [int(n) for n in iters.split("x")]
    # the coarse levels bring it close; 100 iterations were not enough
    assert len(levels) >= 3
    assert max(levels) >= 1000
    assert [n for n in levels if n][-1] >= 1000
    assert jitter == 0


def test_no_preset_brings_back_the_short_affine():
    for name, preset in config["registration"]["presets"].items():
        if preset.get("base") == "greedy":
            assert "affine_iters" not in preset, name
            assert "affine_jitter" not in preset, name
