"""The group-stats heatmap shows at most MAX_REGIONS regions."""

import importlib.util
import sys
from pathlib import Path

import numpy as np
import pandas as pd

SCRIPT = (
    Path(__file__).resolve().parents[1]
    / "spimquant"
    / "workflow"
    / "scripts"
    / "create_stats_heatmap.py"
)


def _load():
    spec = importlib.util.spec_from_file_location("create_stats_heatmap", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    sys.modules["create_stats_heatmap"] = module
    spec.loader.exec_module(module)
    return module


def test_many_regions_are_capped(tmp_path, monkeypatch):
    heatmap = _load()
    n = 300
    t = np.linspace(-1, 1, n)
    t[[10, 150, 290]] = [50, -60, 40]  # the strongest effects
    stats = pd.DataFrame(
        {
            "index": np.arange(1, n + 1),
            "name": [f"r{i}" for i in range(n)],
            "Abeta+fieldfrac_tstat": t,
            "Abeta+fieldfrac_pval": np.full(n, 0.5),
        }
    )
    labels = stats[["index"]].assign(abbreviation=stats["name"])
    seen = {}

    def capture(data, metric_columns, output_path, note=None):
        seen["data"], seen["note"] = data, note

    monkeypatch.setattr(heatmap, "create_test_results_heatmap", capture)
    heatmap.create_stats_heatmap(stats, labels, ["fieldfrac"], tmp_path / "h.png")

    assert len(seen["data"]) == heatmap.MAX_REGIONS
    assert {"r10", "r150", "r290"} <= set(seen["data"]["name"])
    assert list(seen["data"]["index"]) == sorted(seen["data"]["index"])  # atlas order
    assert f"of {n} regions" in seen["note"]


def test_few_regions_are_all_shown(tmp_path, monkeypatch):
    heatmap = _load()
    stats = pd.DataFrame(
        {
            "index": [1, 2, 3],
            "name": ["a", "b", "c"],
            "Abeta+fieldfrac_tstat": [1.0, -2.0, 0.5],
            "Abeta+fieldfrac_pval": [0.3, 0.1, 0.6],
        }
    )
    seen = {}
    monkeypatch.setattr(
        heatmap,
        "create_test_results_heatmap",
        lambda data, m, o, note=None: seen.update(data=data, note=note),
    )
    heatmap.create_stats_heatmap(
        stats, stats[["index"]], ["fieldfrac"], tmp_path / "h.png"
    )
    assert len(seen["data"]) == 3 and seen["note"] is None
