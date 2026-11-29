"""Group statistics leave out label 0 (outside the atlas)."""

import importlib.util
import logging
import sys
from pathlib import Path

import numpy as np
import pandas as pd

SCRIPT = (
    Path(__file__).resolve().parents[1]
    / "spimquant"
    / "workflow"
    / "scripts"
    / "perform_group_stats.py"
)


def _load():
    spec = importlib.util.spec_from_file_location("perform_group_stats", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    sys.modules["perform_group_stats"] = module
    spec.loader.exec_module(module)
    return module


def test_label_zero_is_left_out():
    stats = _load()
    rng = np.random.default_rng(0)
    rows = []
    for i, sex in enumerate(["F"] * 4 + ["M"] * 4):
        for index, name in [(0, "Unknown_Label_0"), (1, "Isocortex"), (2, "Striatum")]:
            rows.append(
                {
                    "participant_id": f"sub-{i}",
                    "sex": sex,
                    "index": index,
                    "name": name,
                    "Abeta+fieldfrac": rng.normal(1.0 if sex == "F" else 0.5, 0.1),
                }
            )
    data = pd.DataFrame(rows)

    result = stats.perform_model_based_contrast(
        data,
        "metric ~ C(sex)",
        "sex",
        "F",
        "M",
        {},
        ["Abeta+fieldfrac"],
        logging.getLogger("test"),
    )

    assert sorted(result["index"]) == [1, 2]
    assert "Unknown_Label_0" not in set(result["name"])
