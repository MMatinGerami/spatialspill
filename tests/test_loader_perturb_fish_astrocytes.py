"""The astrocyte loader: design decoding on a synthetic deposit."""

from __future__ import annotations

import numpy as np
import pandas as pd

from spatialspill.loaders.perturb_fish_astrocytes import load_perturb_fish_astrocytes


def test_decodes_single_double_and_control_classes(tmp_path):
    ft = tmp_path / "processed" / "finaltables"
    ft.mkdir(parents=True)
    genes = ["G1", "G2", "G3"]
    pd.DataFrame(np.arange(15).reshape(5, 3), columns=genes).to_csv(
        ft / "merfish_perturbed_cells_astrocytes.csv", index=False
    )
    design = pd.DataFrame(
        [[1, 0, 0, 1, 0], [0, 1, 0, 1, 0], [0, 0, 1, 0, 0], [0, 0, 0, 0, 1]],
        index=["ADNP", "CHD8", "Control_NT", "Control_ST"],
        columns=[f"Cell_{i}" for i in range(1, 6)],
    )
    design.to_csv(ft / "perturbation_design_astrocytes.csv")
    a = load_perturb_fish_astrocytes(tmp_path)
    assert a.obs["guide"].tolist() == ["ADNP", "CHD8", "Control_NT", "multi", "Control_ST"]
    assert a.obs["target"].tolist() == ["ADNP", "CHD8", "NTC", "multi", "NTC"]
    assert a.obs["is_ntc"].tolist() == [False, False, True, False, True]
    assert a.obs["is_perturbed"].tolist() == [True, True, False, False, False]
    assert "spatial" not in a.obsm and a.uns["spatialspill"]["spatial"] is False
    assert list(a.var_names) == genes
