"""Can the astrocyte expression rows be linked to the Vizgen cell metadata by order?

Greedy monotone matching of expression-row totals to ``transcript_count`` in metadata order,
for four orderings. Written to reports/audit/perturb_fish_astrocytes_inspection.md.

Usage: uv run python scripts/astrocyte_forensics.py
"""

from __future__ import annotations

import bisect
from collections import defaultdict
from pathlib import Path

import pandas as pd

BASE = Path("data/raw/perturb_fish/astrocytes")


def main() -> None:
    X = pd.read_csv(BASE / "processed/finaltables/merfish_perturbed_cells_astrocytes.csv")
    tot = X.sum(axis=1).astype(int).to_numpy()
    m0 = pd.read_csv(BASE / "cell_metadata/cell_metadata_region0.csv")
    m1 = pd.read_csv(BASE / "cell_metadata/cell_metadata_region1.csv")
    orders = {
        "region0 then region1": pd.concat([m0, m1], ignore_index=True),
        "region1 then region0": pd.concat([m1, m0], ignore_index=True),
        "region0 only": m0,
        "region1 only": m1,
    }
    for name, m in orders.items():
        where: dict[int, list[int]] = defaultdict(list)
        for i, v in enumerate(m["transcript_count"].astype(int)):
            where[v].append(i)
        pos, matched = 0, 0
        for t in tot:
            lst = where.get(int(t), [])
            k = bisect.bisect_left(lst, pos)
            if k < len(lst):
                pos = lst[k] + 1
                matched += 1
        print(f"{name}: {matched} of {len(tot)} rows match monotonically")


if __name__ == "__main__":
    main()
