"""Regression checks for the four inputs in this repository."""
from pathlib import Path
import pandas as pd
import numpy as np
r = Path("results")
for tumor, size, expected in [("A",423,0.030825),("B",224,-0.495635)]:
    spots = pd.read_csv(r/f"{tumor}_spots.csv", index_col=0)
    assert len(spots) == size and spots.index.is_unique and not spots.isna().any().any()
    assert not spots.duplicated(["x","y"]).any()
    depth = pd.read_csv(r/f"{tumor}_depth.csv")
    assert np.isclose(depth.query("radius == 1.01 and neighbor == 'Epithelial'").partial_rho.item(), expected, atol=1e-5)
    for suffix in ("hallmark","moran"):
        assert pd.read_csv(r/f"{tumor}_{suffix}.csv").q.between(0,1).all()
    assert len(pd.read_csv(r/f"{tumor}_hallmark.csv")) == 50
print("Both sections passed all regression checks.")
