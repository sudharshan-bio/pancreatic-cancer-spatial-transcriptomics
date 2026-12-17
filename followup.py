"""Exploratory pathway enrichment and adjacent-spot expression checks."""

import pandas as pd
import numpy as np
from scipy.stats import hypergeom, false_discovery_control, spearmanr
from scipy.spatial import distance_matrix
from pathlib import Path

out = Path("results")
paths = {}
for line in Path("data/hall.gmt").read_text().splitlines():
    name, _, *genes = line.strip().split("\t")
    paths[name] = set(genes)
assert len(paths) == 50
for i, L in enumerate("AB"):
    gene = pd.read_csv(out / f"{L}_moran.csv", index_col=0)
    bg = set(gene.index)
    selected = set(gene.head(100).index)
    rows = []
    for name, group in paths.items():
        overlap = selected & group
        p = hypergeom.sf(len(overlap) - 1, len(bg), len(bg & group), len(selected))
        rows.append([name, len(bg & group), len(overlap), p, " ".join(sorted(overlap))])
    tab = pd.DataFrame(rows, columns=["pathway", "eligible", "hits", "p", "genes"])
    tab["q"] = false_discovery_control(tab.p)
    print(
        L,
        len(bg),
        (gene.q < 0.05).sum(),
        tab.nsmallest(2, "q")[["pathway", "hits", "q"]],
    )
    tab.sort_values("p").to_csv(out / f"{L}_hallmark.csv", index=False)
    m = pd.read_csv(out / f"{L}_spots.csv", index_col=0)
    w = pd.read_csv(out / f"{L}_weights.csv", index_col=0).loc[m.index]
    print({k: round(spearmanr(w[k], m[k[7:]]).statistic, 2) for k in w})
    x = pd.read_table(
        Path("data") / Path("inputs.txt").read_text().splitlines()[i], index_col=0
    ).T.loc[m.index]
    x = x.loc[
        :,
        ~x.columns.duplicated(keep=False) & ~x.columns.str.match(r"^\d+-[A-Za-z]{3}$"),
    ]
    log = np.log1p(x.div(x.sum(axis=1), axis=0) * 10000)
    xy = m[["x", "y"]]
    d = distance_matrix(xy, xy)
    W = ((d > 0) & (d < 1.01)).astype(float)
    W = W[W.sum(1) > 0]
    W = W / W.sum(1)[:, None]
    rows = []
    for a, b in [("CXCL12", "CXCR4"), ("TGFB1", "TGFBR2"), ("MIF", "CD74")]:
        va, vb = log[a].values, log[b].values
        count = [(v > 0).sum() for v in (va, vb)]
        rho = (
            spearmanr(va[(d == 1).any(1)], W @ vb).statistic
            if min(count) >= 10
            else np.nan
        )
        rows.append([a, b, *count, rho])
    pd.DataFrame(
        rows, columns=["ligand", "receptor", "n_ligand", "n_receptor", "rho"]
    ).to_csv(out / f"{L}_pairs.csv", index=False)
    print(rows)
    # Partial rank correlation controlling for focal and mean neighbor library size.
    from scipy.stats import rankdata

    depth = x.sum(axis=1).values
    checks = []
    for radius in [1.01, 1.42]:
        G = ((d > 0) & (d < radius)).astype(float)
        ok = G.sum(1) > 0
        G = G[ok] / G[ok].sum(1)[:, None]
        design = np.column_stack(
            [np.ones(ok.sum()), rankdata(depth[ok]), rankdata(G @ depth)]
        )

        def residual(v):
            r = rankdata(v)
            return r - design @ np.linalg.lstsq(design, r, rcond=None)[0]

        for k in ["Myeloid", "Lymphoid", "Epithelial"]:
            a, b = m.Matrix.values[ok], G @ m[k].values
            checks.append(
                [
                    radius,
                    k,
                    spearmanr(a, b).statistic,
                    np.corrcoef(residual(a), residual(b))[0, 1],
                ]
            )
    print(checks)
    pd.DataFrame(checks, columns=["radius", "neighbor", "rho", "partial_rho"]).to_csv(
        out / f"{L}_depth.csv", index=False
    )
