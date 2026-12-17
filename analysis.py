"""Matched inDrop and spatial RNA, GSE111672. Run from repository root."""

from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.optimize import nnls
from scipy.spatial import distance_matrix
from scipy.stats import spearmanr, false_discovery_control
from sklearn.decomposition import PCA
from sklearn.cluster import KMeans
from umap import UMAP

out = Path("results")
out.mkdir(exist_ok=True)
files = Path("inputs.txt").read_text().splitlines()
panels = dict(
    Epithelial="KRT8 KRT18 KRT19 EPCAM KRT7 MUC1",
    Matrix="COL1A1 COL1A2 COL3A1 DCN LUM COL6A1",
    Myeloid="LST1 TYROBP C1QA C1QB AIF1 CD68",
    Lymphoid="CD3D CD3E TRAC CD79A MS4A1 NKG7",
    Acinar="PRSS1 PRSS2 CPA1 CTRB1 REG1A CELA3A",
    Endothelial="PECAM1 VWF KDR EMCN CDH5 ESAM",
)


def load(i):
    x = pd.read_table(Path("data") / files[i], index_col=0).T
    x = x.loc[
        :,
        ~x.columns.duplicated(keep=False) & ~x.columns.str.match(r"^\d+-[A-Za-z]{3}$"),
    ]
    assert x.index.is_unique and x.columns.is_unique and x.min().min() >= 0
    qc = pd.DataFrame(dict(total=x.sum(axis=1), genes=(x > 0).sum(axis=1)))
    qc["keep"] = qc.genes.ge(150 if i < 2 else 200)
    qc.to_csv(out / (files[i][:10] + "_qc.csv"))
    print(files[i], len(x), qc.keep.sum())
    return x.loc[qc.keep]


def scores(x):
    log = np.log1p(x.div(x.sum(axis=1), axis=0) * 10000)
    return pd.DataFrame(
        {
            k: log.reindex(columns=v.split(), fill_value=0).mean(axis=1)
            for k, v in panels.items()
        }
    )


def corr(a, b):
    return spearmanr(a, b).statistic if np.ptp(a) * np.ptp(b) > 0 else np.nan


fig, axes = plt.subplots(2, 4, figsize=(13, 6.6), layout="constrained")
emb, ea = plt.subplots(1, 2, figsize=(8, 3.8), layout="constrained")
checks = []
for i, label in enumerate("AB"):
    st, sc = load(i), load(i + 2)
    # Select cells with support from at least two genes in the winning panel.
    s = scores(sc)
    hit = pd.DataFrame(
        {
            k: (sc.reindex(columns=v.split(), fill_value=0) > 0).sum(axis=1)
            for k, v in panels.items()
        }
    )
    group = s.idxmax(axis=1)
    good = hit.to_numpy()[np.arange(len(s)), s.values.argmax(1)] >= 2
    refs = sc.loc[good].groupby(group[good]).sum()
    n = group[good].value_counts()
    print(label, n)
    n.to_csv(out / f"{label}_reference_counts.csv")
    refs = refs.loc[n[n >= 5].index]
    # Fit normalized pseudobulk signatures on shared panel genes.
    genes = st.columns.intersection(sc.columns).intersection(
        " ".join(panels.values()).split()
    )
    R = refs.div(refs.sum(axis=1), axis=0)[genes] * 10000
    R.to_csv(out / f"{label}_reference.csv")
    Y = st.div(st.sum(axis=1), axis=0) * 10000
    fit = pd.DataFrame(
        [nnls(R.values.T, y)[0] for y in Y[genes].values],
        index=st.index,
        columns=R.index,
    )
    fit.add_prefix("weight_").to_csv(out / f"{label}_weights.csv")
    xy = np.array([list(map(int, t.split("x"))) for t in st.index])
    d = distance_matrix(xy, xy)
    m = scores(st)
    log = np.log1p(Y)
    X = log[log.var().nlargest(1000).index]
    pc = PCA(20, random_state=42).fit_transform(X)
    cluster = KMeans(4, n_init=20, random_state=42).fit_predict(pc)
    uv = UMAP(random_state=42, n_jobs=1).fit_transform(pc)
    ea[i].scatter(*uv.T, c=cluster, cmap="Set2", s=13)
    ea[i].set(title="Tumor " + label, xticks=[], yticks=[])
    m.assign(x=xy[:, 0], y=xy[:, 1], cluster=cluster, u=uv[:, 0], v=uv[:, 1]).to_csv(
        out / f"{label}_spots.csv"
    )
    for ax, key in zip(axes[i], ["Epithelial", "Matrix", "Myeloid", "Lymphoid"]):
        f = ax.scatter(*xy.T, c=m[key], cmap="viridis", marker="s", s=25, vmin=0)
        ax.set(aspect="equal", title=f"{label}   /   {key}", xticks=[], yticks=[])
        ax.invert_yaxis()
        ax.set_frame_on(False)
        fig.colorbar(f, ax=ax, shrink=0.64)
    for radius in (1.01, 1.42):
        W = ((d > 0) & (d < radius)).astype(float)
        valid = W.sum(1) > 0
        W = W[valid] / W[valid].sum(1)[:, None]
        for key in ["Myeloid", "Lymphoid", "Epithelial"]:
            for source in ["score", "weight"]:
                val = m if source == "score" else fit
                if key not in val or "Matrix" not in val:
                    continue
                a = val.Matrix.values[valid]
                b = W @ val[key].values
                checks.append([label, radius, source, key, len(a), corr(a, b)])
        # Screen expressed genes for spatial autocorrelation on the primary graph.
        if radius > 1.1:
            continue
        from scipy.sparse import csr_matrix

        graph = csr_matrix(W[:, valid])
        z = log.loc[valid]
        z = z.loc[:, (z > 0).mean() >= 0.10]
        Z = (z - z.mean()).values
        Z /= np.linalg.norm(Z, axis=0)

        def moran(t):
            return (t * (graph @ t)).sum(0)

        obs = moran(Z)
        rng = np.random.default_rng(42)
        exceeds = sum(moran(rng.permutation(Z)) >= obs for _ in range(999))
        p = (1 + exceeds) / 1000
        pd.DataFrame(
            dict(I=obs, p=p, q=false_discovery_control(p)), index=z.columns
        ).sort_values("I", ascending=False).to_csv(out / f"{label}_moran.csv")
fig.savefig(out / "maps.png", dpi=160)
emb.savefig(out / "umap.png", dpi=150)
table = pd.DataFrame(
    checks, columns=["tumor", "radius", "signal", "neighbor", "spots", "rho"]
)
print(table)
table.to_csv(out / "neighbors.csv", index=False)
