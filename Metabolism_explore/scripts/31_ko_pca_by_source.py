#!/usr/bin/python3.12
"""KO copy-number PCA of 15 strains (A1163 removed) for three KO sources side by side:
eggNOG+KofamScan union, KofamScan only, DeepKOALA 202612 (above-threshold calls, genes per KO).
Same method as 28_overview_figs_noA1163.py: invariant KOs removed, no scaling, PCA by SVD,
PERMANOVA (Euclidean, 9,999 permutations, seed 1) for 3 lineages and lineage 3 vs rest.
Outputs: Analysis/figures/fig_ko_pca_by_source_noA1163.{png,pdf}, Analysis/figures/ko_pca_by_source_permanova.tsv
Run: /usr/bin/python3.12 31_ko_pca_by_source.py (no -I)."""
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

M = "/bigdata/stajichlab/shared/projects/Afumigatus_RefStrains/Metabolism_explore/"
A = M + "Analysis/"
lin = pd.read_csv(A + "strain_lineages.tsv", sep="\t", index_col=0)
lin = lin[lin["in_16_strain_set"].astype(str) == "yes"]
S = [s for s in sorted(lin.index) if s != "A1163"]
L = lin.loc[S, "lineage"].astype(int).values
COL = {1: "#0072B2", 2: "#E69F00", 3: "#CC3311"}
SRC = [("eggNOG + KofamScan union", A + "matrices/ko_genes_union.tsv", 0),
       ("KofamScan only", A + "matrices/ko_genes_kofam.tsv", 0),
       ("DeepKOALA 202612", A + "deepkoala/ko_genes_deepkoala.tsv", 0)]


def pseudoF(D2, lab):
    u = np.unique(lab)
    n = len(lab)
    sst = D2.sum() / (2 * n)
    ssw = sum(D2[np.ix_(lab == g, lab == g)].sum() / (2 * (lab == g).sum()) for g in u)
    return ((sst - ssw) / (len(u) - 1)) / (ssw / (n - len(u)))


def perm_p(Z, lab, rng, n=9999):
    D2 = ((Z[:, None, :] - Z[None, :, :]) ** 2).sum(-1)
    f0 = pseudoF(D2, lab)
    ge = sum(pseudoF(D2, rng.permutation(lab)) >= f0 for _ in range(n))
    return (ge + 1) / (n + 1)


rng = np.random.default_rng(1)
fig, axes = plt.subplots(1, 3, figsize=(16, 5.2))
res = []
for ax, (name, f, _) in zip(axes, SRC):
    F = pd.read_csv(f, sep="\t", index_col=0).reindex(columns=S).fillna(0)
    F = F[F.max(axis=1) != F.min(axis=1)]
    Z = F.values.T.astype(float)
    Zc = Z - Z.mean(axis=0)
    U, s, Vt = np.linalg.svd(Zc, full_matrices=False)
    P = U * s
    ve = s ** 2 / (s ** 2).sum()
    p3 = perm_p(Z, L, rng)
    pl = perm_p(Z, (L == 3).astype(int), rng)
    for g in (1, 2, 3):
        ax.scatter(P[L == g, 0], P[L == g, 1], c=COL[g], s=55, label=f"lineage {g}", edgecolor="k", linewidth=0.5)
    for i, st in enumerate(S):
        ax.annotate(st, (P[i, 0], P[i, 1]), fontsize=6.5, xytext=(3, 3), textcoords="offset points")
    ax.set_xlabel(f"PC1 ({ve[0]*100:.1f}%)")
    ax.set_ylabel(f"PC2 ({ve[1]*100:.1f}%)")
    ax.set_title(f"{name}: {F.shape[0]} varying KOs\nPERMANOVA 3 lineages p={p3:.4f}; lineage 3 vs rest p={pl:.4f}", fontsize=9)
    res.append(dict(source=name, varying_KOs=F.shape[0], pc1_var=ve[0], pc2_var=ve[1], p_3_lineages=p3, p_L3_vs_rest=pl))
axes[0].legend(fontsize=8, loc="best")
fig.suptitle("KO copy number PCA, 15 strains (A1163 removed), by KO assignment source", fontsize=11)
fig.tight_layout()
for ext in ("png", "pdf"):
    fig.savefig(A + f"figures/fig_ko_pca_by_source_noA1163.{ext}", dpi=200)
r = pd.DataFrame(res)
r.to_csv(A + "figures/ko_pca_by_source_permanova.tsv", sep="\t", index=False)
print(r.to_string(index=False))
