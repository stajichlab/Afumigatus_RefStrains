#!/usr/bin/env python3
"""Figures from Analysis/matrices: how strains differ in KO / Pfam / GO profiles.

fig_ko_overview.png : (a) genes and genes-with-KO per strain, (b) strain tree from KO copy number,
                      (c) PCA of strains, (d) heatmap of KOs that differ (presence/absence + copy-number range >= 2),
                      colored by copy number minus the strain median for that KO.
The same panels are written for Pfam (fig_pfam_overview.png).
Edited 2026-12-21: each figure is made twice, with all 16 strains (fig_<name>_overview.png) and without A1163 (fig_<name>_overview_noA1163.png;
A1163 has outlier JCVI gene models). All four figures are also written as pages of Analysis/figures/fig_overview_all.pdf. Strain labels and tree labels are coloured by lineage
(Analysis/strain_lineages.tsv: 1 blue, 2 magenta, 3 gold). Varying features are recomputed on the 15 strains: presence/absence or copy-number range >= 2.
Varying features are recomputed per version. The tables go to Analysis/figures/<name>_varying_features_vs_median[_noA1163].tsv (the matrices/ files are not changed).
Descriptive only. No per-feature test here (see Analysis/lineage3 for lineage tests).
Run: /usr/bin/python3.12 02_plot_feature_variation.py   (do not use -I)
"""
import os
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.cluster import hierarchy as H
from sklearn.decomposition import PCA

M = "/bigdata/stajichlab/shared/projects/Afumigatus_RefStrains/Metabolism_explore"
MAT, FIG = M + "/Analysis/matrices/", M + "/Analysis/figures/"
os.makedirs(FIG, exist_ok=True)
lin = pd.read_csv(M + "/Analysis/strain_lineages.tsv", sep="\t", index_col=0)["lineage"]
LC = {1: "#3b6fb6", 2: "#c2185b", 3: "#e6a100"}; colr = lambda s: LC[int(lin[s])]
genes_all = pd.read_csv(MAT + "genes_per_strain.tsv", sep="\t", index_col=0).iloc[:, 0]
cov_all = pd.read_csv(MAT + "eggnog_coverage_per_strain.tsv", sep="\t", index_col=0)
from matplotlib.backends.backend_pdf import PdfPages
PDF = PdfPages(FIG + "fig_overview_all.pdf")

def overview(name, label, drop=(), min_range=2):
    suf = "_noA1163" if drop else ""; genes = genes_all.drop(list(drop)); cov = cov_all.drop(list(drop)); nS = len(genes)
    df = pd.read_csv(MAT + f"{name}_genes.tsv", sep="\t", index_col=0).drop(columns=list(drop))
    pa = (df > 0).any(axis=1) & (df == 0).any(axis=1); rng = df.max(axis=1) - df.min(axis=1)
    var = df[pa | (rng >= min_range)]
    var = var.loc[var.index[var.std(axis=1) > 0]]
    X = (var.sub(var.median(axis=1), axis=0))
    fig = plt.figure(figsize=(15, 9)); gs = fig.add_gridspec(2, 3, width_ratios=[1.1, 1.1, 2.2])
    # (a) genes and genes with feature
    ax = fig.add_subplot(gs[0, 0]); order = genes.sort_values().index
    ax.barh(order, genes[order], color="#c9d6e8", label="genes (1 transcript each)")
    ax.barh(order, cov["with_ko"][order], color=[colr(s) for s in order], label="genes with a KO (eggNOG; bar colour = lineage)")
    for tl in ax.get_yticklabels(): tl.set_color(colr(tl.get_text())); tl.set_fontweight("bold")
    ax.set_title("genes per strain"); ax.legend(fontsize=6, loc="upper center", bbox_to_anchor=(0.5, -0.07)); ax.set_xlim(0, genes.max() * 1.05)
    # (b) tree
    ax = fig.add_subplot(gs[1, 0]); Z = H.linkage(df.T.values.astype(float), "average", metric="braycurtis")
    H.dendrogram(Z, labels=list(df.columns), orientation="left", ax=ax, leaf_font_size=8, color_threshold=0, above_threshold_color="#555"); ax.set_title(f"strain tree: {label} counts (Bray-Curtis)")
    for tl in ax.get_ymajorticklabels(): tl.set_color(colr(tl.get_text())); tl.set_fontweight("bold")
    # (c) PCA
    ax = fig.add_subplot(gs[0, 1]); P = PCA(n_components=2).fit(np.log1p(df.T.values)); C = P.transform(np.log1p(df.T.values))
    ax.scatter(C[:, 0], C[:, 1], c=[colr(s) for s in df.columns], edgecolor="k", s=60)
    for s, (x, y) in zip(df.columns, C): ax.annotate(s, (x, y), fontsize=7, color=colr(s), fontweight="bold")
    for l, c in LC.items(): ax.scatter([], [], c=c, edgecolor="k", label=f"lineage {l}")
    ax.legend(fontsize=7)
    ax.set_xlabel(f"PC1 {P.explained_variance_ratio_[0]*100:.1f}%"); ax.set_ylabel(f"PC2 {P.explained_variance_ratio_[1]*100:.1f}%"); ax.set_title("PCA of strains")
    # (d) heatmap of variable features
    ax = fig.add_subplot(gs[:, 2]); n = len(X)
    if n:
        Zr = H.linkage(X.values, "average"); Zc = H.linkage(X.values.T, "average")
        ro = H.leaves_list(Zr); co = H.leaves_list(Zc); Y = X.values[ro][:, co]
        lim = max(1, np.percentile(np.abs(Y), 99))
        im = ax.imshow(Y.T, aspect="auto", cmap="RdBu_r", vmin=-lim, vmax=lim, interpolation="nearest")
        ax.set_yticks(range(len(co))); ax.set_yticklabels(np.array(X.columns)[co], fontsize=8)
        for tl in ax.get_yticklabels(): tl.set_color(colr(tl.get_text())); tl.set_fontweight("bold")
        ax.set_xlabel(f"{n} varying {label} features (clustered)"); plt.colorbar(im, ax=ax, label="copy number - median", fraction=0.025)
    ax.set_title(f"{label}: presence/absence or copy-number range >= {min_range}")
    fig.suptitle(f"{label}: {nS} strains{' (A1163 removed)' if drop else ''}; strain names coloured by lineage (1 blue, 2 magenta, 3 gold)", fontsize=10); fig.tight_layout(rect=(0, 0, 1, 0.97))
    fig.savefig(FIG + f"fig_{name}_overview{suf}.png", dpi=170); PDF.savefig(fig); plt.close(fig)
    X.to_csv(FIG + f"{name}_varying_features_vs_median{suf}.tsv", sep="\t")
    print(name, suf, "strains:", nS, "varying features plotted:", n)

for nm, lb in (("ko", "KO"), ("pfam", "Pfam")):
    overview(nm, lb); overview(nm, lb, drop=("A1163",))
PDF.close()
