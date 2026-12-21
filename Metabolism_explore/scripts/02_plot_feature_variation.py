#!/usr/bin/env python3
"""Figures from Analysis/matrices: how strains differ in KO / Pfam / GO profiles.

fig_ko_overview.png : (a) genes and genes-with-KO per strain, (b) strain tree from KO copy number,
                      (c) PCA of strains, (d) heatmap of KOs that differ (presence/absence + copy-number range >= 2),
                      colored by copy number minus the strain median for that KO.
The same panels are written for Pfam (fig_pfam_overview.png).
Descriptive only. With 16 strains and no groups there is no valid per-feature test.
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
genes = pd.read_csv(MAT + "genes_per_strain.tsv", sep="\t", index_col=0).iloc[:, 0]
cov = pd.read_csv(MAT + "eggnog_coverage_per_strain.tsv", sep="\t", index_col=0)

def overview(name, label, min_range=2):
    df = pd.read_csv(MAT + f"{name}_genes.tsv", sep="\t", index_col=0)
    v = pd.read_csv(MAT + f"{name}_variation.tsv", sep="\t", index_col=0)
    var = df[(v["class"].isin(["presence_absence", "singleton_strain"])) | (v["range"] >= min_range)]
    var = var.loc[var.index[var.std(axis=1) > 0]]
    X = (var.sub(var.median(axis=1), axis=0))
    fig = plt.figure(figsize=(15, 9)); gs = fig.add_gridspec(2, 3, width_ratios=[1.1, 1.1, 2.2])
    # (a) genes and genes with feature
    ax = fig.add_subplot(gs[0, 0]); order = genes.sort_values().index
    ax.barh(order, genes[order], color="#c9d6e8", label="genes (1 transcript each)")
    ax.barh(order, cov["with_ko"][order], color="#4a6fa5", label="genes with a KO (eggNOG)")
    ax.set_title("genes per strain"); ax.legend(fontsize=7, loc="lower right"); ax.set_xlim(0, genes.max() * 1.05)
    # (b) tree
    ax = fig.add_subplot(gs[1, 0]); Z = H.linkage(df.T.values.astype(float), "average", metric="braycurtis")
    H.dendrogram(Z, labels=list(df.columns), orientation="left", ax=ax, leaf_font_size=8); ax.set_title(f"strain tree: {label} counts (Bray-Curtis)")
    # (c) PCA
    ax = fig.add_subplot(gs[0, 1]); P = PCA(n_components=2).fit(np.log1p(df.T.values)); C = P.transform(np.log1p(df.T.values))
    ax.scatter(C[:, 0], C[:, 1], c="#4a6fa5")
    for s, (x, y) in zip(df.columns, C): ax.annotate(s, (x, y), fontsize=7)
    ax.set_xlabel(f"PC1 {P.explained_variance_ratio_[0]*100:.1f}%"); ax.set_ylabel(f"PC2 {P.explained_variance_ratio_[1]*100:.1f}%"); ax.set_title("PCA of strains")
    # (d) heatmap of variable features
    ax = fig.add_subplot(gs[:, 2]); n = len(X)
    if n:
        Zr = H.linkage(X.values, "average"); Zc = H.linkage(X.values.T, "average")
        ro = H.leaves_list(Zr); co = H.leaves_list(Zc); Y = X.values[ro][:, co]
        lim = max(1, np.percentile(np.abs(Y), 99))
        im = ax.imshow(Y.T, aspect="auto", cmap="RdBu_r", vmin=-lim, vmax=lim, interpolation="nearest")
        ax.set_yticks(range(len(co))); ax.set_yticklabels(np.array(X.columns)[co], fontsize=8)
        ax.set_xlabel(f"{n} varying {label} features (clustered)"); plt.colorbar(im, ax=ax, label="copy number - median", fraction=0.025)
    ax.set_title(f"{label}: presence/absence or copy-number range >= {min_range}")
    fig.tight_layout(); fig.savefig(FIG + f"fig_{name}_overview.png", dpi=170); plt.close(fig)
    X.to_csv(MAT + f"{name}_varying_features_vs_median.tsv", sep="\t")
    print(name, "varying features plotted:", n)

overview("ko", "KO"); overview("pfam", "Pfam")
