#!/usr/bin/env python3
"""PCA overview of Pfam domain copies and KO copy number (eggNOG+KofamScan union) without A1163 (outlier JCVI gene models; 15 strains).
Left panel: PC1 vs PC2, strains coloured by lineage (Analysis/strain_lineages.tsv). Right panel: the 15 features with the largest absolute PC1 loading, coloured by sign.
PERMANOVA (Euclidean, 9,999 permutations, seed 1) on the 15 strains: 3 lineages, and lineage 3 vs the rest. Invariant features are removed before PCA; no scaling.
Outputs: Analysis/figures/fig_pfam_pca_noA1163.{png,pdf}, fig_ko_pca_noA1163.{png,pdf}, overview_permanova_noA1163.tsv, overview_pc_loadings_noA1163_*.tsv. Run: /usr/bin/python3.12 28_overview_figs_noA1163.py (no -I)."""
import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
M = "/bigdata/stajichlab/shared/projects/Afumigatus_RefStrains/Metabolism_explore/"; X = M + "Analysis/matrices/"; O = M + "Analysis/figures/"
lin = pd.read_csv(M + "Analysis/strain_lineages.tsv", sep="\t", index_col=0)
S = sorted((s for s in lin.index if lin.loc[s, "in_16_strain_set"] == "yes" and s != "A1163"), key=lambda s: (lin.loc[s, "lineage"], s)); L = lin.loc[S, "lineage"].astype(int).values
COL = {1: "#3b6fb6", 2: "#c2185b", 3: "#e6a100"}; sc = [COL[l] for l in L]
m = pd.read_csv(M + "Analysis/master/master_SOG_table_union.tsv.gz", sep="\t", index_col=0)
ko_name = m.dropna(subset=["KO"]).assign(KO=lambda d: d.KO.str.split(",")).explode("KO").drop_duplicates("KO").set_index("KO").swissprot.fillna("")
pf_desc = lambda f: f.split("|")[1] if "|" in f else f
def pseudoF(D2, lab):
    n = len(lab); g = np.unique(lab); tri = lambda k: D2[np.ix_(lab == k, lab == k)][np.triu_indices((lab == k).sum(), 1)].sum() / (lab == k).sum()
    ss_t = D2[np.triu_indices(n, 1)].sum() / n; ss_w = sum(tri(k) for k in g); return ((ss_t - ss_w) / (len(g) - 1)) / (ss_w / (n - len(g)))
rng = np.random.default_rng(1); res = []
for tag, f, title, lab in (("pfam", "pfam_domain_copies_genes.tsv", "Pfam domain copies", pf_desc), ("ko", "ko_genes_union.tsv", "KO copy number (eggNOG + KofamScan)", lambda k: f"{k} {str(ko_name.get(k, ''))[:34]}")):
    F = pd.read_csv(X + f, sep="\t", index_col=0)[S]; F = F[F.max(axis=1) != F.min(axis=1)]
    Z = F.values.T.astype(float); Zc = Z - Z.mean(axis=0); U, s, Vt = np.linalg.svd(Zc, full_matrices=False); P = U * s; ve = s ** 2 / (s ** 2).sum()
    D2 = ((Z[:, None, :] - Z[None, :, :]) ** 2).sum(-1); f3 = pseudoF(D2, L); l3 = (L == 3).astype(int); fl3 = pseudoF(D2, l3)
    p3 = (1 + sum(pseudoF(D2, rng.permutation(L)) >= f3 for _ in range(9999))) / 10000; pl = (1 + sum(pseudoF(D2, rng.permutation(l3)) >= fl3 for _ in range(9999))) / 10000
    res.append(dict(dataset=title, strains=len(S), features=Z.shape[1], F_3lineages=round(f3, 3), p_3lineages=p3, F_L3_vs_rest=round(fl3, 3), p_L3_vs_rest=pl, PC1_pct=round(ve[0] * 100, 1), PC2_pct=round(ve[1] * 100, 1)))
    load = pd.Series(Vt[0], index=F.index); load.sort_values(key=abs, ascending=False).head(50).to_csv(O + f"overview_pc_loadings_noA1163_{tag}.tsv", sep="\t", header=["PC1_loading"])
    top = load.reindex(load.abs().sort_values(ascending=False).head(15).index).iloc[::-1]
    fig, ax = plt.subplots(1, 2, figsize=(14, 5.6), gridspec_kw={"width_ratios": [1.15, 1]})
    a = ax[0]; a.scatter(P[:, 0], P[:, 1], c=sc, s=90, edgecolor="k", zorder=3)
    for i, st in enumerate(S): a.annotate(st, (P[i, 0], P[i, 1]), fontsize=8, xytext=(4, 4), textcoords="offset points", color=sc[i], fontweight="bold")
    for l, c in COL.items(): a.scatter([], [], c=c, edgecolor="k", s=60, label=f"lineage {l}")
    a.legend(fontsize=8, loc="best"); a.set_xlabel(f"PC1 ({ve[0]*100:.1f}%)"); a.set_ylabel(f"PC2 ({ve[1]*100:.1f}%)"); a.axhline(0, c="#ddd", lw=0.6, zorder=0); a.axvline(0, c="#ddd", lw=0.6, zorder=0)
    a.set_title(f"{title}: PCA of 15 strains (A1163 removed)\nPERMANOVA: 3 lineages p={p3:.4f}; lineage 3 vs rest p={pl:.4f}", fontsize=9)
    b = ax[1]; b.barh(range(len(top)), top.values, color=["#b2182b" if v > 0 else "#2166ac" for v in top.values]); b.set_yticks(range(len(top))); b.set_yticklabels([lab(i) for i in top.index], fontsize=7)
    b.set_xlabel("PC1 loading (positive = higher in strains with high PC1)"); b.set_title("Features with the largest PC1 loadings", fontsize=9)
    plt.tight_layout(); plt.savefig(O + f"fig_{tag}_pca_noA1163.png", dpi=170); plt.savefig(O + f"fig_{tag}_pca_noA1163.pdf"); plt.close()
pd.DataFrame(res).to_csv(O + "overview_permanova_noA1163.tsv", sep="\t", index=False); print(pd.DataFrame(res).to_string())

# gene-content dendrograms (clustering, not a phylogeny): UPGMA on Jaccard distance of SOG presence, and Euclidean distance of KO / Pfam copy number
from scipy.cluster.hierarchy import linkage, dendrogram
from scipy.spatial.distance import pdist
cn = m.copy_numbers.str.split(",", expand=True).astype(int); cn.columns = m.strain_columns.iloc[0].split(","); cn = cn[S]
sets = [("SOG presence (Jaccard)", (cn > 0).values.T, "jaccard"), ("KO copy number (Euclidean)", pd.read_csv(X + "ko_genes_union.tsv", sep="\t", index_col=0)[S].values.T.astype(float), "euclidean"),
        ("Pfam domain copies (Euclidean)", pd.read_csv(X + "pfam_domain_copies_genes.tsv", sep="\t", index_col=0)[S].values.T.astype(float), "euclidean")]
fig, ax = plt.subplots(1, 3, figsize=(16, 4.8))
for a, (n, Z, d) in zip(ax, sets):
    Lk = linkage(pdist(Z, d), "average"); dn = dendrogram(Lk, labels=S, orientation="left", ax=a, color_threshold=0, above_threshold_color="#555", leaf_font_size=9)
    for tl in a.get_ymajorticklabels(): tl.set_color(COL[int(lin.loc[tl.get_text(), "lineage"])]); tl.set_fontweight("bold")
    a.set_title(n, fontsize=10); a.set_xlabel("distance (UPGMA)")
for l, c in COL.items(): ax[0].plot([], [], "s", c=c, label=f"lineage {l}")
ax[0].legend(fontsize=8, loc="lower left"); fig.suptitle("Gene-content clustering of 15 strains (A1163 removed); labels coloured by lineage. This is clustering of gene content, not a phylogeny.", fontsize=10)
plt.tight_layout(); plt.savefig(O + "fig_gene_content_tree.png", dpi=170); plt.savefig(O + "fig_gene_content_tree.pdf"); plt.close()
