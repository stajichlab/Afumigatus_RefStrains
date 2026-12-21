#!/usr/bin/env python3
"""Local gene order at the fumigaclavine/ergot-type cluster (47_10 CM079222.1, genes V6Z79_000001-000012) and its flank (000013-000033) in strains of lineages 1, 2, 3.
Genes are coloured by OrthoFinder orthogroup (OG), taken from the OG table (Orthology/results_of_20261221/Results_Dec21/Orthogroups/Orthogroups.tsv).
For each strain, the region is the span of genes that belong to the 33 reference OGs on the contig that holds most of them. Strains are flipped to match 47_10 orientation.
Strains: 47_10 (L1), ATCC_46645 (L2), D141 (L2), W72310 (L3), eAF1436 (L3), eAF1560 (L3, cluster deleted). Lines join the same OG in adjacent rows.
In 47_10 the shaded box is the low-depth region from the eAF1560 read mapping (CM079222.1:2,920-33,077; Analysis/validation/ergot/junction/junction_summary.md).
Outputs: Analysis/validation/ergot_synteny_loss_compare/fig_ergot_synteny.png, region_genes.tsv, cluster_presence.tsv. Run: /usr/bin/python3.12 27_ergot_synteny.py (no -I)."""
import re, os, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrow, Rectangle
M = "/bigdata/stajichlab/shared/projects/Afumigatus_RefStrains/Metabolism_explore/"; O = M + "Analysis/validation/ergot_synteny_loss_compare/"; os.makedirs(O, exist_ok=True)
og = pd.read_csv(M + "Orthology/results_of_20261221/Results_Dec21/Orthogroups/Orthogroups.tsv", sep="\t", index_col=0, dtype=str).fillna("")
STR = [("47_10", 1), ("ATCC_46645", 2), ("D141", 2), ("W72310", 3), ("eAF1436", 3), ("eAF1560", 3)]
strip = lambda x: re.sub(r"-T\d+(-p\d+)?$", "", x)
g2o = {s: {strip(x): o for o, r in og[s].items() for x in re.split(r"[,;] *", r) if x} for s, _ in STR}
def genes(s):
    r = []
    for l in open(M + f"gff/{s}.gff3"):
        c = l.rstrip("\n").split("\t")
        if len(c) > 8 and c[2] == "gene":
            m = re.search(r"locus_tag=([^;]+)", c[8]) or re.search(r"ID=([^;]+)", c[8]); i = m.group(1); i = i[5:] if i.startswith("gene-") else i
            r.append((c[0], int(c[3]), int(c[4]), c[6], i))
    return pd.DataFrame(r, columns=["contig", "start", "end", "strand", "gene"])
ref = genes("47_10"); refreg = ref[(ref.contig == "CM079222.1")].sort_values("start").reset_index(drop=True)
refgenes = [f"V6Z79_{i:06d}" for i in range(1, 34)]; refog = [g2o["47_10"][x] for x in refgenes]
NAMES = {"OG0008511": "M35 protease", "OG0008512": "easF", "OG0008513": "easE", "OG0008514": "dmaW", "OG0008515": "easC", "OG0008516": "easN", "OG0008517": "easM", "OG0008518": "easD", "OG0000494": "easL", "OG0008519": "easK", "OG0008520": "easG", "OG0008521": "easA"}
CLUSTER = list(NAMES); FLANK = [o for o in refog if o not in CLUSTER]
cm = plt.get_cmap("tab20"); colour = {o: cm(i % 20) for i, o in enumerate(CLUSTER)}; gm = plt.get_cmap("Greys")
for i, o in enumerate(FLANK): colour[o] = gm(0.25 + 0.5 * ((i * 7) % 11) / 10)
rows = []; fig, ax = plt.subplots(figsize=(17, 2.2 * len(STR) + 1.2)); pos = {}; trk = {}
for k, (s, lin) in enumerate(STR):
    g = genes(s); g["og"] = g.gene.map(g2o[s]); h = g[g.og.isin(refog)]
    ctg = h.contig.value_counts().index[0]; r = g[g.contig == ctg].sort_values("start"); hh = h[h.contig == ctg]
    lo, hi = hh.start.min(), hh.end.max()
    if s == "eAF1560": pass
    r = r[(r.end >= lo - 6000) & (r.start <= hi + 6000)].copy()
    # orientation relative to 47_10 via order of reference OGs
    ordv = [refog.index(o) for o in hh.sort_values("start").og]; flip = np.corrcoef(range(len(ordv)), ordv)[0, 1] < 0 if len(ordv) > 2 else False
    clen = r.end.max()
    cmax = g[g.contig == ctg].end.max()
    x0 = r.start.min(); x1 = r.end.max()
    if flip: r["s2"] = x1 - r.end; r["e2"] = x1 - r.start; r["st2"] = r.strand.map({"+": "-", "-": "+"})
    else: r["s2"] = r.start - x0; r["e2"] = r.end - x0; r["st2"] = r.strand
    y = -k * 2.2; trk[s] = (y, x1 - x0)
    ax.hlines(y, 0, x1 - x0, color="#999", lw=0.8)
    for _, q in r.iterrows():
        o = q.og if isinstance(q.og, str) else None; c = colour.get(o, "white") if o in refog else "white"
        d = (q.e2 - q.s2) * (1 if q.st2 == "+" else -1); x = q.s2 if q.st2 == "+" else q.e2
        ax.add_patch(FancyArrow(x, y, d, 0, width=0.42, head_width=0.42, head_length=min(abs(d) * 0.35, 500), length_includes_head=True, fc=c, ec="k", lw=0.5))
        if o in NAMES: ax.text((q.s2 + q.e2) / 2, y + 0.38, NAMES[o], ha="center", fontsize=7, rotation=45)
        if o in refog: pos.setdefault(o, {})[s] = ((q.s2 + q.e2) / 2, y)
        rows.append(dict(strain=s, lineage=lin, contig=ctg, flipped=flip, gene=q.gene, start=q.start, end=q.end, strand=q.strand, og=q.og if isinstance(q.og, str) else "", ref_og=o in refog))
    n_cl = int(hh.og.isin(CLUSTER).sum()); ax.text(-1500, y, f"{s}  (lineage {lin})\n{ctg}\ncluster OGs: {n_cl}/12 | flank OGs: {int(hh.og.isin(FLANK).sum())}/{len(FLANK)}", ha="right", va="center", fontsize=8)
    # contig ends
    if (not flip and r.start.min() == g[g.contig == ctg].start.min()) or (flip and r.end.max() == cmax):
        pass
    if s == "eAF1560":
        ax.plot([0, 0], [y - 0.5, y + 0.5], color="red", lw=3); ax.text(1200, y - 0.8, "scaffold_2 end (telomere repeat, 4,685,192): cluster absent, flank genes start at the end", fontsize=7, color="red")
    if s == "47_10":
        ax.add_patch(Rectangle((2920 - x0, y - 0.45), 33077 - 2920, 0.9, fc="none", ec="red", ls="--", lw=1.3)); ax.text((2920 + 33077) / 2 - x0, y - 0.75, "region with ~0 depth of eAF1560 reads (47_10 CM079222.1:2,920-33,077)", color="red", fontsize=7, ha="center")
for o, d in pos.items():
    ss = [s for s, _ in STR if s in d]
    for a, b in zip(ss, ss[1:]):
        ia, ib = [s for s, _ in STR].index(a), [s for s, _ in STR].index(b)
        if ib - ia == 1: ax.plot([d[a][0], d[b][0]], [d[a][1] - 0.25, d[b][1] + 0.25], color=colour[o], lw=0.8, alpha=0.6, zorder=0)
ax.set_xlim(-1500, 100000); ax.set_ylim(-2.2 * len(STR) + 0.9, 1.6); ax.set_xlabel("bp from region start (each strain flipped to the 47_10 orientation)"); ax.set_yticks([])
for sp in ("left", "right", "top"): ax.spines[sp].set_visible(False)
ax.set_title("Fumigaclavine / ergot-type cluster (coloured, labelled) and flanking genes (grey) across lineages: gene order by OrthoFinder orthogroup\nwhite arrows = genes with no orthogroup in the reference region", fontsize=10)
plt.subplots_adjust(left=0.2); plt.savefig(O + "fig_ergot_synteny.png", dpi=170, bbox_inches="tight"); plt.close()
d = pd.DataFrame(rows); d.to_csv(O + "region_genes.tsv", sep="\t", index=False)
pres = pd.DataFrame({s: {NAMES.get(o, o): int((d[(d.strain == s) & (d.og == o)]).shape[0]) for o in refog} for s, _ in STR}); pres.to_csv(O + "cluster_presence.tsv", sep="\t"); print(pres.to_string()); print(d.groupby("strain").agg(contig=("contig", "first"), n=("gene", "size"), flipped=("flipped", "first")))
