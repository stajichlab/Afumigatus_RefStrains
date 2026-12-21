#!/usr/bin/env python3
"""Merge KofamScan (significant hits, '*' = score >= KO threshold) with eggNOG KO calls.
Writes Analysis/matrices/ko_genes_kofam.tsv (KofamScan only), ko_genes_union.tsv (eggNOG or KofamScan; genes counted once per KO),
Analysis/kofamscan/{kofam_gene_ko.tsv.gz, kofam_vs_eggnog_per_strain.tsv, kofam_vs_eggnog_ko_variation.tsv}.
Run with /usr/bin/python3.12 (no -I; needs pandas + pyarrow)."""
import gzip, collections, pandas as pd
M = "/bigdata/stajichlab/shared/projects/Afumigatus_RefStrains/Metabolism_explore/"; K = M + "Analysis/kofamscan/"; X = M + "Analysis/matrices/"
S = list(pd.read_csv(X + "ko_genes.tsv", sep="\t", index_col=0).columns)
kg = set(); rows = []
for s in S:
    for l in gzip.open(f"{K}{s}.kofamscan.detail.tsv.gz", "rt"):
        if not l.startswith("*"): continue
        c = l.rstrip("\n").split("\t"); rows.append((s, c[1], c[2], float(c[4]), float(c[5])))
kf = pd.DataFrame(rows, columns=["strain", "gene", "KO", "score", "evalue"]).drop_duplicates(["gene", "KO"])
kf.to_csv(K + "kofam_gene_ko.tsv.gz", sep="\t", index=False)
eg = pd.read_parquet(M + "BFD_run/tables/eggnog.parquet", columns=["protein_id", "kegg_ko"])
keep = {}
for s in S:
    keep[s] = {l[1:].strip() for l in open(f"{M}Orthology/input/{s}.fa") if l[0] == ">"}
g2s = {g: s for s, ids in keep.items() for g in ids}
er = [(g2s[p], p, t.replace("ko:", "")) for p, v in zip(eg.protein_id, eg.kegg_ko) if p in g2s and v and v != "-" for t in v.split(",") if t and t != "-"]
ek = pd.DataFrame(er, columns=["strain", "gene", "KO"]).drop_duplicates(["gene", "KO"])
def mat(df): return df.groupby(["KO", "strain"]).size().unstack(fill_value=0).reindex(columns=S, fill_value=0)
mk, me = mat(kf), mat(ek); mu = mat(pd.concat([kf[["strain", "gene", "KO"]], ek]).drop_duplicates(["gene", "KO"]))
mk.to_csv(X + "ko_genes_kofam.tsv", sep="\t"); mu.to_csv(X + "ko_genes_union.tsv", sep="\t")
def cls(m):
    a = (m == 0).sum(axis=1); r = m.max(axis=1) - m.min(axis=1)
    return pd.Series(["invariant" if (x == 0 and y == 0) else "copy_number_varies" if x == 0 else "singleton_strain" if x == 15 else "presence_absence" for x, y in zip(a, r)], index=m.index)
out = pd.DataFrame({"eggnog": cls(me).value_counts(), "kofamscan": cls(mk).value_counts(), "union": cls(mu).value_counts()}).fillna(0).astype(int)
out.loc["n_KOs"] = [len(me), len(mk), len(mu)]; out.to_csv(K + "kofam_vs_eggnog_ko_variation.tsv", sep="\t"); print(out.to_string())
gk = kf.groupby("strain").gene.nunique(); ge = ek.groupby("strain").gene.nunique(); gu = pd.concat([kf[["strain", "gene", "KO"]], ek]).groupby("strain").gene.nunique()
pairs_k = set(zip(kf.gene, kf.KO)); pairs_e = set(zip(ek.gene, ek.KO))
per = pd.DataFrame({"genes": {s: len(keep[s]) for s in S}, "genes_with_KO_eggnog": ge, "genes_with_KO_kofam": gk, "genes_with_KO_union": gu})
per["pairs_both"] = pd.Series(collections.Counter(g2s[g] for g, k in pairs_k & pairs_e)); per["pairs_eggnog_only"] = pd.Series(collections.Counter(g2s[g] for g, k in pairs_e - pairs_k)); per["pairs_kofam_only"] = pd.Series(collections.Counter(g2s[g] for g, k in pairs_k - pairs_e))
per.to_csv(K + "kofam_vs_eggnog_per_strain.tsv", sep="\t"); print(per.to_string())
print("gene-KO pairs: both", len(pairs_k & pairs_e), "eggNOG only", len(pairs_e - pairs_k), "KofamScan only", len(pairs_k - pairs_e))
# KOs with presence/absence under eggNOG but complete under the union
pa = me.index[(me == 0).any(axis=1) & (me.sum(axis=1) > 0)]
fixed = [k for k in pa if k in mu.index and (mu.loc[k] > 0).all()]
print("eggNOG presence/absence KOs:", len(pa), "| present in all 16 strains in the union:", len(fixed))
pd.Series(fixed, name="KO").to_csv(K + "eggnog_pa_ko_resolved_by_union.tsv", index=False)
