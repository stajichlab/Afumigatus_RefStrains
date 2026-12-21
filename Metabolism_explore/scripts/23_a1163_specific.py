#!/usr/bin/env python3
"""A1163 vs the other 15 strains: KOs and Pfam domains found only in A1163, with higher counts in A1163, or missing from A1163 only.
Gene level: A1163 gene IDs, SOG, number of other strains with a member in that SOG, SwissProt name, which tool gave the KO.
Inputs: Analysis/matrices/{ko_genes,ko_genes_union,pfam_genes,pfam_domain_copies_genes}.tsv, BFD tables (eggnog, swissprot_best, pfam), Analysis/kofamscan/kofam_gene_ko.tsv.gz, Orthology/Refined_SOGs.tsv.
Outputs: Analysis/a1163/*.tsv. Pfam domain present = hit with i-Evalue <= 1e-3. Run: /usr/bin/python3.12 23_a1163_specific.py (no -I)."""
import re, os
import pandas as pd
M = "/bigdata/stajichlab/shared/projects/Afumigatus_RefStrains/Metabolism_explore/"; X = M + "Analysis/matrices/"; O = M + "Analysis/a1163/"; os.makedirs(O, exist_ok=True)
ld = lambda f: pd.read_csv(X + f, sep="\t", index_col=0)
kf = pd.read_csv(M + "Analysis/kofamscan/kofam_gene_ko.tsv.gz", sep="\t")
eg = pd.read_parquet(M + "BFD_run/tables/eggnog.parquet", columns=["protein_id", "kegg_ko"]).set_index("protein_id").kegg_ko.fillna("")
sw = pd.read_parquet(M + "BFD_run/tables/swissprot_best.parquet", columns=["protein_id", "protein_name"]).set_index("protein_id").protein_name
pf = pd.read_parquet(M + "BFD_run/tables/pfam.parquet", columns=["protein_id", "pfam_acc", "pfam_id", "domain_i_evalue"]); pf = pf[(pf.domain_i_evalue <= 1e-3) & pf.protein_id.str.startswith("AFUB_")]
pf["feature"] = pf.pfam_acc.str.split(".").str[0] + "|" + pf.pfam_id
sog = pd.read_csv(M + "Orthology/Refined_SOGs.tsv", sep="\t", index_col=0, dtype=str).fillna("")
S = [c for c in sog.columns if c != "Af293"]; p2s = {x: sid for sid, r in sog.iterrows() for c in S for x in re.split(r"[,;] *", r[c]) if x}
def gene_info(g):
    sid = p2s.get(g, ""); n = sum(1 for c in S if c != "A1163" and sid and sog.loc[sid, c]) if sid else 0
    return dict(gene=g, SOG=sid or "none", other_strains_with_member_in_SOG=n if sid else "", swissprot=sw.get(g, ""))
def ko_genes(ko):
    e = set(eg.index[eg.str.contains(ko) & eg.index.str.startswith("AFUB_")]); k = set(kf[(kf.KO == ko) & kf.gene.str.startswith("AFUB_")].gene)
    return [dict(KO=ko, **gene_info(g), KO_from=("both" if g in e and g in k else "eggNOG" if g in e else "KofamScan")) for g in sorted(e | k)]
def pf_genes(feat):
    return [dict(feature=feat, **gene_info(g)) for g in sorted(set(pf[pf.feature == feat].protein_id))]
def cmp_tab(m):
    o = m.drop(columns="A1163"); t = pd.DataFrame({"A1163": m.A1163, "others_min": o.min(axis=1), "others_median": o.median(axis=1), "others_max": o.max(axis=1), "n_other_strains_with": (o > 0).sum(axis=1)})
    return pd.concat([t, o], axis=1)
res = {}
for tag, f in (("ko_eggnog", "ko_genes.tsv"), ("ko_union", "ko_genes_union.tsv"), ("pfam_genes", "pfam_genes.tsv"), ("pfam_copies", "pfam_domain_copies_genes.tsv")):
    t = cmp_tab(ld(f)); t.index.name = "feature"
    only = t[(t.A1163 > 0) & (t.n_other_strains_with == 0)].sort_values("A1163", ascending=False)
    ex = t[(t.A1163 > t.others_max) & (t.n_other_strains_with > 0)].assign(excess_over_max=lambda d: d.A1163 - d.others_max).sort_values("excess_over_max", ascending=False)
    lack = t[(t.A1163 == 0) & (t.n_other_strains_with == 15)]
    only.to_csv(O + f"{tag}_A1163_only.tsv", sep="\t"); ex.to_csv(O + f"{tag}_A1163_higher_than_all_others.tsv", sep="\t"); lack.to_csv(O + f"{tag}_A1163_lacks_present_in_all_others.tsv", sep="\t")
    res[tag] = (only, ex, lack); print(tag, "| A1163 only:", len(only), "| higher than all others:", len(ex), "| A1163 lacks, all 15 others have:", len(lack))
pd.DataFrame([r for ko in res["ko_union"][0].index for r in ko_genes(ko)]).to_csv(O + "ko_union_A1163_only_genes.tsv", sep="\t", index=False)
pd.DataFrame([r for ft in res["pfam_genes"][0].index for r in pf_genes(ft)]).to_csv(O + "pfam_A1163_only_genes.tsv", sep="\t", index=False)
# genes carrying the domains with the largest copy excess (Ank repeats etc.), with their SOG status
top = list(res["pfam_copies"][1].head(12).index); rows = []
for ft in top:
    for g in sorted(set(pf[pf.feature == ft].protein_id)): rows.append(dict(feature=ft, **gene_info(g)))
d = pd.DataFrame(rows); d.to_csv(O + "pfam_top_excess_domains_A1163_genes.tsv", sep="\t", index=False)
print("A1163 genes with the top-12 excess domains:", d.gene.nunique(), "| of those with no SOG:", int((d.SOG == "none").sum() and d[d.SOG == "none"].gene.nunique()))
