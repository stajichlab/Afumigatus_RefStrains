#!/usr/bin/env python3
"""Annotate the SOGs that differ in lineage 3 (and in the 4-strain TTC subpopulation) and look up genes named in the HetSet draft.
Inputs: Analysis/lineage3/SOG_copy_number_*_vs_rest.tsv (fdr<0.05), Analysis/master/master_SOG_table_union.tsv.gz, Orthology/Refined_SOGs.tsv.
Named genes (draft text; Afu* ids converted to AFUA_* Af293 ids): fmaE Afu8g00470, chi5 Afu3g07110, STE6-like Afu6g03080, grg1 Afu5g14210.
Outputs: Analysis/lineage3/SOG_differing_annotated.tsv, named_genes_by_lineage.tsv. Run: /usr/bin/python3.12 25_lineage3_annotate.py (no -I)."""
import re, pandas as pd
M = "/bigdata/stajichlab/shared/projects/Afumigatus_RefStrains/Metabolism_explore/"; O = M + "Analysis/lineage3/"
m = pd.read_csv(M + "Analysis/master/master_SOG_table_union.tsv.gz", sep="\t", index_col=0)
rows = []
for tag in ("L3", "subpop4"):
    t = pd.read_csv(O + f"SOG_copy_number_{tag}_vs_rest.tsv" if tag == "L3" else O + "SOG_copy_number_subpop4_vs_rest.tsv", sep="\t", index_col=0)
    t = t[t.fdr < 0.05]
    for sid, r in t.iterrows():
        a = m.loc[sid]; rows.append(dict(contrast=tag, SOG=sid, direction="more in group" if r.diff_mean_L3_minus_rest > 0 else "fewer in group", mean_group=round(r.mean_group, 2), mean_rest=round(r.mean_rest, 2), fdr=round(r.fdr, 4), separated=r.separated,
            pangenome_class=a.pangenome_class, KO=a.KO, swissprot=a.swissprot, pfam=a.pfam, secreted_frac=a.secreted_frac, copy_numbers=a.copy_numbers))
d = pd.DataFrame(rows); d.to_csv(O + "SOG_differing_annotated.tsv", sep="\t", index=False)
print(d.groupby(["contrast", "direction"]).size()); print(d.groupby("contrast").pangenome_class.value_counts())
for tag in ("L3", "subpop4"): print("\n", tag, "(top by annotation)"); print(d[d.contrast == tag][["SOG", "direction", "mean_group", "mean_rest", "swissprot", "KO", "pfam"]].head(25 if tag == "L3" else 40).to_string(max_colwidth=45))
# named genes: Af293 is not in the SOG table, so use the OG table (Orthogroups.tsv) and count genes per strain in the OG; also list the SOGs of that OG
og = pd.read_csv(M + "Orthology/results_of_20261221/Results_Dec21/Orthogroups/Orthogroups.tsv", sep="\t", index_col=0, dtype=str).fillna("")
named = {"fmaE": "Afu8g00470", "chi5": "Afu3g07110", "STE6-like": "Afu6g03080", "grg1": "Afu5g14210"}
S = list(m.strain_columns.iloc[0].split(",")); out = []
for n, g in named.items():
    hit = [o for o, v in og["Af293"].items() if re.search(r"(^|, )" + g + "-", v)]
    if not hit: out.append(dict(name=n, gene=g, OG="not found")); continue
    for o in hit:
        r = og.loc[o]; sogs = list(m.index[m.OG == o])
        out.append(dict(name=n, gene=g, OG=o, SOGs=";".join(sogs), **{c: len([x for x in re.split(r"[,;] *", r[c]) if x]) for c in S + ["Af293"]}, swissprot=(m.loc[sogs[0]].swissprot if sogs else "")))
o = pd.DataFrame(out); o.to_csv(O + "named_genes_by_lineage.tsv", sep="\t", index=False); print(o.T.to_string())
