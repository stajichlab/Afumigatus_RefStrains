#!/usr/bin/python3.12
"""Check the four DeepKOALA lineage 3 KO flags at gene level.

For each flagged KO: find genes with an above-threshold DeepKOALA call for that KO, find their SOG(s)
in Orthology/Refined_SOGs.tsv, then list every member gene of those SOGs (all 16 strains) with
DeepKOALA best KO / probability / threshold, KofamScan KO, eggNOG KO, best SwissProt hit, Pfam domains,
protein length. This shows whether the flag is a real presence/absence (no gene) or a threshold effect
(ortholog present with the KO just below threshold or with another KO).
Outputs: Analysis/deepkoala/ko_flag_check/<KO>_members.tsv, flag_summary.tsv
Run: /usr/bin/python3.12 32_deepkoala_flag_check.py (no -I)."""
import re
import numpy as np
import pandas as pd
from pathlib import Path

M = Path("/bigdata/stajichlab/shared/projects/Afumigatus_RefStrains/Metabolism_explore")
A, T = M / "Analysis", M / "BFD_run/tables"
OUT = A / "deepkoala/ko_flag_check"
OUT.mkdir(exist_ok=True)
FLAGS = {"K06422": "small acid-soluble spore protein E", "K06910": "phosphatidylethanolamine-binding protein",
         "K07209": "inhibitor of nuclear factor kappa-B kinase subunit beta", "K27387": "eisosome protein SEG"}
lin = pd.read_csv(A / "strain_lineages.tsv", sep="\t")
lin = lin[lin["in_16_strain_set"].astype(str) == "yes"]
LIN = dict(zip(lin["strain"], lin["lineage"]))
S = sorted(LIN)

dk = pd.concat([pd.read_csv(A / f"deepkoala/raw/{s}.deepkoala_202612.tsv.gz", sep="\t").assign(strain=s) for s in S])
dk = dk.set_index("id_protein")
kofam = pd.read_csv(A / "kofamscan/kofam_gene_ko.tsv.gz", sep="\t")
kofam = kofam.groupby("gene")["KO"].apply(lambda x: ",".join(sorted(set(x))))
egg = pd.read_parquet(T / "eggnog.parquet", columns=["protein_id", "kegg_ko", "description"]).drop_duplicates("protein_id").set_index("protein_id")
sp = pd.read_parquet(T / "swissprot_best.parquet", columns=["protein_id", "protein_name", "org_code", "pident_x10", "scov_x10", "q_len"]).drop_duplicates("protein_id").set_index("protein_id")
pf = pd.read_parquet(T / "pfam.parquet", columns=["protein_id", "pfam_id", "domain_i_evalue"])
pf = pf[pf["domain_i_evalue"] < 1e-3].groupby("protein_id")["pfam_id"].apply(lambda x: ";".join(x))

R = pd.read_csv(M / "Orthology/Refined_SOGs.tsv", sep="\t", index_col=0)
prot2sog = {}
for sog, row in R.iterrows():
    for s in S:
        v = row.get(s)
        if isinstance(v, str):
            for g in re.split(r"[,;] *", v):
                prot2sog[g] = sog

summ = []
for ko, name in FLAGS.items():
    called = dk[(dk["id_ko"] == ko) & (dk["above_threshold"] == 1)]
    sogs = sorted({prot2sog.get(p, "no_SOG") for p in called.index})
    rows = []
    for sog in sogs:
        if sog == "no_SOG":
            members = list(called.index[[prot2sog.get(p) is None for p in called.index]])
        else:
            members = [p for p, g in prot2sog.items() if g == sog]
        for p in members:
            if p not in dk.index:
                continue
            d = dk.loc[p]
            st = d["strain"]
            rows.append(dict(KO=ko, SOG=sog, strain=st, lineage=LIN[st], protein=p, len=sp["q_len"].get(p, np.nan),
                             dk_best_ko=d["id_ko"], dk_prob=d["probability"], dk_thr=d["threshold"], dk_call=int(d["above_threshold"]),
                             dk_def=d["definition"], kofam_ko=kofam.get(p, ""),
                             eggnog_ko=egg["kegg_ko"].get(p, ""), eggnog_desc=egg["description"].get(p, ""),
                             sp_hit=sp["protein_name"].get(p, ""), sp_org=sp["org_code"].get(p, ""),
                             sp_pident=sp["pident_x10"].get(p, np.nan) / 10 if p in sp.index else np.nan,
                             sp_scov=sp["scov_x10"].get(p, np.nan) / 10 if p in sp.index else np.nan, pfam=pf.get(p, "")))
    df = pd.DataFrame(rows).sort_values(["SOG", "lineage", "strain", "protein"])
    df.to_csv(OUT / f"{ko}_members.tsv", sep="\t", index=False)
    for sog, g in df.groupby("SOG"):
        called_g = g[g.dk_call == 1]
        miss = g[g.dk_call == 0]
        summ.append(dict(KO=ko, SOG=sog, members=len(g), strains=g.strain.nunique(),
                         called_L1=int((called_g.lineage == 1).sum()), called_L2=int((called_g.lineage == 2).sum()),
                         called_L3=int((called_g.lineage == 3).sum()),
                         present_not_called_L3=int(((miss.lineage == 3)).sum()),
                         present_not_called_other=int(((miss.lineage != 3)).sum()),
                         prob_called_min=called_g.dk_prob.min(), thr=g.dk_thr.median(),
                         prob_uncalled_L3_max=miss[miss.lineage == 3].dk_prob.max() if (miss.lineage == 3).any() else np.nan,
                         top_pfam=g.pfam.replace("", np.nan).mode().iloc[0] if g.pfam.replace("", np.nan).notna().any() else "",
                         top_sp=g.sp_hit.replace("", np.nan).mode().iloc[0] if g.sp_hit.replace("", np.nan).notna().any() else ""))
s = pd.DataFrame(summ)
s.to_csv(OUT / "flag_summary.tsv", sep="\t", index=False)
pd.set_option("display.width", 250)
print(s.to_string(index=False))
