#!/usr/bin/env python3
"""TargetP 2.0 and dbCAN CGC from the per-strain pipeline files (the merged parquet tables were partial when read).
TargetP: BFD_run/results/function/targetP/*/<LT>_summary.targetp2.gz. CGC: BFD_run/results/function/cazy_cgc/*/<name>.cgc.tsv.gz.
Outputs Analysis/secretome/targetp_per_strain.tsv, secretome_overlap.tsv (agreement of SP calls among DeepLoc2, Phobius, SignalP6, TargetP),
secretome_sog_discordance_targetp.tsv; Analysis/cgc/cgc_per_strain.tsv, cgc_sog_membership.tsv (SOGs in CAZyme gene clusters, presence among strains)."""
import glob, gzip, re, os, collections
import numpy as np, pandas as pd
M = "/bigdata/stajichlab/shared/projects/Afumigatus_RefStrains/Metabolism_explore/"; os.makedirs(M + "Analysis/cgc", exist_ok=True)
calls = pd.read_csv(M + "Analysis/secretome/secretome_protein_calls.tsv.gz", sep="\t")
sm = pd.read_parquet(M + "BFD_run/tables/samples.parquet"); lt2s = dict(zip(sm["LOCUSTAG"], sm["STRAIN"]))
tp = {}
for f in glob.glob(M + "BFD_run/results/function/targetP/*/*_summary.targetp2.gz"):
    for l in gzip.open(f, "rt"):
        if l[0] != "#": c = l.rstrip("\n").split("\t"); tp[c[0]] = c[1]
calls["targetp"] = calls.protein_id.map(tp); calls["tp_scored"] = calls.targetp.notna()
calls["sp_targetp"] = calls.targetp.eq("SP"); calls["mtp_targetp"] = calls.targetp.eq("mTP")
sig = {}
for f in glob.glob(M + "BFD_run/results/function/signalp/*/*.signalp.results.txt.gz"):
    for l in gzip.open(f, "rt"):
        if l[0] != "#": c = l.rstrip("\n").split("\t"); sig[c[0].split(" ")[0]] = c[1]
calls["sp_signalp"] = calls.protein_id.map(lambda p: sig.get(p, "OTHER") != "OTHER")
t = calls.groupby("strain").agg(genes=("protein_id", "size"), targetp_scored=("tp_scored", "sum"), sp_targetp=("sp_targetp", "sum"), mtp_targetp=("mtp_targetp", "sum"))
t["sp_targetp_pct"] = (100 * t.sp_targetp / t.genes).round(2); t["mtp_targetp_pct"] = (100 * t.mtp_targetp / t.genes).round(2)
t.to_csv(M + "Analysis/secretome/targetp_per_strain.tsv", sep="\t"); print(t.to_string())
calls["n_tools_SP"] = calls[["sp_deeploc", "sp_phobius", "sp_signalp", "sp_targetp"]].sum(axis=1)
ov = calls.groupby("strain").n_tools_SP.apply(lambda x: pd.Series({"SP_by_>=1_tool": int((x >= 1).sum()), "SP_by_>=3_tools": int((x >= 3).sum()), "SP_by_all_4": int((x == 4).sum())})).unstack()
ov.to_csv(M + "Analysis/secretome/secretome_overlap.tsv", sep="\t"); print(ov.to_string())
calls.to_csv(M + "Analysis/secretome/secretome_protein_calls_4tools.tsv.gz", sep="\t", index=False)
# SOG-level discordance using >=3 of 4 tools agreeing on SP
sog = pd.read_csv(M + "Orthology/Refined_SOGs.tsv", sep="\t", index_col=0, dtype=str).fillna("")
S = [c for c in sog.columns if c != "Af293"]; sp3 = dict(zip(calls.protein_id, calls.n_tools_SP >= 3))
sw = pd.read_parquet(M + "BFD_run/tables/swissprot_best.parquet", columns=["protein_id", "protein_name"]).set_index("protein_id")["protein_name"].to_dict()
rows = []
for sid, r in sog[S].iterrows():
    m = {s: [x for x in re.split(r"[,;] *", r[s]) if x] for s in S}; pres = [s for s in S if m[s]]
    if len(pres) < 2: continue
    st = {s: any(sp3.get(p, False) for p in m[s]) for s in pres}; n = sum(st.values())
    if 0 < n < len(pres):
        nm = collections.Counter(sw.get(p) for s in pres for p in m[s] if sw.get(p)).most_common(1)
        rows.append((sid, len(pres), n, ",".join(s for s in pres if st[s]) if n <= len(pres) / 2 else "all except " + ",".join(s for s in pres if not st[s]), nm[0][0] if nm else ""))
d = pd.DataFrame(rows, columns=["SOG", "n_strains_present", "n_with_SP_3of4_tools", "strains_with_SP_or_exceptions", "swissprot"]).sort_values("n_with_SP_3of4_tools")
d.to_csv(M + "Analysis/secretome/secretome_sog_discordance_targetp.tsv", sep="\t", index=False); print(len(d), "SOGs with discordant SP (>=3 of 4 tools)")
# CGC
g2sog = {}
for sid, r in sog[S].iterrows():
    for s in S:
        for p in re.split(r"[,;] *", r[s]):
            if p: g2sog[p] = sid
rows, mem = [], collections.defaultdict(set)
for f in glob.glob(M + "BFD_run/results/function/cazy_cgc/*/*.cgc.tsv.gz"):
    n = os.path.basename(f).replace(".cgc.tsv.gz", "").replace("Aspergillus_fumigatus_", "")
    x = pd.read_csv(f, sep="\t"); x.columns = ["cgc", "type", "contig", "protein", "start", "stop", "strand", "annot"]
    rows.append((n, x.cgc.nunique(), len(x), int((x.type == "CAZyme").sum()), int((x.type == "TC").sum()), int((x.type == "TF").sum()), int((x.type == "STP").sum())))
    for p in x.protein:
        if p in g2sog: mem[g2sog[p]].add(n)
c = pd.DataFrame(rows, columns=["strain", "n_CGC", "genes_in_CGC", "CAZyme", "TC", "TF", "STP"]).set_index("strain").sort_index()
c.to_csv(M + "Analysis/cgc/cgc_per_strain.tsv", sep="\t"); print(c.to_string())
m_ = pd.DataFrame([(k, len(v), ",".join(sorted(v)), sw.get(next((p for s in S for p in re.split(r"[,;] *", sog.loc[k, s]) if p in sw), ""), "")) for k, v in mem.items()], columns=["SOG", "n_strains_in_CGC", "strains", "swissprot"])
m_["n_strains_with_gene"] = [sum(1 for s in S if sog.loc[k, s]) for k in m_.SOG]
m_ = m_[(m_.n_strains_in_CGC < m_.n_strains_with_gene)].sort_values("n_strains_in_CGC"); m_.to_csv(M + "Analysis/cgc/cgc_sog_membership.tsv", sep="\t", index=False)
print(len(m_), "SOGs in a CGC in some but not all strains that have the gene")
