#!/usr/bin/env python3
"""Alternative-isoform domain composition (Pfam), signal peptide (DeepLoc2, TargetP2) and eggNOG KO, per strain and across strains.
Unit: gene with >= 2 annotated protein isoforms (pep/<strain>.proteins.fa; id = <gene>-T<n>). Reference isoform = the one in Orthology/input (longest CDS).
Domain present = Pfam hit with domain i-Evalue <= 1e-3 (BFD pfam table). Domain "truncated" = present in both isoforms but covering < 70% of the reference isoform's HMM span... see code.
Events per (alt isoform vs reference): domain_lost, domain_gained, domain_truncated, sp_lost, sp_gained, ko_lost/ko_changed.
Cross-strain: events are mapped to SOGs through the reference isoform. A SOG event is 'conserved' when the same Pfam domain is lost/gained in alt isoforms in >= 2 strains.
Outputs Analysis/isoform/: isoform_pairs.tsv.gz, isoform_summary_per_strain.tsv, domain_loss_counts.tsv, sog_conserved_events.tsv, fig_isoform_*.png.
Run: /usr/bin/python3.12 22_isoform_domains.py (no -I)."""
import re, os, glob, collections
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
M = "/bigdata/stajichlab/shared/projects/Afumigatus_RefStrains/Metabolism_explore/"; O = M + "Analysis/isoform/"; os.makedirs(O, exist_ok=True)
EV = 1e-3; TRUNC = 0.7
strip = lambda i: re.sub(r"-T\d+$", "", i)
S = sorted(os.path.basename(f).split(".")[0] for f in glob.glob(M + "pep/*.proteins.fa"))
iso, plen, ref = {}, {}, {}
for s in S:
    g = collections.defaultdict(list); cur = None
    for l in open(f"{M}pep/{s}.proteins.fa"):
        if l[0] == ">": cur = l[1:].split()[0]; g[strip(cur)].append(cur); plen[cur] = 0
        else: plen[cur] += len(l.strip().rstrip("*"))
    iso[s] = {k: v for k, v in g.items() if len(v) > 1}
    for l in open(f"{M}Orthology/input/{s}.fa"):
        if l[0] == ">": ref[strip(l[1:].strip())] = l[1:].strip()
pf = pd.read_parquet(M + "BFD_run/tables/pfam.parquet", columns=["protein_id", "pfam_acc", "pfam_id", "pfam_len", "domain_i_evalue", "hmm_from", "hmm_to"])
pf = pf[pf.domain_i_evalue <= EV].copy(); pf["span"] = (pf.hmm_to - pf.hmm_from + 1) / pf.pfam_len
dom = {p: d.groupby("pfam_id").span.max().to_dict() for p, d in pf.groupby("protein_id")}
dl = pd.read_parquet(M + "BFD_run/tables/deeploc.parquet", columns=["protein_id", "has_signal_peptide"]).set_index("protein_id").has_signal_peptide.to_dict()
tp = pd.read_csv(M + "Analysis/annotation_complete/targetp_all_proteins.tsv.gz", sep="\t", usecols=["protein_id", "prediction"]).set_index("protein_id").prediction.to_dict()
eg = pd.read_parquet(M + "BFD_run/tables/eggnog.parquet", columns=["protein_id", "kegg_ko"]).set_index("protein_id").kegg_ko.to_dict()
ko = lambda p: frozenset(t.replace("ko:", "") for t in str(eg.get(p) or "").split(",") if t and t not in ("-", "None", "nan"))
sog = pd.read_csv(M + "Orthology/Refined_SOGs.tsv", sep="\t", index_col=0, dtype=str).fillna("")
p2sog = {x: sid for sid, r in sog.iterrows() for c in sog.columns for x in re.split(r"[,;] *", r[c]) if x}
rows = []
for s in S:
    for gene, ids in iso[s].items():
        r = ref.get(gene)
        if r is None or r not in ids: continue
        dr = dom.get(r, {})
        for a in ids:
            if a == r: continue
            da = dom.get(a, {})
            lost = sorted(set(dr) - set(da)); gained = sorted(set(da) - set(dr))
            trunc = sorted(d for d in set(dr) & set(da) if dr[d] >= TRUNC and da[d] < TRUNC)
            ext = sorted(d for d in set(dr) & set(da) if da[d] >= TRUNC and dr[d] < TRUNC)
            rows.append(dict(strain=s, gene=gene, ref=r, alt=a, ref_len=plen[r], alt_len=plen[a], len_ratio=round(plen[a] / plen[r], 3), SOG=p2sog.get(r, ""),
                             n_dom_ref=len(dr), n_dom_alt=len(da), lost=";".join(lost), gained=";".join(gained), truncated=";".join(trunc), restored=";".join(ext),
                             sp_deeploc_ref=bool(dl.get(r)), sp_deeploc_alt=bool(dl.get(a)), sp_targetp_ref=tp.get(r) == "SP", sp_targetp_alt=tp.get(a) == "SP",
                             ko_ref=",".join(sorted(ko(r))), ko_alt=",".join(sorted(ko(a)))))
d = pd.DataFrame(rows)
d["domain_change"] = (d.lost != "") | (d.gained != "") | (d.truncated != "") | (d.restored != "")
d["sp_change_deeploc"] = d.sp_deeploc_ref != d.sp_deeploc_alt; d["sp_change_targetp"] = d.sp_targetp_ref != d.sp_targetp_alt
d["ko_change"] = d.ko_ref != d.ko_alt
d.to_csv(O + "isoform_pairs.tsv.gz", sep="\t", index=False)
g = d.groupby("strain").agg(alt_isoform_pairs=("alt", "size"), genes=("gene", "nunique"), domain_change=("domain_change", "sum"), lost=("lost", lambda x: (x != "").sum()), gained=("gained", lambda x: (x != "").sum()),
                            truncated=("truncated", lambda x: (x != "").sum()), sp_change_deeploc=("sp_change_deeploc", "sum"), sp_change_targetp=("sp_change_targetp", "sum"), ko_change=("ko_change", "sum"), median_len_ratio=("len_ratio", "median"))
g["frac_pairs_domain_change"] = (g.domain_change / g.alt_isoform_pairs).round(3)
g = g.reindex(S); g.loc["A1163", "alt_isoform_pairs"] = 0; g.to_csv(O + "isoform_summary_per_strain.tsv", sep="\t"); print(g.to_string())
lc = collections.Counter(x for v in d.lost for x in v.split(";") if x); gc = collections.Counter(x for v in d.gained for x in v.split(";") if x)
dc = pd.DataFrame({"lost_in_alt": pd.Series(lc), "gained_in_alt": pd.Series(gc)}).fillna(0).astype(int).sort_values("lost_in_alt", ascending=False); dc.to_csv(O + "domain_loss_counts.tsv", sep="\t"); print(dc.head(15).to_string())
# conserved events: same domain lost (or gained) in alt isoforms of the same SOG in >= 2 strains
ev = collections.defaultdict(set)
for _, r in d[d.SOG != ""].iterrows():
    for kind, col in (("lost", "lost"), ("gained", "gained")):
        for x in r[col].split(";"):
            if x: ev[(r.SOG, kind, x)].add(r.strain)
cons = pd.DataFrame([(k[0], k[1], k[2], len(v), ",".join(sorted(v))) for k, v in ev.items() if len(v) >= 2], columns=["SOG", "event", "pfam", "n_strains", "strains"]).sort_values("n_strains", ascending=False)
m = pd.read_csv(M + "Analysis/master/master_SOG_table_union.tsv.gz", sep="\t", index_col=0, usecols=["SOG", "KO", "swissprot", "pangenome_class"])
cons = cons.join(m, on="SOG"); cons.to_csv(O + "sog_conserved_events.tsv", sep="\t", index=False)
print("alt-isoform pairs:", len(d), "| genes:", d.groupby(["strain", "gene"]).ngroups, "| with domain change:", int(d.domain_change.sum()), "| conserved SOG events (>=2 strains):", len(cons))
print(cons.head(15).to_string(index=False))
fig, ax = plt.subplots(1, 2, figsize=(12, 4.2)); x = np.arange(len(S)); gg = g.fillna(0)
ax[0].bar(x, gg.alt_isoform_pairs, color="#bbbbbb", label="alt isoform pairs"); ax[0].bar(x, gg.domain_change, color="#c0392b", label="with Pfam domain change")
ax[0].set_xticks(x); ax[0].set_xticklabels(S, rotation=60, ha="right", fontsize=7); ax[0].legend(fontsize=7); ax[0].set_title("Alternative isoforms vs reference isoform (A1163 has none)", fontsize=8)
top = dc.head(15)[::-1]; ax[1].barh(top.index, top.lost_in_alt, color="#c0392b", label="lost in alt"); ax[1].barh(top.index, -top.gained_in_alt, color="#2c7fb8", label="gained in alt"); ax[1].legend(fontsize=7)
ax[1].set_title("Pfam domains most often lost / gained in alternative isoforms", fontsize=8); ax[1].tick_params(labelsize=7); fig.tight_layout(); fig.savefig(O + "fig_isoform_domains.png", dpi=180)
