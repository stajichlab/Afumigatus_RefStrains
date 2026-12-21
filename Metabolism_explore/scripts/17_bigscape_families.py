#!/usr/bin/env python3
"""BiG-SCAPE 2.0 gene cluster families (GCFs) per strain, and comparison with the shared-SOG families (script 10).
Inputs: Analysis/bgc/bigscape/output_files/*_c0.3|c0.5/*/*_clustering_*.tsv, record_annotations.tsv; Analysis/bgc/regions_with_family.tsv.
Outputs Analysis/bgc/: bigscape_gcf_presence_c{0.3,0.5}.tsv (GCF x strain region count), bigscape_gcf_summary_c*.tsv, bigscape_vs_sog_families.tsv, fig_bigscape_gcf_matrix.png."""
import glob, re, os
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
M = "/bigdata/stajichlab/shared/projects/Afumigatus_RefStrains/Metabolism_explore/"; B = M + "Analysis/bgc/"
S = sorted(os.path.basename(p) for p in glob.glob(B + "antismash_regions/*") if os.path.isdir(p) and os.path.basename(p) != "logs")
reg = pd.read_csv(B + "regions_with_family.tsv", sep="\t")
sm = pd.read_parquet(M + "BFD_run/tables/samples.parquet"); lt2s = dict(zip(sm.LOCUSTAG, sm.STRAIN)); reg["strain"] = reg.genome.map(lt2s)
reg["key"] = reg.strain + "__" + reg.record + ".region" + reg.region.astype(int).map("{:03d}".format)
for cut in ["0.3", "0.5"]:
    fs = glob.glob(B + f"bigscape/output_files/*_c{cut}/*/*_clustering_c{cut}.tsv"); d = pd.concat([pd.read_csv(f, sep="\t") for f in fs])
    ann = pd.read_csv(glob.glob(B + f"bigscape/output_files/*_c{cut}/record_annotations.tsv")[0], sep="\t")
    d = d.merge(ann[["GBK", "Class", "Category"]], on="GBK", how="left"); d["strain"] = d.GBK.str.split("__").str[0]
    pres = d.pivot_table(index="Family", columns="strain", values="GBK", aggfunc="count", fill_value=0).reindex(columns=S, fill_value=0)
    cl = d.groupby("Family").Class.agg(lambda x: ";".join(sorted(set(x.dropna()))))
    sm_ = pd.DataFrame({"classes": cl, "n_strains": (pres > 0).sum(axis=1), "n_regions": pres.sum(axis=1)}).join(pres).sort_values(["n_strains", "n_regions"])
    pres.to_csv(B + f"bigscape_gcf_presence_c{cut}.tsv", sep="\t"); sm_.to_csv(B + f"bigscape_gcf_summary_c{cut}.tsv", sep="\t")
    print(f"c{cut}: regions {len(d)}, GCFs {len(sm_)}, in all 16 strains {int((sm_.n_strains == 16).sum())}, variable {int((sm_.n_strains < 16).sum())}, singletons-strain {int((sm_.n_strains == 1).sum())}")
    if cut == "0.3":
        v = sm_[sm_.n_strains < 16]; print(v.head(25).to_string(max_colwidth=30))
        fig, ax = plt.subplots(figsize=(9, 0.26 * len(v) + 2)); ax.imshow((v[S].values > 0).astype(int), aspect="auto", cmap="Blues", vmin=0, vmax=1.4)
        ax.set_xticks(range(len(S))); ax.set_xticklabels(S, rotation=90, fontsize=8); ax.set_yticks(range(len(v))); ax.set_yticklabels([f"{i} {c[:28]}" for i, c in zip(v.index, v.classes)], fontsize=6.5)
        ax.set_title("Variable BiG-SCAPE GCFs (cutoff 0.3; dark = region present)", fontsize=9); fig.savefig(B + "fig_bigscape_gcf_matrix.png", dpi=200, bbox_inches="tight")
        m = reg[["key", "family"]].merge(d[["GBK", "Family"]].assign(key=lambda x: x.GBK), on="key", how="inner")
        ct = pd.crosstab(m.family, m.Family); print("regions matched between methods:", len(m), "of", len(reg))
        best = pd.DataFrame({"sog_family": ct.index, "n_regions": ct.sum(axis=1).values, "bigscape_families": [ct.columns[ct.loc[i] > 0].tolist() for i in ct.index]})
        best["n_bigscape_families"] = best.bigscape_families.map(len); best.to_csv(B + "bigscape_vs_sog_families.tsv", sep="\t", index=False)
        print("SOG families split across >1 BiG-SCAPE family:", int((best.n_bigscape_families > 1).sum()), "of", len(best))
