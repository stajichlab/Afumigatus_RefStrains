#!/usr/bin/env python3
"""Build the BFD pipeline input tree (BFD_run/) from Metabolism_explore/{pep,cds,gff,dna}.

- samples.csv   one row per strain (schema of Fungi_BFD/samples.csv)
- input/pep,cds,dna  symlinks named {Species_Strain}.{proteins.fa,cds-transcripts.fa,scaffolds.fa}
- input/gff3    funannotate-style GFF3 derived from the NCBI GFF3 (gene ID=LT, mRNA ID=LT-Tn,
                CDS ID=LT-Tn.cds) so that mRNA IDs equal the protein IDs in pep/ (needed by dbCAN CGC).
Transcript numbering follows the order of first CDS appearance per locus, the same rule used
to name pep/ and cds/ records.
Run: /usr/bin/python3.12 -I make_bfd_inputs.py [STRAIN ...]   (with names: rebuild those strains only)
"""
import csv, os, re
ROOT = "/bigdata/stajichlab/shared/projects/Afumigatus_RefStrains"
M = ROOT + "/Metabolism_explore"; RUN = M + "/BFD_run"
tax = "dikarya,Ascomycota,Pezizomycotina,Eurotiomycetes,Eurotiomycetidae,Eurotiales,Aspergillaceae,Aspergillus,Aspergillus fumigatus"
asm = {r["strain"]: r for r in csv.DictReader(open(ROOT + "/reports/table_assemblies_by_strain.csv"))}
import sys
ONLY = sys.argv[1:]   # optional: strain names; rebuild only these and leave samples.csv alone
strains = sorted(f.split(".")[0] for f in os.listdir(M + "/pep"))
if ONLY: strains = [x for x in strains if x in ONLY]
def attrs(c): return dict(kv.split("=", 1) for kv in c.split(";") if "=" in kv)
def first_prefix(strain):
    with open(f"{M}/pep/{strain}.proteins.fa") as f: return f.readline()[1:].split()[1].rsplit("_", 1)[0]
for d in ("pep", "cds", "gff3", "dna"): os.makedirs(f"{RUN}/input/{d}", exist_ok=True)
rows = []
for s in strains:
    if s == "A1163": asmid, taxid, bp = "GCA_000150145.1_ASM15014v1", "451804", "PRJNA18733"
    elif s in asm and asm[s]["GCA"].startswith("GCA_"): asmid, taxid, bp = f'{asm[s]["GCA"]}_{asm[s]["ncbi_assembly_name"]}', "746128", asm[s]["BioProject"]
    else: asmid, taxid, bp = f"UCR_Afum_{s}_1.0", "746128", asm[s]["BioProject"]
    lt = first_prefix(s)
    rows.append([asmid, f"Aspergillus fumigatus {s}", s, bp, taxid] + tax.split(",")[:1] + tax.split(",")[1:] + ["1", lt])
    tag = f"Aspergillus_fumigatus_{s}"
    for src, dst in ((f"pep/{s}.proteins.fa", f"pep/{tag}.proteins.fa"), (f"cds/{s}.cds-transcripts.fa", f"cds/{tag}.cds-transcripts.fa"), (f"dna/{s}.genome.fa", f"dna/{tag}.scaffolds.fa")):
        p = f"{RUN}/input/{dst}"
        if os.path.lexists(p): os.remove(p)
        os.symlink(f"{M}/{src}", p)
    # GFF -> funannotate style
    gene_lt, rna_gene, rna_prod, order, exons, cdsrows = {}, {}, {}, [], {}, {}
    gene_rec = {}; rna_rec = {}
    for l in open(f"{M}/gff/{s}.gff3"):
        if l.startswith("#"): continue
        f = l.rstrip("\n").split("\t")
        if len(f) < 9: continue
        a = attrs(f[8])
        if f[2] == "gene": gene_lt[a["ID"]] = a.get("locus_tag", a.get("Name")); gene_rec[a["ID"]] = f
        elif f[2] == "mRNA": rna_gene[a["ID"]] = a["Parent"]; rna_prod[a["ID"]] = a.get("product", ""); rna_rec[a["ID"]] = f
        elif f[2] == "exon": exons.setdefault(a["Parent"], []).append(f)
        elif f[2] == "CDS":
            pid = a.get("Name") or a["ID"].replace("cds-", "")
            if pid not in cdsrows: cdsrows[pid] = (a["Parent"], []); order.append(pid)
            cdsrows[pid][1].append(f)
    cnt = {}; out = []; seen_gene = set()
    for pid in order:
        par, cf = cdsrows[pid]; g = rna_gene.get(par, par); lt_ = gene_lt.get(g)
        if not lt_: continue
        cnt[lt_] = cnt.get(lt_, 0) + 1; t = f"{lt_}-T{cnt[lt_]}"
        gf = gene_rec[g]; rf = rna_rec.get(par, gf); prod = rna_prod.get(par, "").replace(";", "%3B")
        if g not in seen_gene:
            seen_gene.add(g); out.append((gf[0], int(gf[3]), 0, f"{gf[0]}\tNCBI\tgene\t{gf[3]}\t{gf[4]}\t.\t{gf[6]}\t.\tID={lt_};Name={lt_};locus_tag={lt_}\n"))
        out.append((rf[0], int(rf[3]), 1, f"{rf[0]}\tNCBI\tmRNA\t{rf[3]}\t{rf[4]}\t.\t{rf[6]}\t.\tID={t};Parent={lt_};product={prod}\n"))
        for k, e in enumerate(sorted(exons.get(par, cf), key=lambda x: int(x[3]))):
            out.append((e[0], int(e[3]), 2, f"{e[0]}\tNCBI\texon\t{e[3]}\t{e[4]}\t.\t{e[6]}\t.\tID={t}.exon{k+1};Parent={t}\n"))
        for c in cf: out.append((c[0], int(c[3]), 3, f"{c[0]}\tNCBI\tCDS\t{c[3]}\t{c[4]}\t.\t{c[6]}\t{c[7]}\tID={t}.cds;Parent={t}\n"))
    out.sort(key=lambda x: (x[0], x[1], x[2]))
    with open(f"{RUN}/input/gff3/{tag}.gff3", "w") as o:
        o.write("##gff-version 3\n"); o.writelines(x[3] for x in out)
    print(s, "mRNA", sum(cnt.values()), "loci", len(cnt))
if ONLY: raise SystemExit(0)
hdr = "ASMID,SPECIES_IN,STRAIN,BIOPROJECT,NCBI_TAXONID,BUSCO_LINEAGE,PHYLUM,SUBPHYLUM,CLASS,SUBCLASS,ORDER,FAMILY,GENUS,SPECIES,TRANSL_TABLE,LOCUSTAG".split(",")
with open(f"{RUN}/samples.csv", "w", newline="") as f:
    w = csv.writer(f); w.writerow(hdr)
    for r in rows:
        # row = asmid,species_in,strain,bp,taxid,lineage,phylum,subphylum,class,subclass,order,family,genus,species,tt,lt
        w.writerow([r[0], "Aspergillus fumigatus", r[2], r[3], r[4]] + r[5:15] + [r[15]])
