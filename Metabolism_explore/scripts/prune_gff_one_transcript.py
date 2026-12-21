#!/usr/bin/env python3
"""Keep one transcript per gene in a funannotate-style GFF3 (gene > mRNA > exon/CDS).

Chosen transcript: longest summed CDS length. Ties go to the first transcript in the file.
Used for antiSMASH only: it stops when two CDS features share a location.
Features that are not mRNA or children of mRNA (gene, tRNA, ...) pass through unchanged.
Reads plain or .gz input. Run: /usr/bin/python3.12 -I prune_gff_one_transcript.py IN OUT
"""
import sys, gzip, collections

def opener(p, mode="rt"):
    return gzip.open(p, mode) if p.endswith(".gz") else open(p, mode)

def attrs(s):
    return dict(kv.split("=", 1) for kv in s.split(";") if "=" in kv)

def main(src, dst):
    gene_of, order, cdslen = {}, collections.defaultdict(list), collections.Counter()
    with opener(src) as f:
        for l in f:
            if l[0] == "#": continue
            c = l.rstrip("\n").split("\t")
            if len(c) < 9: continue
            a = attrs(c[8])
            if c[2] == "mRNA":
                gene_of[a["ID"]] = a["Parent"]; order[a["Parent"]].append(a["ID"])
            elif c[2] == "CDS":
                for p in a["Parent"].split(","): cdslen[p] += int(c[4]) - int(c[3]) + 1
    keep = {}
    for g, ms in order.items():
        keep[g] = max(ms, key=lambda m: (cdslen[m], -ms.index(m)))   # longest CDS; ties -> first
    drop = {m for g, ms in order.items() for m in ms if m != keep[g]}
    n_in = n_out = 0
    with opener(src) as f, opener(dst, "wt") as o:
        for l in f:
            if l[0] == "#": o.write(l); continue
            c = l.rstrip("\n").split("\t")
            if len(c) < 9: o.write(l); continue
            a = attrs(c[8])
            if c[2] == "mRNA":
                n_in += 1
                if a["ID"] in drop: continue
                n_out += 1
            elif any(p in drop for p in a.get("Parent", "").split(",")): continue
            o.write(l)
    print(f"{src}: genes={len(order)} mRNA in={n_in} out={n_out} dropped={len(drop)}", file=sys.stderr)

if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
