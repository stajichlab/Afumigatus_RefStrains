#!/usr/bin/env python3
"""Convert an NCBI-style GenBank file (gene/mRNA/CDS/tRNA, no IDs linking mRNA to CDS) to GFF3.

The GenBank file has no ID that links a CDS to its mRNA. This script pairs them by exon
structure: a CDS belongs to the mRNA whose introns match the CDS introns inside the CDS span.
Each transcript is then named by matching the spliced CDS sequence to a cds FASTA
(headers: >LOCUS-Tn LOCUS ...), so IDs equal the IDs in pep/ and cds/.

Output follows the NCBI GFF3 layout used for the other strains:
  gene ID=gene-LT; mRNA ID=rna-LT-Tn; exon ID=exon-LT-Tn-k; CDS ID=cds-LT-Tn Name=LT-Tn.
Transcripts of a gene are written in Tn order.

Usage: /usr/bin/python3.12 -I gbk_to_gff3.py IN.gbk[.gz] GENOME.fa CDS.fa OUT.gff3
Exit code 1 if any CDS cannot be paired or named.
"""
import sys, gzip, itertools, collections, re

def opener(p):
    return gzip.open(p, "rt") if p.endswith(".gz") else open(p)

COMP = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")
def revcomp(s): return s.translate(COMP)[::-1]

def read_fasta(p):
    d, k, buf = {}, None, []
    with opener(p) as f:
        for l in f:
            if l[0] == ">":
                if k: d[k] = "".join(buf)
                k = l[1:].split()[0]; buf = []
            else: buf.append(l.strip())
    if k: d[k] = "".join(buf)
    return d

def parse_loc(s):
    s = s.replace(" ", "").replace("\n", "")
    strand = 1
    if s.startswith("complement("): strand = -1; s = s[len("complement("):-1]
    if s.startswith(("join(", "order(")): s = s[s.index("(") + 1:-1]
    segs = []
    for p in s.split(","):
        p = p.replace("<", "").replace(">", "")
        a, _, b = p.partition("..")
        segs.append((int(a), int(b or a)))
    return strand, sorted(segs)

def parse_gbk(p):
    feats = []  # (contig, key, strand, segs, quals)
    contig = None; cur = None
    def flush():
        if cur:
            key, loc, quals = cur
            if key in ("gene", "mRNA", "CDS", "tRNA"):
                strand, segs = parse_loc(loc)
                feats.append((contig, key, strand, segs, quals))
    with opener(p) as f:
        infeat = False
        for l in f:
            if l.startswith("LOCUS"):
                flush(); cur = None; contig = l.split()[1]; infeat = False
            elif l.startswith("FEATURES"): infeat = True
            elif l.startswith("ORIGIN"): flush(); cur = None; infeat = False
            elif infeat:
                if l[5] != " ":
                    flush(); key = l[5:21].strip(); cur = [key, l[21:].strip(), {}]; lastq = None
                elif cur is not None:
                    t = l[21:].rstrip("\n")
                    if t.startswith("/"):
                        k, _, v = t[1:].partition("="); cur[2][k] = v.strip('"'); lastq = k
                    elif lastq is None: cur[1] += t.strip()
                    else: cur[2][lastq] += " " + t.strip().strip('"')
    return feats

def tx_seq(genome, contig, strand, segs, codon_start=1):
    s = "".join(genome[contig][a - 1:b] for a, b in segs)
    if strand == -1: s = revcomp(s)
    return s[codon_start - 1:] if codon_start > 1 else s

def introns(segs): return {(segs[i][1], segs[i + 1][0]) for i in range(len(segs) - 1)}

def compatible(m_segs, c_segs):
    cs, ce = c_segs[0][0], c_segs[-1][1]
    if not (any(a <= cs <= b for a, b in m_segs) and any(a <= ce <= b for a, b in m_segs)): return False
    mi = {i for i in introns(m_segs) if cs <= i[0] and i[1] <= ce}
    return mi == introns(c_segs)

def main(gbk, genome_fa, cds_fa, out):
    genome = read_fasta(genome_fa); cds_by_seq = collections.defaultdict(list)
    for k, v in read_fasta(cds_fa).items(): cds_by_seq[v.upper()].append(k)
    for v in cds_by_seq.values(): v.sort(key=lambda x: int(x.rsplit("-T", 1)[1]))
    genes = collections.OrderedDict(); problems = []
    for contig, key, strand, segs, q in parse_gbk(gbk):
        lt = q.get("locus_tag")
        if not lt: continue
        g = genes.setdefault(lt, {"contig": contig, "strand": strand, "gene": None, "mRNA": [], "CDS": [], "tRNA": []})
        if key == "gene": g["gene"] = (segs[0][0], segs[-1][1])
        else: g[key].append((segs, q))
    blocks = collections.OrderedDict(); n_cds = n_named = 0
    for lt, g in genes.items():
        c, st = g["contig"], g["strand"]; gs, ge = g["gene"]; gl = blocks.setdefault(lt, [])
        gl.append((c, gs, 0, f"{c}\tNCBI\tgene\t{gs}\t{ge}\t.\t{'+' if st == 1 else '-'}\t.\tID=gene-{lt};Name={lt};locus_tag={lt}\n"))
        sign = "+" if st == 1 else "-"
        for k, (segs, q) in enumerate(g["tRNA"]):
            rid = f"rna-{lt}" + (f"-{k + 1}" if k else "")
            prod = q.get("product", "tRNA").replace(";", "%3B")
            gl.append((c, segs[0][0], 1, f"{c}\tNCBI\ttRNA\t{segs[0][0]}\t{segs[-1][1]}\t.\t{sign}\t.\tID={rid};Parent=gene-{lt};locus_tag={lt};product={prod}\n"))
            for j, (a, b) in enumerate(segs): gl.append((c, a, 2, f"{c}\tNCBI\texon\t{a}\t{b}\t.\t{sign}\t.\tID=exon-{rid[4:]}-{j + 1};Parent={rid}\n"))
        mr, cd = g["mRNA"], g["CDS"]
        if not cd: continue
        n_cds += len(cd)
        if not mr: mr = [(c_[0], c_[1]) for c_ in cd]            # CDS-only locus: use CDS as mRNA
        # pair CDS -> mRNA (each mRNA used once)
        pairing = None
        if len(mr) >= len(cd):
            for perm in itertools.permutations(range(len(mr)), len(cd)):
                if all(compatible(mr[perm[i]][0], cd[i][0]) for i in range(len(cd))): pairing = perm; break
        if pairing is None:
            problems.append(f"{lt}: no exon-compatible pairing of {len(cd)} CDS with {len(mr)} mRNA"); continue
        used = set()
        for i, (csegs, cq) in enumerate(cd):
            seq = tx_seq(genome, c, st, csegs, int(cq.get("codon_start", 1))).upper()
            ids = [x for x in cds_by_seq.get(seq, []) + cds_by_seq.get(seq + "TAA", []) + cds_by_seq.get(seq[:-3], []) if x.rsplit("-T", 1)[0] == lt and x not in used]
            if not ids:
                problems.append(f"{lt}: CDS {csegs[0][0]}..{csegs[-1][1]} matches no sequence in {cds_fa}"); continue
            tid = ids[0]; used.add(tid); n_named += 1
            msegs, mq = mr[pairing[i]]
            prod = (cq.get("product") or mq.get("product", "")).replace(";", "%3B")
            gl.append((c, msegs[0][0], 1, f"{c}\tNCBI\tmRNA\t{msegs[0][0]}\t{msegs[-1][1]}\t.\t{sign}\t.\tID=rna-{tid};Parent=gene-{lt};locus_tag={lt};product={prod}\n"))
            order = msegs if st == 1 else msegs[::-1]
            for j, (a, b) in enumerate(msegs): gl.append((c, a, 2, f"{c}\tNCBI\texon\t{a}\t{b}\t.\t{sign}\t.\tID=exon-{tid}-{j + 1};Parent=rna-{tid}\n"))
            cum = -(int(cq.get("codon_start", 1)) - 1)   # partial CDS: first phase = codon_start-1
            for a, b in (csegs if st == 1 else csegs[::-1]):
                ph = (3 - cum % 3) % 3; cum += b - a + 1
                gl.append((c, a, 3, f"{c}\tNCBI\tCDS\t{a}\t{b}\t.\t{sign}\t{ph}\tID=cds-{tid};Parent=rna-{tid};Name={tid};protein_id={tid};product={prod}\n"))
    def tn(l):
        m = re.search(r"-T(\d+)", l[3]); return int(m.group(1)) if m else 0
    with open(out, "w") as o:
        o.write("##gff-version 3\n")
        for gid, bl in sorted(blocks.items(), key=lambda kv: (kv[1][0][0], kv[1][0][1])):
            gene_l = [l for l in bl if l[2] == 0]; rest = [l for l in bl if l[2] != 0]
            rest.sort(key=lambda l: (tn(l), l[2], l[1]))
            for l in gene_l + rest: o.write(l[3])
    print(f"genes={len(genes)} CDS={n_cds} named={n_named} problems={len(problems)}", file=sys.stderr)
    for p in problems[:20]: print("PROBLEM", p, file=sys.stderr)
    return 1 if problems else 0

if __name__ == "__main__":
    sys.exit(main(*sys.argv[1:5]))
