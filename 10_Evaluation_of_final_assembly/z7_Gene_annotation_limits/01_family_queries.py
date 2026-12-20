#!/usr/bin/env python3
"""Query sequences for the copy count of four gene families that recur among the unknown-likely-coding gene models (Figure 21E shows REXO1L).
GRCh38 primary assembly, GENCODE v49, Ensembl_canonical transcript of every gene of the family:
  POTE, NPIPA, NPIPB : coding sequence (CDS) of the protein-coding genes
  REXO1L             : exons of the processed pseudogenes (no CDS)
Output: work/family_queries.fa (header: family|gene|transcript), work/family_genes.tsv (genes per family in GENCODE)
"""
import gzip, re, collections, subprocess
from pathlib import Path
A = Path(__file__).resolve().parent.parent; W = A / "work"; R = A.parents[3]
G = R / "Resources/ReferenceGenome/GRCh38/GENCODE_v49"; GFF = G / "gencode.v49.primary_assembly.annotation.gff3.gz"; FA = G / "GRCh38.primary_assembly.genome.fa"
FAM = {"POTE": re.compile(r"^POTE[A-Z]\d*$"), "NPIPA": re.compile(r"^NPIPA\d+$"), "NPIPB": re.compile(r"^NPIPB\d+$"), "REXO1L": re.compile(r"^REXO1L\d+P$")}
att = lambda s: dict(x.split("=", 1) for x in s.strip().split(";") if "=" in x)
genes, tx, parts = {}, {}, collections.defaultdict(list)
for l in gzip.open(GFF, "rt"):
    if l[0] == "#": continue
    f = l.rstrip("\n").split("\t"); a = att(f[8])
    if f[2] == "gene":
        n = a.get("gene_name", ""); fam = next((k for k, r in FAM.items() if r.match(n)), None)
        if fam: genes[a["ID"]] = (fam, n, a["gene_type"])
    elif f[2] == "transcript" and a.get("Parent") in genes and "Ensembl_canonical" in a.get("tag", ""):
        fam, n, gt = genes[a["Parent"]]
        if (fam == "REXO1L") or gt == "protein_coding": tx[a["ID"]] = (fam, n, f[6])
    elif f[2] in ("CDS", "exon") and a.get("Parent") in tx:
        fam = tx[a["Parent"]][0]
        if (fam == "REXO1L" and f[2] == "exon") or (fam != "REXO1L" and f[2] == "CDS"): parts[a["Parent"]].append((f[0], int(f[3]), int(f[4])))
(W / "family_genes.tsv").write_text("family\tgene\tgene_type\n" + "".join(f"{v[0]}\t{v[1]}\t{v[2]}\n" for v in sorted(genes.values())))
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan"); out = []
for t, (fam, n, st) in sorted(tx.items(), key=lambda x: (x[1][0], x[1][1])):
    iv = sorted(parts[t], key=lambda x: x[1]); s = ""
    for c, a, b in iv: s += subprocess.run(["/path/to/conda/envs/ribotin/bin/samtools", "faidx", str(FA), f"{c}:{a}-{b}"], capture_output=True, text=True, check=True).stdout.split("\n", 1)[1].replace("\n", "")
    if st == "-": s = s[::-1].translate(COMP)
    out.append(f">{fam}|{n}|{t}\n{s.upper()}\n")
(W / "family_queries.fa").write_text("".join(out)); print(len(out), "queries", collections.Counter(v[0] for v in tx.values()))
