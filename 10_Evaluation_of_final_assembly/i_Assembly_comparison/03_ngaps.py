"""N runs, total length and sequence count of the assemblies shown in Figure 8C (same files as build_assembly_sizes.py)."""
import re, sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
B = Path("/path/to/KOREF"); G = B / "Resources/ReferenceGenome"
F = B / "Results/KOREF_Assembly/Final_Assembly"
FA = {"KOREF1 pat": F/"FinalASM.KOREF_S1.Trio_Specific.hap1.Reordered.fasta", "KOREF1 mat": F/"FinalASM.KOREF_S1.Trio_Specific.hap2.Reordered.fasta",
      "CN1 pat": G/"CN1/CN1_pat.v1.0.1.fasta", "CN1 mat": G/"CN1/CN1_mat.v1.0.1.fasta",
      "YAO pat": G/"T2T_YAO/T2T_Yao_pat_v2.0.fasta", "YAO mat": G/"T2T_YAO/T2T_Yao_mat_v2.0.fasta",
      "I002C pat": G/"I002C/I002C_Paternal_v0.7.fasta", "I002C mat": G/"I002C/I002C_Maternal_v0.7.fasta",
      "HG002 pat": G/"HG002/GCA_018852605.3_hg002v1.1.pat_genomic.fna", "HG002 mat": G/"HG002/GCA_018852615.3_hg002v1.1.mat_genomic.fna",
      "CHM13": G/"CHM13/chm13v2.0.fa"}
def count(kv):
    k, p = kv; n = runs = nb = tot = 0; det = []
    name, buf = None, []
    def flush():
        nonlocal n, runs, nb, tot
        if name is None: return
        s = b"".join(buf); tot += len(s); n += 1
        for m in re.finditer(rb"[Nn]+", s): runs += 1; nb += m.end()-m.start(); det.append(f"{name}:{m.start()}-{m.end()}")
    with open(p, "rb") as f:
        for l in f:
            if l[:1] == b">": flush(); name = l[1:].split()[0].decode(); buf = []
            else: buf.append(l.strip())
    flush()
    return k, p.name, n, tot, runs, nb, ";".join(det[:40])
if __name__ == "__main__":
    out = Path(__file__).resolve().parent.parent / "results/ngaps.tsv"
    with ProcessPoolExecutor(11) as ex, open(out, "w") as o:
        print("assembly\tfasta\tn_seqs\ttotal_bp\tN_runs\tN_bp\tlocations(first 40)", file=o)
        for r in ex.map(count, FA.items()): print(*r, sep="\t", file=o)
    print(open(out).read())
