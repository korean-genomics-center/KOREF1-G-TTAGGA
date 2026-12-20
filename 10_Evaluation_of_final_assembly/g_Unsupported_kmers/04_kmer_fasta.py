import pysam
F="/path/to/KOREF/Results/KOREF_Assembly/Final_Assembly/FinalASM.KOREF_S1.Trio_Specific.%s.Reordered.fasta"
A="/path/to/KOREF/20_Projects/P1_TTAGGA_Resource/analyses/28_QV_RawReads_k21_k31/work/qv/k31"
o=open("q.fa","w")
for h in("hap1","hap2"):
    fa=pysam.FastaFile(F%h);i=0
    for l in open(f"{A}/final_merqury/hybrid_gt1/final.{h}_only.bed"):
        c,s,e=l.split()[:3];s=int(s);e=int(e);d=min(s,fa.get_reference_length(c)-e)
        o.write(f">{h}|{c}|{s}|{d}\n{fa.fetch(c,s,e).upper()}\n")
