"""known_issues_v4 = v3 (analysis 29, unchanged rows) + chromosome ends with unsupported 31-mers that v3 does not touch."""
import csv,pysam
P="/path/to/KOREF/20_Projects/P1_TTAGGA_Resource/analyses"
F="/path/to/KOREF/Results/KOREF_Assembly/Final_Assembly/FinalASM.KOREF_S1.Trio_Specific.%s.Reordered.fasta"
rows=list(csv.DictReader(open(P+"/39_QV_Unsupported_Kmer_Location/results/terminal_tails_k31.tsv"),delimiter="\t"))
for h,x in(("hap1","P"),("hap2","M")):
    L=dict(zip(*(lambda f:(f.references,f.lengths))(pysam.FastaFile(F%h))))
    src=[l.rstrip("\n") for l in open(f"{P}/29_ErrorContext_Recompute/results/tables/known_issues_v3.{h}.bed")]
    hd,body=src[0],[l.split("\t") for l in src[1:]]; n=0; bp=0
    for r in rows:
        if r["haplotype"]!=h or int(r["overlap_known_issues_v3_bp"]): continue
        m=int(r["innermost_unsupported_bp_from_end"]); c=r["chrom"]; n+=1; bp+=m
        a,b=(0,m) if r["end"]=="start" else (L[c]-m,L[c])
        body.append([c,str(a),str(b),"terminal_low_read_support",".",".",f"KI_{x}_TE{n:02d}"]+["."]*(len(hd.split("\t"))-7))
    o=list(dict.fromkeys(l.split("\t")[0] for l in src[1:])); key=lambda c:(int(c[3:]) if c[3:].isdigit() else {"X":23,"Y":24}.get(c[3:],99))
    body.sort(key=lambda r:(key(r[0]),int(r[1]),int(r[2])))
    assert len(body)==len(src)-1+n
    open(f"{P}/39_QV_Unsupported_Kmer_Location/results/known_issues_v4.{h}.bed","w").write("\n".join([hd]+["\t".join(r) for r in body])+"\n")
    print(h,"v3 rows",len(src)-1,"added",n,"bp",bp)
