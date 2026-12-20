#!/usr/bin/env python3
"""Supplementary Table 5a (intervals), Supplementary Table 5b (protein-coding genes) and Table 10 (overlap with genome features) from results/ -> results/Supplementary_Table_9{a,b,c}.tsv + notes"""
import csv, collections
from pathlib import Path
O = Path(__file__).resolve().parent.parent; R = O / "results"
rd = lambda p: list(csv.DictReader(open(p), delimiter="\t")); HN = {"1": "Paternal", "2": "Maternal"}
base = {p: float(open(O / f"work/{p}.baseline").read()) for p in ("hifi", "ont")}
D = collections.defaultdict(lambda: collections.defaultdict(lambda: [0, 0]))
for r in rd(R / "interval_depth.tsv"): d = D[r["locus_id"]][r["platform"]]; d[0] += float(r["mean_depth"]) * int(r["bp"]); d[1] += int(r["bp"])
dep = lambda i, p: f"{D[i][p][0]/D[i][p][1]/base[p]:.2f}"
LP = {r["locus_id"]: r for r in rd(R / "locus_platform_support.tsv")}; G = rd(R / "protein_coding_genes_in_track.tsv")
for g in G: g["gene"] = g["gene_id"] if g["gene"] == "None" else g["gene"]      # genes without a name are listed by their ID
ISS = {"low_confidence_placement": "low-confidence interval", "terminal_low_read_support": "chromosome end without k-mer support", "low_kmer_support": "interior sequence without k-mer support"}
EV = {"k-mer": "31-mers", "read_placement": "uniquely placed reads"}; PS = {"HiFi+ONT": "HiFi and ONT", "HiFi": "HiFi only", "ONT": "ONT only", "CRAQ_only": "merged reads only", ".": "NA"}
a = []
for h in "12":
    L = collections.OrderedDict()
    for l in open(R / f"known_issues_v5.base_level.hap{h}.bed"):
        if l[0] == "#": continue
        c, s, e, iss, i, ev, cl, ps = l.rstrip("\n").split("\t"); x = L.setdefault(i, [c, int(s), int(e), iss, ev, cl, ps, 0]); x[1] = min(x[1], int(s)); x[2] = max(x[2], int(e)); x[7] += int(e) - int(s)
    for i, (c, s, e, iss, ev, cl, ps, n) in L.items():
        genes = sorted({g["gene"] for g in G if g["hap"] == h and i in g["loci"].split(";")})
        a.append([i, HN[h], c, s, e, ISS.get(iss, iss.replace(",", ", ").replace("_", " ")), EV.get(ev, ev.replace(",", ", ")), {"unique": "unique sequence", ".": "NA", "SD": "segmental duplication"}.get(cl, cl), PS[ps], n, LP[i]["both_bp"] if i in LP else "NA", dep(i, "hifi"), dep(i, "ont"), ", ".join(genes) or "none"])
def w(k, hd, X, notes):
    with open(R / f"Supplementary_Table_9{k}.tsv", "w") as f: f.write("\t".join(hd) + "\n"); [f.write("\t".join(map(str, r)) + "\n") for r in X]
    (R / f"Supplementary_Table_9{k}_notes.txt").write_text("\n".join(notes) + "\n")
w("a", ["ID", "Haplotype", "Chromosome", "Start", "End", "Issue", "Evidence", "Sequence class", "Platform support", "Flagged bases (bp)", "Flagged by both HiFi and ONT (bp)", "HiFi depth (× genome median)", "ONT depth (× genome median)", "Protein-coding genes with affected CDS"], a, [
  "Coordinates are 0-based and half-open. Start and End give the first and last flagged base; flagged bases can be discontinuous within a row. The base-level track is released as a BED file.",
  "Rows with two or more tools under Evidence are the 157 loci called by at least two of Flagger, GCI, CRAQ, and NucFlag. The other rows are low-confidence intervals, which partly overlap these loci, and sequence whose 31-mers lack read support.",
  "Depth is the mean over the flagged bases (primary alignments, any mapping quality) divided by the genome median (HiFi 44.1×, ONT 119.4× per haplotype). GCI intervals lack support from both platforms and count as both. CRAQ uses merged HiFi, ONT, and Illumina alignments and is not assigned to a platform. NA, not applicable."])
MR = {"1": "yes", "0": "no"}; b = []
for g in G:
    l = [x for x in g["loci"].split(";") if x]; i = l[0]
    b.append([g["gene"], HN[g["hap"]], g["chrom"], g["cds_start"], g["cds_end"], g["cds_bp"], g["cds_bp_in_track"], f"{100*int(g['cds_bp_in_track'])/int(g['cds_bp']):.1f}", g["cds_bp_called_by_both_platforms"], ", ".join(l), PS[LP[i]["platforms"]] if i in LP else "NA", dep(i, "hifi"), dep(i, "ont"), MR[g["medically_relevant"]]])
w("b", ["Gene", "Haplotype", "Chromosome", "CDS start", "CDS end", "CDS length (bp)", "CDS inside the track (bp)", "CDS inside the track (%)", "CDS flagged by both HiFi and ONT (bp)", "Track ID", "Platform support of the locus", "HiFi depth of the locus (× genome median)", "ONT depth of the locus (× genome median)", "Medically relevant gene"], b, [
  "All protein-coding genes with at least one coding base inside the known-issues track. CDS is the union of all annotated transcripts. KOREF1_ASM_G0025050 has no gene name; it lies at the POTEB3 locus.",
  "Medically relevant genes are the 5,026 genes compiled by the Genome in a Bottle Consortium (Wagner et al., Nat. Biotechnol. 40, 672–680, 2022)."])
ov = rd(R / "overview.tsv"); NM = {"loc:acrocentric short arm": ("Location", "Acrocentric short arms"), "loc:centromeric region": ("Location", "Centromeric regions"), "loc:chromosome ends (100 kb)": ("Location", "Chromosome ends (100 kb)"), "loc:arms": ("Location", "Chromosome arms"),
  "class:satellite": ("Sequence class", "Satellite"), "class:rDNA": ("Sequence class", "rDNA"), "class:SD": ("Sequence class", "Segmental duplication"), "class:telomere": ("Sequence class", "Telomere"), "class:unique": ("Sequence class", "Unique sequence"),
  "func:CDS (protein-coding genes)": ("Functional element", "Protein-coding CDS"), "func:UTR": ("Functional element", "UTR"), "func:exon": ("Functional element", "Exon (all genes)"), "func:gene body": ("Functional element", "Gene body (all genes)"), "func:CpG island": ("Functional element", "CpG island"),
  "func:cCRE (all)": ("Functional element", "cCRE (all classes)"), "func:promoter (PLS)": ("Functional element", "cCRE, promoter (PLS)"), "func:proximal enhancer (pELS)": ("Functional element", "cCRE, proximal enhancer (pELS)"), "func:distal enhancer (dELS)": ("Functional element", "cCRE, distal enhancer (dELS)"), "func:CTCF (CA-CTCF)": ("Functional element", "cCRE, CTCF (CA-CTCF)")}
V = {r["feature"]: r for r in ov}
w("c", ["Group", "Feature", "Bases in the assembly", "Bases in the track", "Share of the track (%)", "Share of the feature inside the track (%)", "Ratio to the whole assembly"], [[*n, V[k]["total_bp"], V[k]["in_track_bp"], V[k]["pct_of_track"], V[k]["pct_of_feature_in_track"], V[k]["fold_vs_genome"]] for k, n in NM.items()], [
  "Both haplotypes are combined. Location classes and sequence classes are each mutually exclusive; functional elements overlap. Acrocentric short arms extend from the chromosome end to the main α-satellite array.",
  "Exons of all genes and CpG islands are enriched because the rDNA units contain both. cCREs longer than 1 kb (846 of 4.6 million), which arise from merging lift-over fragments, were left out."])
print(len(a), len(b)); print(collections.Counter(r[5] for r in a if "support" in r[5] or "low-conf" in r[5]))
