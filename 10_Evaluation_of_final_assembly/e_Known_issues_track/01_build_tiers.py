#!/usr/bin/env python3
"""Base-resolved known-issues track (v5) and its overview statistics.

Track = union of  (a) bases called by >=2 of Flagger/GCI/CRAQ/NucFlag (analysis 22, 157 loci, 13.52 Mb; unchanged)
                  (b) three low-confidence intervals (analysis 29, KI_P_LC1-3)
                  (c) chromosome ends with 31-mers lacking read support that (a)/(b) loci do not touch (analysis 39, KI_*_TE*)
                  (d) interior clusters of such 31-mers (script 00b, KI_*_KC*)
Nothing is re-called here; the script re-expresses known_issues_v4 at base level and adds platform support.

Platform support of a called base
  HiFi : HiFi Flagger Err/Col or HiFi NucFlag misjoin/collapse/false_dup covers it
  ONT  : the same for ONT
  GCI zero depth ("two_type") means no HiFi and no ONT support -> counts for both
  CRAQ uses merged HiFi+ONT+Illumina alignments -> neither
"""
import os, sys, collections
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent; O = HERE.parent
P1 = O.parent.parent; A22 = P1 / "analyses/22_Flagger_SecPhase_KnownIssues"
os.environ["FLAGGER_RUN"] = "run02"; os.environ["ERRSET_DIR"] = str(O / "work/errset_tmp")
sys.dont_write_bytecode = True
sys.path.insert(0, str(A22 / "scripts"))
import build_error_bins as be, figure_utils_run02 as fu
from build_fig2_tracks import annotation
KI = A22 / "results/tables/known_issues"
V4 = P1 / "analyses/39_QV_Unsupported_Kmer_Location/results/known_issues_v4.hap{}.bed"
CLS = P1.parents[1] / "Results/KOREF_Genomics/Assembly_QC/FeatureStratifiedIntegrity/work"
ORDER = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]
ACRO = ("chr13", "chr14", "chr15", "chr21", "chr22")

def rd(p): return [l.rstrip("\n").split("\t") for l in open(p) if l.strip() and not l.startswith(("#", "track", "browser"))]

class Mask:
    """boolean base masks per chromosome of one haplotype"""
    def __init__(s, lens): s.L = lens
    def make(s, iv):
        m = {c: np.zeros(n, bool) for c, n in s.L.items()}
        for c, a, b in iv:
            if c in m: m[c][max(0, int(a)):int(b)] = True
        return m

def runs(v):
    d = np.flatnonzero(np.diff(np.concatenate(([0], v.astype(np.int8), [0]))))
    return d.reshape(-1, 2)

tot = collections.Counter(); rowsout = []; FEAT = collections.defaultdict(collections.Counter); ELEM = collections.defaultdict(collections.Counter)
locplat = []; genes_hit = []; perchr = []; offs = []
MRG = {r[3] for r in rd(O / "ref/GRCh38_mrg_full_gene.bed")}; CMRG = {r[3] for r in rd(O / "ref/GRCh38_mrg_bench_gene.bed")}
gene_tot = collections.Counter(); mrg_seen = set(); cmrg_seen = set()
for h in (1, 2):
    lens = {c: n for c, n in fu.fasta_lengths_from_fai(fu.hap_path(h, "fai")).items() if c.startswith("chr")}
    M = Mask(lens); tot["asm"] += sum(lens.values())
    called = rd(KI / f"known_issues.hap{h}.called_bases.bed"); v4 = rd(str(V4).format(h))
    lc = [r for r in v4 if r[3] == "low_confidence_placement"]; te = [r for r in v4 if r[3] == "terminal_low_read_support"]
    kc = [r[:3] + ["low_kmer_support", ".", ".", r[4]] for r in rd(O / f"work/kmer_clusters.hap{h}.bed")]   # script 00b
    loci = [r for r in v4 if r[3] not in ("low_confidence_placement", "terminal_low_read_support")]
    mc, ml, mt = M.make([r[:3] for r in called]), M.make([r[:3] for r in lc]), M.make([r[:3] for r in te + kc])
    mk = {c: mc[c] | ml[c] | mt[c] for c in lens}
    # platform masks
    plat = {}
    for p in ("HiFi", "ONT"):
        df = fu.load_flagger_bed(fu.PATH_FLAGGER_BED[p][h], hap=h); df = df[df["label"].isin(["Err", "Col"])]
        iv = list(zip(df["chr"], df["start"].astype(int), df["end"].astype(int)))
        for r in rd(be.NUCFLAG_DIR / f"{p}_minimap2_lrhqae_secphase.all_hap_chr46.nucflag.misassemblies.bed"):
            if r[3] in be.NUCFLAG_BAD and (r[0].endswith(f"_Hap{h}") or r[0] == be.SEX_CHR_BY_HAP[h]):
                iv.append((r[0].replace(f"_Hap{h}", ""), int(r[1]), max(int(r[2]), int(r[1]) + 1)))
        iv += be.gci_intervals(h); plat[p] = M.make(iv)
    # raw single-tool union, for scale
    # sequence class + location
    ann = annotation(h); cen = {r[0]: (int(r[1]), int(r[2])) for r in rd(fu.hap_path(h, "centr"))}
    cs = rd(fu.PATH_CENSAT[h]); hor = {}
    for r in cs:
        if "active" in r[3].lower() or r[3].lower().startswith("active_hor"): a = hor.setdefault(r[0], [10**12, 0]); a[0] = min(a[0], int(r[1])); a[1] = max(a[1], int(r[2]))
    for c in lens:
        n = lens[c]; k = mk[c]; code = np.zeros(n, np.int8)   # 0 other
        for i, key in ((4, "tel"), (3, "sd"), (2, "sat"), (1, "rdna")):
            for a, b in ann[c][key]: code[int(a):int(b)] = i
        for i, nm in enumerate(("unique", "rDNA", "satellite", "SD", "telomere")):
            x = code == i; FEAT["class:" + nm]["tot"] += int(x.sum()); FEAT["class:" + nm]["in"] += int((x & k).sum()); FEAT["class:" + nm]["called"] += int((x & mc[c]).sum())
        loc = np.zeros(n, np.int8); q = 100_000
        loc[:q] = 3; loc[n - q:] = 3
        loc[cen[c][0]:cen[c][1]] = 2
        if c in ACRO: loc[:hor[c][0]] = 1
        for i, nm in enumerate(("arms", "acrocentric short arm", "centromeric region", "chromosome ends (100 kb)")):
            x = loc == i; FEAT["loc:" + nm]["tot"] += int(x.sum()); FEAT["loc:" + nm]["in"] += int((x & k).sum()); FEAT["loc:" + nm]["called"] += int((x & mc[c]).sum())
        if c == "chrY": print("chrY arms in", int(((loc == 0) & k).sum()), "satellite in arms", int(((loc == 0) & k & (code == 2)).sum()))
        hf, on = plat["HiFi"][c] & mc[c], plat["ONT"][c] & mc[c]
        for nm, x in (("both", hf & on), ("HiFi only", hf & ~on), ("ONT only", on & ~hf), ("CRAQ only", mc[c] & ~hf & ~on)):
            FEAT["plat:" + nm]["in"] += int(x.sum())
        perchr.append((h, c, n, int(mc[c].sum()), int(ml[c].sum()), int(mt[c].sum()), int(k.sum())))
        tot["called"] += int(mc[c].sum()); tot["lc"] += int(ml[c].sum()); tot["te"] += int(mt[c].sum()); tot["ki"] += int(k.sum())
        tot["both_or_lc"] += int(((hf & on) | ml[c]).sum())
    # functional classes by base and by element
    fd = CLS / f"hap{h}"
    feats = {"gene body": "classes/gene_body.bed", "exon": "classes/exon.bed", "UTR": "facet_classes/Gene__UTR.bed", "cCRE (submitted subset)": "classes/cCRE.bed", "cCRE (all)": "facet_classes/cCRE__all.bed", "promoter (PLS)": "facet_classes/cCRE__PLS.bed",
             "proximal enhancer (pELS)": "facet_classes/cCRE__pELS.bed", "distal enhancer (dELS)": "facet_classes/cCRE__dELS.bed", "CTCF (CA-CTCF)": "facet_classes/cCRE__CA_CTCF.bed", "CpG island": "classes/CGI.bed"}
    # V4 registry = facet_classes/cCRE__*. Elements >1 kb (0.02%) are artefacts of merging lift-over fragments (SCREEN cCREs are 150-350 bp) and are left out.
    # classes/cCRE.bed (591,115 per haplotype) is the subset behind the submitted 99.989%; kept to reproduce that number.
    iv = {k: [(r[0], int(r[1]), int(r[2])) for r in rd(fd / v)] for k, v in feats.items()}
    for k in list(iv):
        if "cCRE__" in feats[k]:
            n0 = len(iv[k]); iv[k] = [x for x in iv[k] if x[2] - x[1] <= 1000]; print(h, k, "dropped >1 kb:", n0 - len(iv[k]))
    cds = rd(O / f"work/cds_hap{h}.bed"); pc = [r for r in cds if r[4] == "protein_coding" and r[6] in ("protein_coding", ".")]
    iv["CDS (all models)"] = [(r[0], int(r[1]), int(r[2])) for r in cds]; iv["CDS (protein-coding genes)"] = [(r[0], int(r[1]), int(r[2])) for r in pc]
    mb = {c: plat["HiFi"][c] & plat["ONT"][c] & mc[c] for c in lens}; cumb = {c: np.concatenate(([0], np.cumsum(mb[c], dtype=np.int32))) for c in lens}
    np.savez_compressed(O / f"work/track_hap{h}.npz", **{c: np.array(runs(mk[c])) for c in lens})
    cum = {c: np.concatenate(([0], np.cumsum(mk[c], dtype=np.int32))) for c in lens}; pass
    for name, L in iv.items():
        m = M.make(L)
        for c in lens: FEAT["func:" + name]["tot"] += int(m[c].sum()); FEAT["func:" + name]["in"] += int((m[c] & mk[c]).sum()); FEAT["func:" + name]["called"] += int((m[c] & mc[c]).sum())
        if not name.startswith(("CDS", "exon")):
            for c, a, b in set(L):
                if c in cum: ELEM[name]["n"] += 1; ELEM[name]["hit"] += int(cum[c][min(b, lens[c])] > cum[c][a])
    # genes: any protein-coding CDS base inside the track
    G = collections.defaultdict(list)
    for r in pc: G[(r[5], r[3], r[0])].append((int(r[1]), int(r[2])))
    gene_tot["pc_h%d" % h] = len(G)
    units = [(r[0], int(r[1]), int(r[2]), r[6]) for r in v4 + kc]
    gene_tot["pc_gene_names_h%d" % h] = len({k[1] for k in G})
    for (gid, nm, c), L in G.items():
        if nm in MRG: mrg_seen.add((h, nm)); gene_tot["mrg_h%d" % h] += 1
        if nm in CMRG: cmrg_seen.add((h, nm)); gene_tot["cmrg_h%d" % h] += 1
        L = sorted(set(L)); u = []
        for a, b in L:
            if u and a <= u[-1][1]: u[-1][1] = max(u[-1][1], b)
            else: u.append([a, b])
        hit = sum(int(cum[c][b] - cum[c][a]) for a, b in u); ncds = sum(b - a for a, b in u)
        if hit:
            s0, e0 = L[0][0], L[-1][1]
            both = sum(int(cumb[c][b] - cumb[c][a]) for a, b in u)
            genes_hit.append((h, nm, gid, c, s0, e0, ncds, hit, both, ";".join(x[3] for x in units if x[0] == c and x[1] < e0 and x[2] > s0), int(nm in MRG), int(nm in CMRG)))
    # platform support per locus + base-resolved track
    byl = collections.defaultdict(list)
    for r in called: byl[r[3]].append((r[0], int(r[1]), int(r[2])))
    out = []
    for r in loci:
        s = collections.Counter()
        for c, a, b in byl[r[6]]:
            hf, on = plat["HiFi"][c][a:b], plat["ONT"][c][a:b]
            s["both"] += int((hf & on).sum()); s["hf"] += int((hf & ~on).sum()); s["on"] += int((on & ~hf).sum()); s["n"] += b - a
        sup = "HiFi+ONT" if (s["both"] or (s["hf"] and s["on"])) else "HiFi" if s["hf"] else "ONT" if s["on"] else "CRAQ_only"
        locplat.append((h, r[6], r[0], r[8], s["n"], s["both"], s["hf"], s["on"], sup, "same_base" if s["both"] else "same_locus" if sup == "HiFi+ONT" else "single"))
        for c, a, b in byl[r[6]]: out.append((c, a, b, r[3], r[6], r[7], r[8], sup))
    for r in lc: out.append((r[0], int(r[1]), int(r[2]), r[3], r[6], "read_placement", ".", "."))
    for r in te + kc: out.append((r[0], int(r[1]), int(r[2]), r[3], r[6], "k-mer", ".", "."))
    out.sort(key=lambda x: (ORDER.index(x[0]), x[1], x[2]))
    with open(O / f"results/known_issues_v5.base_level.hap{h}.bed", "w") as f:
        f.write("#chrom\tstart\tend\tissue\tlocus_id\tevidence\tsequence_class\tplatform_support\n")
        for x in out: f.write("\t".join(map(str, x)) + "\n")
def w(fn, hd, R):
    with open(O / "results" / fn, "w") as f:
        f.write("\t".join(hd) + "\n"); [f.write("\t".join(map(str, r)) + "\n") for r in R]
asm, ki, ca = tot["asm"], tot["ki"], tot["called"]
R = []
for k, v in FEAT.items():
    t, i, c = v["tot"], v["in"], v["called"]
    R.append((k, t, i, c, f"{100*i/ki:.2f}", f"{100*i/t:.4f}" if t else ".", f"{(i/t)/(ki/asm):.3f}" if t else ".", f"{100*c/ca:.2f}", f"{(c/t)/(ca/asm):.3f}" if t else "."))
w("overview.tsv", "feature total_bp in_track_bp in_called_bp pct_of_track pct_of_feature_in_track fold_vs_genome pct_of_called fold_called".split(), R)
w("elements.tsv", ["element", "n", "n_in_track", "pct"], [(k, v["n"], v["hit"], f"{100*v['hit']/v['n']:.3f}") for k, v in ELEM.items()])
w("per_chromosome.tsv", "hap chrom length called_bp lowconf_bp end_bp track_bp".split(), perchr)
w("locus_platform_support.tsv", "hap locus_id chrom sequence_class called_bp both_bp hifi_only_bp ont_only_bp platforms level".split(), locplat)
w("protein_coding_genes_in_track.tsv", "hap gene gene_id chrom cds_start cds_end cds_bp cds_bp_in_track cds_bp_called_by_both_platforms loci medically_relevant CMRG".split(), sorted(genes_hit, key=lambda x: (x[0], ORDER.index(x[3]), x[4])))
print(dict(tot)); print(dict(gene_tot)); print("MRG", len(MRG), len(mrg_seen), "CMRG", len(CMRG), len(cmrg_seen))
