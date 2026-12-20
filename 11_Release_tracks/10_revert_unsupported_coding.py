"""Returns genes to the biotype they had before curation (unknown_likely_coding) when they were classified as protein_coding from the position of their locus alone, i.e. when their coding sequence
shares no exon on the same strand with an annotated gene of T2T-CHM13 or GRCh38 (analysis 53_GeneAnnotation_Limits, results/gene_overlap_check.tsv: class antisense, intron or none).
Coordinates, identifiers, names and the number of records do not change. The attribute changed_in_version marks these genes
(no attribute keeps the withdrawn value, because a text search for gene_biotype=protein_coding would find it). Updates release/, upload/ and MANIFEST.tsv. Usage: 10_revert_unsupported_coding.py <gene_overlap_check.tsv>"""
import collections, csv, hashlib, os, shutil, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
D = Path(__file__).resolve().parents[1]; R, U, T = D / "release/annotation/genes", D / "upload", D / "tmp"; B = os.environ.get("HTSLIB_BIN", "/path/to/conda/envs/asca/bin") + "/"; OLD, NEW, DATE = "protein_coding", "unknown_likely_coding", "2026-12-18"
DROP = ("transfer_status", "transfer_source", "transfer_ref_gene_id", "transfer_gene_name", "transfer_biotype", "transfer_qcov", "Note")      # they describe the transfer that is withdrawn
S = {"hap1": {}, "hap2": {}}; src = {}
for r in csv.DictReader(open(sys.argv[1]), delimiter="\t"):
    if r["curated_biotype"] == OLD and r["best_class"] in ("antisense", "intron", "none"): S[r["hap"]][r["gene_id"]] = r["assigned_gene_name"]
assert (len(S["hap1"]), len(S["hap2"])) == (63, 185)
md = lambda p: hashlib.md5(Path(p).read_bytes()).hexdigest()
def run(h):
    n, m = f"KOREF1_HAP{h[3]}", S[h]; tmp = T / f"{n}.genes.gff3.gz"; N = collections.Counter(); seen = set(); p = subprocess.Popen(f"{B}bgzip -@ 24 -c > {tmp}", shell=True, stdin=subprocess.PIPE, text=True)
    for l in subprocess.Popen([B + "bgzip", "-@", "8", "-dc", str(R / f"{n}.genes.gff3.gz")], stdout=subprocess.PIPE, text=True).stdout:
        if "original_gene_biotype=" in l:
            g = l.split(";gene_id=", 1)[1].split(";", 1)[0].rstrip("\n")
            if g in m:
                f = l.rstrip("\n").split("\t"); a = collections.OrderedDict(x.split("=", 1) for x in f[8].split(";") if "=" in x); assert a["gene_biotype"] == a["curated_biotype"] == OLD and a["original_gene_biotype"] == NEW, l
                w = a["curated_evidence"].replace("rediscovered protein_coding ", "").replace(" by locus", "")
                a["gene_biotype"] = a["curated_biotype"] = NEW
                if a.get("transcript_biotype") == OLD: a["transcript_biotype"] = NEW
                a["curated_evidence"] = f"at the locus of {w} but shares no exon on the same strand with an annotated gene of T2T-CHM13 or GRCh38"; a["curation_date"] = DATE; a["changed_in_version"] = "1.1"
                for k in DROP: a.pop(k, None)
                f[8] = ";".join(f"{k}={v}" for k, v in a.items()); l = "\t".join(f) + "\n"; N[f[2]] += 1; seen.add(g)
        p.stdin.write(l)
    p.stdin.close(); assert p.wait() == 0; assert seen == set(m), (len(seen), len(m)); subprocess.run([B + "tabix", "-f", "-p", "gff", str(tmp)], check=True); return n, dict(N)
with ThreadPoolExecutor(2) as x: done = list(x.map(run, S))
new = {}
for n, N in done:
    print(n, N)
    for x in ("", ".tbi"):
        s = T / f"{n}.genes.gff3.gz{x}"; t = R / (s.name + ".new"); shutil.copyfile(s, t); os.chmod(t, 0o664); os.replace(t, R / s.name); (U / s.name).unlink(missing_ok=True); os.link(R / s.name, U / s.name); new[s.name] = f"{s.name}\t{s.stat().st_size}\t{md(s)}"; s.unlink()
q = U / "MANIFEST.tsv"; L = q.read_text().splitlines(); assert len([l for l in L if l.split("\t")[0] in new]) == 4; q.write_text("\n".join(new.get(l.split("\t")[0], l) for l in L) + "\n"); print("DONE")
