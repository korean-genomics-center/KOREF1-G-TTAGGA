#!/bin/bash
#$ -S /bin/bash
#$ -q all.q
# Hap-mer construction, step-for-step equivalent of Merqury trio/hapmers.sh (v1.4.1):
#   hap.only      = difference(hap, other)  -> filtered "> c_par"   (c_par: kmerHistToPloidyDepth valley, or override)
#   shrd          = intersect(mat, pat)
#   hap.inherited = intersect(child, hap.only)  (child counts) -> hapmer = "> c_inh" (c_inh: kmerHistToPloidyDepth)
#   shrd.inherited= intersect(child, mat, pat)
#   child-only    = child - hap1.inh - hap2.inh - shrd.inh  (sets are disjoint, so computed by histogram subtraction
#                   instead of storing a ~50 GB read.only.meryl)
# Usage: 03_hapmers.sh <outdir> <pat.meryl> <mat.meryl> <child.meryl> <par_mode: auto|N> [inh_mode: auto|N]
#   par_mode N : keep parent-specific k-mers with count > N  (N=1 on DBs already >=2 equals "-no-filt")
set -euo pipefail
source /path/to/KOREF/20_Projects/P1_TTAGGA_Resource/analyses/24_Hapmer_Regeneration/config/env.sh
T=${NSLOTS:-8}
out=$1; pat=$2; mat=$3; child=$4; par_mode=$5; inh_mode=${6:-auto}
mkdir -p $out; cd $out; : > cutoffs.txt; : > cutoffs.full.txt; : > counts.txt
echo "start $(date) out=$out pat=$pat mat=$mat child=$child par_mode=$par_mode inh_mode=$inh_mode" | tee run.params
ploidy_cut() { # $1 hist -> merqury filt.sh cutoff
  java -jar -Xmx2g $MERQURY/eval/kmerHistToPloidyDepth.jar $1 > $1.ploidy
  grep -v warning $1.ploidy | sed -n 2p | awk '{print $NF}'
}
nk() { meryl statistics $1 | awk 'NR==3{print $2}'; }   # distinct k-mers
# parent-specific (cached by parent pair via PARCACHE). meryl set operations are ~single-threaded,
# so the passes over the (large) child DB run concurrently.
PC=${PARCACHE:-$out/parents}; mkdir -p $PC
for h in pat mat; do
  if [ $h = pat ]; then a=$pat; b=$mat; else a=$mat; b=$pat; fi
  ( [ -s $PC/${h}_not_other.meryl/merylIndex ] || meryl difference threads=$T output $PC/${h}_not_other.meryl $a $b
    [ -s $PC/${h}_not_other.hist ] || meryl histogram $PC/${h}_not_other.meryl > $PC/${h}_not_other.hist ) &
done; wait
declare -A CUT
for h in pat mat; do
  if [ $par_mode = auto ]; then c=$(ploidy_cut $PC/${h}_not_other.hist); else c=$par_mode; fi
  CUT[$h]=$c
  echo -e "${h}_parental_only_cutoff\t>$c" >> cutoffs.full.txt
  only=$PC/${h}.only.gt$c.meryl
  [ -s $only/merylIndex ] || meryl greater-than $c threads=$T output $only $PC/${h}_not_other.meryl
  echo -e "${h}.only.gt$c\t$(nk $only)" >> counts.txt
done
for h in pat mat; do
  ( [ -s ${h}.inherited.meryl/merylIndex ] || meryl intersect threads=$T output ${h}.inherited.meryl $child $PC/${h}.only.gt${CUT[$h]}.meryl
    meryl histogram ${h}.inherited.meryl > ${h}.inherited.hist ) &
done
# shared, inherited (depends only on child + parents): cache by child via SHRDCACHE
SC=${SHRDCACHE:-$out}; mkdir -p $SC
if [ ! -s $SC/shrd.inherited.hist ]; then
  ( meryl intersect threads=$T output $SC/shrd.inherited.tmp.meryl $child $mat $pat
    meryl histogram $SC/shrd.inherited.tmp.meryl > $SC/shrd.inherited.hist.tmp
    meryl statistics $SC/shrd.inherited.tmp.meryl | awk "NR<=4" > $SC/shrd.inherited.stats
    rm -rf $SC/shrd.inherited.tmp.meryl; mv $SC/shrd.inherited.hist.tmp $SC/shrd.inherited.hist ) &
fi
[ -s $SC/child.hist ] || ( meryl histogram $child > $SC/child.hist.tmp && mv $SC/child.hist.tmp $SC/child.hist ) &
wait
[ "$SC" -ef "$out" ] || ln -sfn $SC/child.hist child.hist
for h in pat mat; do
  if [ $inh_mode = auto ]; then ci=$(ploidy_cut ${h}.inherited.hist); else ci=$inh_mode; fi
  echo -e "${h}_inherited_child_cutoff\t>$ci" >> cutoffs.full.txt
  [ -s ${h}.hapmer.gt$ci.meryl/merylIndex ] || meryl greater-than $ci threads=$T output ${h}.hapmer.gt$ci.meryl ${h}.inherited.meryl
  ln -sfn ${h}.hapmer.gt$ci.meryl ${h}.hapmer.meryl
  echo -e "${h}.inherited\t$(nk ${h}.inherited.meryl)" >> counts.txt
  echo -e "${h}.hapmer\t$(nk ${h}.hapmer.meryl)" >> counts.txt
  echo -e "$h\t$ci" >> cutoffs.txt
done
cs=$(ploidy_cut $SC/shrd.inherited.hist); echo -e "shared\t$cs" >> cutoffs.txt
# child-only = child - pat.inh - mat.inh - shrd.inh (per multiplicity)
python3 - <<PY
import collections
def rd(f):
    d=collections.Counter()
    for l in open(f):
        a,b=l.split()[:2]; d[int(a)]+=int(b)
    return d
c=rd('child.hist'); p=rd('pat.inherited.hist'); m=rd('mat.inherited.hist'); s=rd('$SC/shrd.inherited.hist')
with open('inherited_hapmers.hist','w') as o:
    o.write('k-mer\tkmer_multiplicity\tCount\n')
    neg=0
    for x in sorted(c):
        v=c[x]-p[x]-m[x]-s[x]; neg+= v<0
        o.write(f'child-only\t{x}\t{v}\n')
    for lab,d in (('paternal',p),('maternal',m),('shared',s)):
        for x in sorted(d): o.write(f'{lab}\t{x}\t{d[x]}\n')
print('negative bins',neg)
PY
Rscript $MERQURY/plot/plot_spectra_cn.R -f inherited_hapmers.hist -o inherited_hapmers -l cutoffs.txt || true
echo "end $(date)"
