#!/usr/bin/env python3
from pathlib import Path
import csv

BASE = Path('/path/to/KOREF/Results/KOREF_Genomics/Flagger_Secphase_Evaluation')
OLD = Path('/path/to/KOREF/Results/KOREF_Assembly/Assembly_Evaluation/Flagger_Evaluation/Flagger')
SAMPLES = ['HiFi_1kb_QV20', 'ONT_10kb_QV15']
CATEGORIES = ["WHOLE_GENOME", "AUTOSOME", "SEX", "CNTR", "SD", "Non_CNTR_and_Non_SD"]
LABELS = ["Err", "Dup", "Hap", "Col", "Unk"]

def read_metrics(path: Path):
    rows = {}
    if not path.exists():
        return rows
    with path.open() as f:
        reader = csv.DictReader((line.lstrip('#') for line in f), delimiter='	')
        for r in reader:
            if r.get('Statistic') != 'PREDICTION':
                continue
            if r.get('Category_Type') != 'annotation' or r.get('Category_Name') not in CATEGORIES:
                continue
            if r.get('Metric_Type') != 'base_level' or r.get('Entry_Type') not in ('count', 'percentage'):
                continue
            key = (r['Category_Name'], r['Entry_Type'])
            rows[key] = {k: float(r[k]) for k in LABELS}
    return rows

out = BASE / 'summary' / 'flagger_secphase_vs_original_key_metrics.tsv'
out.parent.mkdir(parents=True, exist_ok=True)
with out.open('w', newline='') as f:
    w = csv.writer(f, delimiter='	')
    w.writerow(['sample','run','category','metric','label','value','delta_vs_original'])
    for sample in SAMPLES:
        old = read_metrics(OLD / sample / 'prediction_summary_final.tsv')
        new = read_metrics(BASE / 'flagger' / sample / 'prediction_summary_final.tsv')
        for category in CATEGORIES:
            for metric in ['count', 'percentage']:
                for label in LABELS:
                    old_val = old.get((category, metric), {}).get(label)
                    new_val = new.get((category, metric), {}).get(label)
                    if old_val is not None:
                        w.writerow([sample, 'original_diploid_mapping', category, metric, label, f'{old_val:.6g}', 'NA'])
                    if new_val is not None:
                        delta = 'NA' if old_val is None else f'{new_val - old_val:.6g}'
                        w.writerow([sample, 'secphase_corrected_mapping', category, metric, label, f'{new_val:.6g}', delta])
print(out)
