#!/usr/bin/env python
"""Check declared legacy snapshots, completed outputs, arithmetic and page links."""
from pathlib import Path
import json
import re
import sys
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT/'src'))
from platelet_cv.outputs import file_hash, verify_manifest
from platelet_cv import rna_protein_concordance


def main():
    receipts = list((ROOT/'scripts').glob('*/results/*.manifest.json')) + list((ROOT/'case_study/figures').glob('*.manifest.json'))
    current = {}
    for receipt in receipts:
        current.update(verify_manifest(receipt)['outputs_sha256'])
    snapshot = json.loads((ROOT/'docs/retained_artifacts.json').read_text())
    for entry in snapshot['artifacts']:
        digest = file_hash(ROOT/entry['path'])
        if digest != entry['sha256'] and (entry['status'] == 'withdrawn' or current.get(entry['path']) != digest):
            raise ValueError(f"Changed legacy artifact has no verified replacement: {entry['path']}")
    s6 = ROOT/'scripts/06_transcriptome_proteome/results'
    rp = pd.read_csv(s6/'SC-MI-GSE269269_rna_protein.csv', index_col=0)
    _, observed = rna_protein_concordance(rp.rna, rp.protein)
    expected = pd.read_csv(s6/'SC-MI-GSE269269_concordance_stats.csv').iloc[0]
    if any(not np.isclose(observed[k], expected[k]) for k in ['n_genes','spearman_r','pearson_r']):
        raise ValueError('RNA–protein statistics disagree with the table')
    for table in (ROOT/'scripts/08_spatial_imaging/results').glob('*composition.csv'):
        df = pd.read_csv(table, index_col=0)
        if not np.allclose(df.sum(axis=1), 1):
            raise ValueError(f'Composition does not sum to one: {table}')
    docs = [ROOT/'README.md',ROOT/'case_study/README.md',ROOT/'scripts/README.md', *sorted((ROOT/'docs').glob('*.md'))]
    for doc in docs:
        for link in re.findall(r'!?\[[^\]]*\]\(([^)]+)\)', doc.read_text()):
            if link.startswith(('https:','http:','mailto:','#')):
                continue
            if not (doc.parent/link.split('#')[0]).exists():
                raise ValueError(f'Broken local link in {doc}: {link}')
    print(f'PASS: {len(snapshot["artifacts"])} declared snapshots; {len(receipts)} verified completion manifests; tables and links.')
    print('This checks submitted artifacts, not raw-data replication. Corrected cohort runs remain pending.')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
