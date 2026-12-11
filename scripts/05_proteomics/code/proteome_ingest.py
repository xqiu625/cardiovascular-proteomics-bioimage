#!/usr/bin/env python
"""Stage 05 — ingest a public MS platelet proteome table -> gene->abundance CSV.

Configure the source file + columns via --file/--gene-col/--value-col (finalized once the
downloaded file format is known; see docs/data_sources.md §3 and data_contracts.md).
"""
from __future__ import annotations
import argparse, sys
from pathlib import Path


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", default="configs/local.yaml")
    ap.add_argument("--file", required=True, help="path to the proteome abundance table")
    ap.add_argument("--gene-col", required=True)
    ap.add_argument("--value-col", required=True)
    ap.add_argument("--out", default="proteome_gene_abundance.csv")
    args = ap.parse_args()
    repo = Path(__file__).resolve().parents[3]
    sys.path.insert(0, str(repo / "src"))
    from platelet_cv import load_config, read_proteome_table
    from platelet_cv.outputs import publish_run
    cfg = load_config(repo / args.config)
    resdir = Path(__file__).resolve().parents[1] / "results"
    resdir.mkdir(parents=True, exist_ok=True)
    out = (resdir / args.out).resolve()
    with publish_run([out], cfg, [args.file], out.with_suffix(".manifest.json")) as staged:
        s = read_proteome_table(args.file, args.gene_col, args.value_col)
        s.name = "protein_log_abundance"
        s.to_csv(staged[out])
    print(f"[Stage 05] proteome: {len(s)} genes -> {resdir/args.out}")
    print(s.describe().round(3).to_string())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
