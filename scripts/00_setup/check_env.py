#!/usr/bin/env python
"""Stage 00 — verify environment + data availability for platelet_cv.

Usage: python scripts/00_setup/check_env.py --config configs/local.yaml
"""
from __future__ import annotations
import argparse
import importlib
import sys
from pathlib import Path

REQUIRED = ["numpy", "pandas", "scipy", "sklearn", "yaml", "scanpy", "anndata"]
OPTIONAL = ["harmonypy", "leidenalg", "xgboost", "torch", "squidpy", "matplotlib", "seaborn"]


def _check_imports(mods):
    out = {}
    for m in mods:
        try:
            importlib.import_module(m)
            out[m] = "ok"
        except Exception as e:  # noqa: BLE001
            out[m] = f"MISSING ({type(e).__name__})"
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", default="configs/local.yaml")
    args = ap.parse_args()

    # make src/ importable without install
    repo = Path(__file__).resolve().parents[2]
    sys.path.insert(0, str(repo / "src"))
    from platelet_cv import load_config  # noqa: E402

    print(f"== platelet_cv env check (config={args.config}) ==")
    req = _check_imports(REQUIRED)
    opt = _check_imports(OPTIONAL)
    for m, s in req.items():
        print(f"  [required] {m:12s} {s}")
    for m, s in opt.items():
        print(f"  [optional] {m:12s} {s}")

    cfg = load_config(repo / args.config)
    data_root = Path(cfg.get("paths", {}).get("data_root", "data"))
    if not data_root.is_absolute():
        data_root = repo / data_root
    print(f"  [data] data_root = {data_root}  ({'exists' if data_root.exists() else 'MISSING'})")

    missing_req = [m for m, s in req.items() if s != "ok"]
    if missing_req:
        print(f"\nFAIL: missing required packages: {missing_req}")
        return 1
    print("\nOK: required packages present. (Register/verify datasets in docs/data_contracts.md before Stage 01.)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
