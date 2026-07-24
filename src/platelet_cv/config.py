"""Config loading: overlay configs/defaults.yaml with an env file (local/hpcc)."""
from __future__ import annotations
from pathlib import Path
import yaml


def _deep_merge(base: dict, override: dict) -> dict:
    out = dict(base)
    for k, v in (override or {}).items():
        if isinstance(v, dict) and isinstance(out.get(k), dict):
            out[k] = _deep_merge(out[k], v)
        else:
            out[k] = v
    return out


def load_config(config_path: str | Path) -> dict:
    """Load defaults.yaml (same configs/ dir) then overlay the given env config."""
    config_path = Path(config_path)
    defaults = config_path.parent / "defaults.yaml"
    cfg: dict = {}
    if defaults.exists():
        cfg = yaml.safe_load(defaults.read_text()) or {}
    if config_path.exists() and config_path.name != "defaults.yaml":
        cfg = _deep_merge(cfg, yaml.safe_load(config_path.read_text()) or {})
    return cfg
