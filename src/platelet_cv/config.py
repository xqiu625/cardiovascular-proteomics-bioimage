"""Merge the selected environment config over its sibling defaults.yaml."""
from pathlib import Path
import yaml


def _deep_merge(base, override):
    out = dict(base)
    for key, value in override.items():
        if isinstance(value, dict) and isinstance(out.get(key), dict):
            out[key] = _deep_merge(out[key], value)
        else:
            out[key] = value
    return out


def load_config(config_path):
    config_path = Path(config_path)
    if not config_path.is_file():
        raise FileNotFoundError(config_path)
    defaults = config_path.parent / 'defaults.yaml'
    paths = [defaults, config_path] if defaults.is_file() and defaults != config_path else [config_path]
    cfg = {}
    for path in paths:
        values = yaml.safe_load(path.read_text())
        if values is None:
            values = {}
        if not isinstance(values, dict):
            raise ValueError(f'Config must be a YAML mapping: {path}')
        cfg = _deep_merge(cfg, values)
    return cfg
