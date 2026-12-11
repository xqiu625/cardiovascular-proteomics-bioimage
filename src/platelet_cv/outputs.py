"""Stage outputs: refuse replacement by default; publish a completion manifest last."""
from __future__ import annotations

from contextlib import contextmanager
from datetime import datetime, timezone
from hashlib import sha256
from importlib.metadata import PackageNotFoundError, version
from pathlib import Path
import json
import os
import subprocess
import sys
import tempfile


def file_hash(path):
    digest = sha256()
    with Path(path).open("rb") as fh:
        for block in iter(lambda: fh.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


@contextmanager
def publish_run(paths, cfg, inputs, manifest):
    """Yield final->temporary paths. A manifest certifies a complete output set.

    Each file is published atomically; the set is not a filesystem transaction.
    Consumers must verify the manifest hashes before using a completed run.
    """
    requested_paths = [Path(p) for p in paths]
    paths = [p.resolve() for p in requested_paths]
    manifest = Path(manifest).resolve()
    if len(set(paths + [manifest])) != len(paths) + 1:
        raise ValueError("Output paths and manifest must be distinct")
    overwrite = cfg.get("outputs", {}).get("overwrite", False)
    if not isinstance(overwrite, bool):
        raise ValueError("outputs.overwrite must be a boolean")
    inputs = [Path(p).resolve() for p in inputs]
    if set(inputs).intersection(paths + [manifest]):
        raise ValueError("An output must not replace an input")
    input_hashes = {str(p): file_hash(p) for p in inputs}
    locks, staged = [], {}
    try:
        for path in sorted(paths + [manifest]):
            path.parent.mkdir(parents=True, exist_ok=True)
            lock = path.with_name(path.name + ".lock")
            fd = os.open(lock, os.O_CREAT | os.O_EXCL | os.O_WRONLY, 0o600)
            os.close(fd)
            locks.append(lock)
            if path.exists() and not overwrite:
                raise FileExistsError(f"Refusing to overwrite {path}; outputs.overwrite is false")
            fd, name = tempfile.mkstemp(prefix=".pending-", suffix=path.suffix, dir=path.parent)
            os.close(fd)
            staged[path] = Path(name)
        yield {requested: staged[resolved] for requested, resolved in zip(requested_paths, paths)}
        if any(file_hash(p) != digest for p, digest in input_hashes.items()):
            raise RuntimeError("An input changed during the run; refusing to publish")
        repo = Path(__file__).resolve().parents[2]
        def stored_path(p):
            p = Path(p)
            return str(p.relative_to(repo)) if p.is_relative_to(repo) else str(p)
        git_commit, git_dirty = None, None
        try:
            revision = subprocess.run(["git", "rev-parse", "HEAD"], cwd=repo, capture_output=True, text=True)
            if revision.returncode == 0:
                git_commit = revision.stdout.strip() or None
            status = subprocess.run(["git", "status", "--porcelain"], cwd=repo, capture_output=True, text=True)
            if status.returncode == 0:
                git_dirty = bool(status.stdout.strip())
        except OSError:
            pass
        source_files = list((repo / "src").rglob("*.py")) + list((repo / "scripts").rglob("*.py"))
        source_files += list((repo / "case_study/scripts").glob("*.py"))
        packages = {}
        for package in ("numpy", "pandas", "scipy", "scikit-learn", "scanpy", "anndata",
                        "harmonypy", "leidenalg", "squidpy", "xgboost", "torch", "matplotlib"):
            try:
                packages[package] = version(package)
            except PackageNotFoundError:
                pass
        record = {"completed_utc": datetime.now(timezone.utc).isoformat(),
                  "command": sys.argv, "config": cfg, "python": sys.version,
                  "git_commit": git_commit, "git_dirty": git_dirty,
                  "source_sha256": {str(p.relative_to(repo)): file_hash(p) for p in sorted(source_files)},
                  "packages": packages, "inputs_sha256": {stored_path(p): digest for p, digest in input_hashes.items()},
                  "outputs_sha256": {stored_path(p): file_hash(staged[p]) for p in paths}}
        staged[manifest].write_text(json.dumps(record, indent=2, allow_nan=False) + "\n")
        # An old completion marker must not certify a partially replaced output set.
        if overwrite:
            manifest.unlink(missing_ok=True)
        for path in paths + [manifest]:
            if overwrite:
                os.replace(staged[path], path)
            else:
                os.link(staged[path], path)
    finally:
        for path in staged.values():
            path.unlink(missing_ok=True)
        for lock in locks:
            lock.unlink()


def verify_manifest(path, required_output=None):
    record = json.loads(Path(path).read_text())
    verified = []
    for filename, digest in record["outputs_sha256"].items():
        target = Path(filename)
        if not target.is_absolute():
            target = Path(__file__).resolve().parents[2] / target
        if file_hash(target) != digest:
            raise ValueError(f"Output does not match manifest: {filename}")
        verified.append(target.resolve())
    if required_output is not None and Path(required_output).resolve() not in verified:
        raise ValueError(f"Required input is not certified by {path}: {required_output}")
    return record
