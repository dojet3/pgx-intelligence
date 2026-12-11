"""Run isolation, sample identity and atomic publication.

Layout
    outputs/<storage_id>/sample.json          {"original_id": ...}  (who owns this folder)
    outputs/<storage_id>/runs/<run_id>/       every run, complete or failed (never modified later)
    outputs/<storage_id>/LATEST               pointer: the run_id of the newest SUCCESSFUL run

Publication is a single atomic file replacement of LATEST (`os.replace` on a fully
written temp file). Run directories are never moved or copied, so a reader always
resolves the pointer to a complete run: the previous one or the new one, never a
mixture. If publication fails, LATEST still points to the previous successful run.

Sample identity: the ID inside a VCF is untrusted, arbitrary text. It is kept as the
*display* ID, and mapped to a *storage* ID that is a safe, single path component.
Different original IDs never share a storage folder: a folder is claimed atomically
by writing sample.json with a hard link (fails if it already exists), and a colliding
ID falls back to a hash-suffixed storage ID.
"""
from __future__ import annotations

import hashlib
import json
import os
import re
import tempfile
import uuid
from datetime import UTC, datetime
from pathlib import Path

_UNSAFE = re.compile(r"[^A-Za-z0-9._-]")
_RUN_ID = re.compile(r"^\d{8}T\d{6}Z-[0-9a-f]{6}$")
MAX_ID = 64
POINTER = "LATEST"
OWNER = "sample.json"


def safe_id(raw: str | None, fallback: str = "sample") -> str:
    """Map any string to a single, harmless path component (not necessarily unique)."""
    s = _UNSAFE.sub("_", (raw or "").strip())[:MAX_ID].strip("._")
    return s or fallback


def new_run_id() -> str:
    return f"{datetime.now(UTC):%Y%m%dT%H%M%SZ}-{uuid.uuid4().hex[:6]}"


def ensure_inside(base: Path, candidate: Path) -> Path:
    """Resolve `candidate` and refuse anything that escapes `base`."""
    base, resolved = base.resolve(), candidate.resolve()
    if resolved != base and base not in resolved.parents:
        raise ValueError(f"path escapes output directory: {candidate}")
    return resolved


def _atomic_write(path: Path, text: str) -> None:
    """Write to a temp file in the same directory, fsync, then os.replace (atomic)."""
    fd, tmp = tempfile.mkstemp(dir=path.parent, prefix=f".{path.name}.")
    try:
        with os.fdopen(fd, "w") as fh:
            fh.write(text)
            fh.flush()
            os.fsync(fh.fileno())
        os.replace(tmp, path)
    except BaseException:
        Path(tmp).unlink(missing_ok=True)
        raise


def _claim(folder: Path, original: str) -> bool:
    """Atomically claim `folder` for `original`; True if it is (now) ours."""
    folder.mkdir(parents=True, exist_ok=True)
    owner = folder / OWNER
    fd, tmp = tempfile.mkstemp(dir=folder, prefix=".owner.")
    try:
        with os.fdopen(fd, "w") as fh:
            json.dump({"original_id": original}, fh)
        try:
            os.link(tmp, owner)                     # atomic, fails if owner exists
            return True
        except FileExistsError:
            pass
    finally:
        Path(tmp).unlink(missing_ok=True)
    try:
        return json.loads(owner.read_text()).get("original_id") == original
    except (OSError, ValueError):
        return False


def storage_id_for(root: Path, original: str) -> str:
    """Return the storage folder name for `original`, claiming it if new."""
    base = safe_id(original)
    digest = hashlib.sha256(original.encode()).hexdigest()
    candidates = ([base] if base == original else []) + [f"{base[:47]}-{digest[:8]}",
                                                          f"{base[:39]}-{digest[:16]}", digest]
    for cand in candidates:
        folder = ensure_inside(root, root / cand)
        if _claim(folder, original):
            return cand
    raise RuntimeError(f"could not allocate a storage folder for sample {original!r}")


def read_pointer(sample_dir: Path) -> Path | None:
    """Resolve LATEST to a run directory; None if there is no valid published run."""
    try:
        run_id = (sample_dir / POINTER).read_text().strip()
    except OSError:
        return None
    if not _RUN_ID.match(run_id):
        return None
    run_dir = sample_dir / "runs" / run_id
    return run_dir if run_dir.is_dir() else None


def display_id(sample_dir: Path) -> str:
    try:
        return str(json.loads((sample_dir / OWNER).read_text())["original_id"])
    except (OSError, ValueError, KeyError):
        return sample_dir.name


class RunLayout:
    def __init__(self, output_root: Path, original_sample: str, run_id: str | None = None):
        self.root = Path(output_root)
        self.root.mkdir(parents=True, exist_ok=True)
        self.original = original_sample
        self.sample = storage_id_for(self.root, original_sample)       # storage ID
        self.run_id = run_id or new_run_id()
        self.sample_dir = ensure_inside(self.root, self.root / self.sample)
        self.dir = self.sample_dir / "runs" / self.run_id

    def create(self) -> Path:
        self.dir.mkdir(parents=True, exist_ok=False)
        return self.dir

    def publish(self) -> Path:
        """Point LATEST at this run. One atomic file replace; nothing is copied or moved."""
        if not self.dir.is_dir():
            raise FileNotFoundError(self.dir)
        _atomic_write(self.sample_dir / POINTER, self.run_id + "\n")
        return self.dir
