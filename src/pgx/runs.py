"""Run isolation and safe output paths.

Layout
    outputs/<sample>/runs/<run_id>/   every run, complete or failed (immutable)
    outputs/<sample>/latest/          copy of the most recent SUCCESSFUL run

A run writes only into its own directory. `latest/` is replaced only after every
stage has finished, so a crash can never leave old and new files mixed together.

Sample IDs come from untrusted input (VCF headers, form fields), so they are
sanitised before they become path components (no path traversal).
"""
from __future__ import annotations

import re
import shutil
import uuid
from datetime import UTC, datetime
from pathlib import Path

_SAFE = re.compile(r"[^A-Za-z0-9._-]")
MAX_ID = 64


def safe_id(raw: str | None, fallback: str = "sample") -> str:
    """Map any string to a single, harmless path component."""
    s = _SAFE.sub("_", (raw or "").strip())[:MAX_ID].strip("._")
    return s or fallback


def new_run_id() -> str:
    return f"{datetime.now(UTC):%Y%m%dT%H%M%SZ}-{uuid.uuid4().hex[:6]}"


def ensure_inside(base: Path, candidate: Path) -> Path:
    """Resolve `candidate` and refuse anything that escapes `base`."""
    base, resolved = base.resolve(), candidate.resolve()
    if resolved != base and base not in resolved.parents:
        raise ValueError(f"path escapes output directory: {candidate}")
    return resolved


class RunLayout:
    def __init__(self, output_root: Path, sample: str, run_id: str | None = None):
        self.root = Path(output_root)
        self.sample = safe_id(sample)
        self.run_id = run_id or new_run_id()
        self.sample_dir = ensure_inside(self.root, self.root / self.sample)
        self.dir = self.sample_dir / "runs" / self.run_id
        self.latest = self.sample_dir / "latest"

    def create(self) -> Path:
        self.dir.mkdir(parents=True, exist_ok=False)
        return self.dir

    def publish(self) -> Path:
        """Replace latest/ with this run. Rename-based so it also works on Windows."""
        staging = self.sample_dir / f".latest-{self.run_id}"
        shutil.copytree(self.dir, staging)
        old = self.sample_dir / f".latest-old-{self.run_id}"
        if self.latest.exists():
            self.latest.rename(old)
        staging.rename(self.latest)
        shutil.rmtree(old, ignore_errors=True)
        return self.latest
