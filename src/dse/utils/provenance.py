"""Provenance: checksums, manifests and run identity.

Software Configuration Identification applies to data as much as to code.  A dataset
that cannot be identified cannot be reproduced, and a result built on an unidentified
dataset is not a result.  Every artefact this engine writes is accompanied by a
:class:`~dse.contracts.schemas.DatasetManifest` produced here.
"""

from __future__ import annotations

import hashlib
import json
import subprocess
from datetime import UTC, datetime
from pathlib import Path
from typing import TYPE_CHECKING, Any

if TYPE_CHECKING:  # pragma: no cover
    import pandas as pd

from dse.contracts.schemas import DatasetManifest

_CHUNK = 1 << 20  # 1 MiB


def sha256_file(path: str | Path) -> str:
    """Return the lowercase hex SHA-256 of a file, read in chunks.

    Chunked so a multi-gigabyte ChEMBL dump does not have to fit in memory.
    """
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        while chunk := handle.read(_CHUNK):
            digest.update(chunk)
    return digest.hexdigest()


def sha256_bytes(payload: bytes) -> str:
    """Return the lowercase hex SHA-256 of a byte string."""
    return hashlib.sha256(payload).hexdigest()


def sha256_dataframe(frame: pd.DataFrame) -> str:
    """Return a content hash of a dataframe that is stable across runs.

    Column order and row order are normalised first, because neither carries meaning
    for a dataset's identity: two frames that differ only in row order describe the
    same data and must hash the same.  Index is discarded for the same reason.
    """
    ordered = frame.reindex(sorted(frame.columns), axis=1)
    # Sort by the full row content so the hash is order-invariant.
    as_records = ordered.astype(str).agg("\x1f".join, axis=1).tolist()
    as_records.sort()
    joined = "\x1e".join(as_records).encode("utf-8")
    header = "\x1f".join(ordered.columns).encode("utf-8")
    return sha256_bytes(header + b"\x1d" + joined)


def git_commit(repo_root: str | Path | None = None) -> str | None:
    """Return the current commit SHA, or ``None`` outside a git checkout.

    Used to stamp artefacts with the code version that produced them.  Failure is
    not an error: the engine must still run from a source tarball with no ``.git``.
    """
    root = Path(repo_root) if repo_root else Path.cwd()
    try:
        result = subprocess.run(  # noqa: S603
            ["git", "rev-parse", "HEAD"],  # noqa: S607
            cwd=root,
            capture_output=True,
            text=True,
            timeout=10,
            check=False,
        )
    except (OSError, subprocess.SubprocessError):
        return None
    if result.returncode != 0:
        return None
    sha = result.stdout.strip()
    return sha or None


def build_manifest(
    frame: pd.DataFrame,
    *,
    dataset_id: str,
    version: str,
    source_name: str,
    source_url: str,
    licence: str,
    source_version: str | None = None,
    repo_root: str | Path | None = None,
) -> DatasetManifest:
    """Describe a dataframe as a versioned, checksummed configuration item."""
    return DatasetManifest(
        dataset_id=dataset_id,
        version=version,
        source_name=source_name,
        source_url=source_url,
        source_version=source_version,
        licence=licence,
        retrieved_at=datetime.now(UTC),
        row_count=int(len(frame)),
        column_count=int(frame.shape[1]),
        sha256=sha256_dataframe(frame),
        produced_by_commit=git_commit(repo_root),
    )


def write_manifest(manifest: DatasetManifest, directory: str | Path) -> Path:
    """Write ``MANIFEST.json`` beside a dataset and return its path."""
    target = Path(directory)
    target.mkdir(parents=True, exist_ok=True)
    path = target / "MANIFEST.json"
    path.write_text(manifest.model_dump_json(indent=2), encoding="utf-8")
    return path


def read_manifest(directory: str | Path) -> DatasetManifest:
    """Read a ``MANIFEST.json`` written by :func:`write_manifest`."""
    path = Path(directory) / "MANIFEST.json"
    return DatasetManifest.model_validate_json(path.read_text(encoding="utf-8"))


def verify_dataset(frame: pd.DataFrame, manifest: DatasetManifest) -> bool:
    """Return ``True`` when a dataframe still matches the manifest that describes it.

    This is the physical configuration audit, in one line.
    """
    return sha256_dataframe(frame) == manifest.sha256 and len(frame) == manifest.row_count


def stable_json(payload: Any) -> str:
    """Serialise to JSON deterministically: sorted keys, no whitespace drift.

    Needed wherever a dictionary feeds a hash — an unsorted dump would make the same
    configuration hash differently between runs.
    """
    return json.dumps(payload, sort_keys=True, separators=(",", ":"), default=str)


__all__ = [
    "build_manifest",
    "git_commit",
    "read_manifest",
    "sha256_bytes",
    "sha256_dataframe",
    "sha256_file",
    "stable_json",
    "verify_dataset",
    "write_manifest",
]
