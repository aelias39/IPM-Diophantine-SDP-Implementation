"""Verify measured source archives without confusing them with today's code."""

import hashlib
from pathlib import Path
import zipfile


def verify_sources(root, hashes, archive_path):
    """Check every recorded hash, and separately report working-tree differences.

    Reorganizing files or changing a CLI default must not invalidate a historical
    source snapshot. Conversely, a changed snapshot must never pass verification
    just because the current working tree happens to contain matching code.
    """
    root = Path(root).resolve()
    changed = []
    with zipfile.ZipFile(archive_path) as archive:
        for original_name, expected in hashes.items():
            name = original_name.replace("\\", "/")
            working_path = (root / name).resolve()
            if not working_path.is_relative_to(root):
                raise ValueError(f"Source path outside repository: {name}")
            if hashlib.sha256(archive.read(name)).hexdigest() != expected:
                raise ValueError(f"Measured source archive changed: {name}")
            if (not working_path.is_file() or
                    hashlib.sha256(working_path.read_bytes()).hexdigest() != expected):
                changed.append(name)
    return {"archived_source_hashes_match": True,
            "measured_source_hashes_match": not changed,
            "working_source_differences": changed}
