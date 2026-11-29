"""Historical source verification must survive moves without accepting tampering."""

import hashlib
import zipfile

import pytest

from benchmarks.artifact_sources import verify_sources


def test_archive_survives_working_tree_reorganization(tmp_path):
    original = b"measured code"
    path = tmp_path / "source.zip"
    with zipfile.ZipFile(path, "w") as archive:
        archive.writestr("benchmarks/old_script.py", original)
    check = verify_sources(tmp_path, {"benchmarks/old_script.py": hashlib.sha256(original).hexdigest()}, path)
    assert check["archived_source_hashes_match"]
    assert not check["measured_source_hashes_match"]
    assert check["working_source_differences"] == ["benchmarks/old_script.py"]


def test_tampered_archive_rejected_even_when_live_source_matches(tmp_path):
    original = b"measured code"
    (tmp_path / "solver.py").write_bytes(original)
    path = tmp_path / "source.zip"
    with zipfile.ZipFile(path, "w") as archive:
        archive.writestr("solver.py", b"changed code")
    with pytest.raises(ValueError, match="archive changed"):
        verify_sources(tmp_path, {"solver.py": hashlib.sha256(original).hexdigest()}, path)


def test_missing_archived_source_rejected(tmp_path):
    path = tmp_path / "source.zip"
    with zipfile.ZipFile(path, "w"):
        pass
    with pytest.raises(KeyError):
        verify_sources(tmp_path, {"missing.py": "unused"}, path)
