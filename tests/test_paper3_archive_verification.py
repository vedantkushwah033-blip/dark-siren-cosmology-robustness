"""Tests for the Paper 3 archival verifier.

These tests are read-only: they reconstruct the verifier's report from the
already-committed 200-replicate archive without writing files into it.
"""
import importlib.util
from pathlib import Path

ROOT = Path(__file__).parents[1]
SCRIPT = ROOT / "scripts" / "verify_paper3_exact_latent_archive.py"
spec = importlib.util.spec_from_file_location("paper3_verify", SCRIPT)
m = importlib.util.module_from_spec(spec)
spec.loader.exec_module(m)

ARCHIVE_200 = ROOT / "artifacts" / "paper3_exact_latent_20261207"


def test_existing_200_replicate_archive_passes_all_checks():
    report = m.verify_archive(ARCHIVE_200, 200, 20261207, 100000, write_report=False)
    failed = [c for c in report["checks"] if not c["passed"]]
    assert report["status"] == "PASS", failed
    assert report["checks_total"] == 31
    assert report["event_rows"] == 200 * 4
    assert report["galaxy_rows"] > 0


def test_wrong_replicate_count_is_detected():
    report = m.verify_archive(ARCHIVE_200, 201, 20261207, 100000, write_report=False)
    assert report["status"] == "FAIL"
    names = {c["name"] for c in report["checks"] if not c["passed"]}
    assert "summary_replicates" in names


def test_wrong_seed_is_detected():
    report = m.verify_archive(ARCHIVE_200, 200, 999, 100000, write_report=False)
    assert report["status"] == "FAIL"
    names = {c["name"] for c in report["checks"] if not c["passed"]}
    assert "summary_seed" in names


def test_missing_directory_is_detected(tmp_path):
    report = m.verify_archive(tmp_path / "does_not_exist", 10, 1, 1000, write_report=False)
    assert report["status"] == "FAIL"
    assert report["checks"][0]["name"] == "directory_exists"
