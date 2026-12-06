#!/usr/bin/env python3
"""Verify a Paper 3 exact-shared-latent PPP archive is complete and consistent.

This is a *provenance* check, not a re-run of the experiment.  It confirms that
every expected file exists, that the manifest hashes match the archived files,
that the replicate/summary counts agree with the requested configuration, that
the gzip catalogues are readable, and that the Monte Carlo identity check
passed.  It writes a deterministic validation report plus a SHA256SUMS file.

Exit code 0 only when every check passes.
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import math
import sys
from pathlib import Path

import pandas as pd

EXPECTED_FILES = [
    "paper3_exact_latent_galaxies.csv.gz",
    "paper3_exact_latent_events.csv.gz",
    "paper3_exact_latent_replicates.csv",
    "paper3_exact_latent_first_posterior.json",
    "paper3_exact_latent_mc_check.json",
    "paper3_exact_latent_summary.json",
    "paper3_exact_latent_manifest.json",
]

ARMS = ("exact_shared_latent", "independent_intensity_approx")


TEXT_SUFFIXES = {".csv", ".json", ".txt", ".md"}


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256(path: Path, *, normalize_newlines: bool = False) -> str:
    """SHA-256 of a file.

    When ``normalize_newlines`` is true, CRLF is folded to LF before hashing.
    This matters because ``core.autocrlf=true`` rewrites text files on Windows
    checkouts; the manifest hashes were recorded on LF (Linux CI) bytes.
    """
    data = path.read_bytes()
    if normalize_newlines or path.suffix.lower() in TEXT_SUFFIXES:
        data = data.replace(b"\r\n", b"\n")
    return sha256_bytes(data)


def manifest_hash_matches(path: Path, expected: str | None) -> tuple[bool, str, str]:
    """Return (matches, raw_hash, newline_normalized_hash).

    A manifest recorded on LF bytes must still validate after a CRLF checkout,
    so either representation is accepted.
    """
    data = path.read_bytes()
    raw = sha256_bytes(data)
    norm = sha256_bytes(data.replace(b"\r\n", b"\n"))
    return expected in (raw, norm), raw, norm


def gzip_row_count(path: Path) -> int:
    """Number of data rows (excludes the header) in a gzipped CSV."""
    with gzip.open(path, "rt", encoding="utf-8", newline="") as fh:
        first = fh.readline()
        if not first:
            return 0
        return sum(1 for _ in fh)


def _check(checks: list[dict], name: str, ok: bool, detail: str) -> None:
    checks.append({"name": name, "passed": bool(ok), "detail": detail})


def verify_archive(
    directory: Path,
    replicates: int,
    seed: int,
    mc_draws: int,
    *,
    n_events: int = 4,
    write_report: bool = True,
) -> dict:
    checks: list[dict] = []
    directory = Path(directory)

    _check(checks, "directory_exists", directory.is_dir(), str(directory))
    if not directory.is_dir():
        return _report(directory, replicate_count=None, checks=checks, write=write_report)

    present = sorted(p.name for p in directory.iterdir() if p.is_file())
    _check(checks, "directory_not_empty", len(present) > 0, f"{len(present)} files")
    _check(
        checks,
        "expected_files_present",
        all(name in present for name in EXPECTED_FILES),
        "missing=" + ",".join(n for n in EXPECTED_FILES if n not in present),
    )
    for name in EXPECTED_FILES:
        path = directory / name
        _check(checks, f"nonempty:{name}", path.is_file() and path.stat().st_size > 0,
               f"{path.stat().st_size} bytes" if path.is_file() else "absent")

    summary_path = directory / "paper3_exact_latent_summary.json"
    manifest_path = directory / "paper3_exact_latent_manifest.json"
    if not (summary_path.is_file() and manifest_path.is_file()):
        return _report(directory, replicate_count=None, checks=checks, write=write_report)

    summary = json.loads(summary_path.read_text(encoding="utf-8"))
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))

    _check(checks, "summary_replicates", int(summary.get("replicates", -1)) == replicates,
           f"summary={summary.get('replicates')} requested={replicates}")
    _check(checks, "summary_seed", int(summary.get("seed", -1)) == seed,
           f"summary={summary.get('seed')} requested={seed}")
    _check(checks, "summary_n_events", int(summary.get("n_events", -1)) == n_events,
           f"summary={summary.get('n_events')} expected={n_events}")

    # Manifest hashes must match the archived bytes (raw, or LF-normalized
    # after a Windows CRLF checkout).
    for key, filename in (
        ("replicate_csv_sha256", "paper3_exact_latent_replicates.csv"),
        ("summary_sha256", "paper3_exact_latent_summary.json"),
    ):
        ok, raw, norm = manifest_hash_matches(directory / filename, manifest.get(key))
        _check(checks, f"manifest_{key}", ok,
               f"raw={raw} lf={norm} manifest={manifest.get(key)}")

    # Replicate table structure and finiteness.
    rep = pd.read_csv(directory / "paper3_exact_latent_replicates.csv")
    _check(checks, "replicate_rows", len(rep) == replicates, f"rows={len(rep)} expected={replicates}")
    if "replicate" in rep.columns:
        ids = sorted(int(x) for x in rep["replicate"].tolist())
        _check(checks, "replicate_ids_complete", ids == list(range(replicates)),
               f"min={ids[0] if ids else None} max={ids[-1] if ids else None}")
    numeric_cols = [c for c in rep.columns if c.endswith(("_median", "_lo68", "_hi68", "_lo95", "_hi95"))]
    bad = {c: int(rep[c].isna().sum()) for c in numeric_cols if rep[c].isna().any()}
    _check(checks, "replicate_numeric_finite", len(bad) == 0, f"nan_counts={bad}")
    for arm in ARMS:
        if f"{arm}_median" in rep.columns:
            meds = rep[f"{arm}_median"].to_numpy()
            _check(checks, f"finite_{arm}_median", bool(pd.notna(meds).all()),
                   f"n={len(meds)}")
            ordered = (rep[f"{arm}_lo68"] <= rep[f"{arm}_median"]) & (
                rep[f"{arm}_median"] <= rep[f"{arm}_hi68"])
            _check(checks, f"interval_ordered_{arm}_68", bool(ordered.all()),
                   f"violations={int((~ordered).sum())}")

    # Raw catalogue readability and expected event count.
    events_rows = gzip_row_count(directory / "paper3_exact_latent_events.csv.gz")
    galaxy_rows = gzip_row_count(directory / "paper3_exact_latent_galaxies.csv.gz")
    _check(checks, "events_rows", events_rows == replicates * n_events,
           f"rows={events_rows} expected={replicates * n_events}")
    _check(checks, "galaxy_rows_positive", galaxy_rows > 0, f"rows={galaxy_rows}")

    # Posterior normalisation and Monte Carlo identity check.
    first = json.loads((directory / "paper3_exact_latent_first_posterior.json").read_text(encoding="utf-8"))
    for arm in ARMS:
        post = first.get("fit", {}).get(arm, {}).get("posterior")
        if post is None:
            _check(checks, f"posterior_present_{arm}", False, "missing")
            continue
        total = float(sum(post))
        _check(checks, f"posterior_normalized_{arm}", abs(total - 1.0) < 1e-6,
               f"sum={total!r}")
        _check(checks, f"posterior_nonnegative_{arm}", all(float(x) >= 0 for x in post),
               f"min={min(post)!r}")

    mc = json.loads((directory / "paper3_exact_latent_mc_check.json").read_text(encoding="utf-8"))
    _check(checks, "mc_draws", int(mc.get("draws", -1)) == mc_draws,
           f"mc={mc.get('draws')} requested={mc_draws}")
    z = mc.get("z_score")
    _check(checks, "mc_z_score", z is not None and abs(float(z)) < 5.0, f"z={z}")
    rel = mc.get("relative_difference")
    _check(checks, "mc_relative_difference", rel is not None and abs(float(rel)) < 0.05,
           f"rel={rel}")

    return _report(directory, replicate_count=len(rep), checks=checks, write=write_report,
                   extra={"galaxy_rows": galaxy_rows, "event_rows": events_rows})


def _report(directory: Path, replicate_count, checks, *, write: bool, extra=None) -> dict:
    passed = all(c["passed"] for c in checks)
    report = {
        "status": "PASS" if passed else "FAIL",
        "replicate_count": replicate_count,
        "checks_passed": sum(1 for c in checks if c["passed"]),
        "checks_total": len(checks),
        "checks": checks,
    }
    if extra:
        report.update(extra)
    if write and directory.is_dir():
        report["file_sha256"] = {
            name: sha256(directory / name) for name in EXPECTED_FILES if (directory / name).is_file()
        }
        (directory / "paper3_exact_latent_archive_validation.json").write_text(
            json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        lines = [f"{h}  {name}" for name, h in report["file_sha256"].items()]
        (directory / "SHA256SUMS.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
    return report


def main(argv=None) -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--dir", type=Path, required=True)
    parser.add_argument("--replicates", type=int, required=True)
    parser.add_argument("--seed", type=int, required=True)
    parser.add_argument("--mc-draws", type=int, required=True)
    parser.add_argument("--n-events", type=int, default=4)
    parser.add_argument("--no-write", action="store_true")
    args = parser.parse_args(argv)

    report = verify_archive(
        args.dir, args.replicates, args.seed, args.mc_draws,
        n_events=args.n_events, write_report=not args.no_write,
    )
    for check in report["checks"]:
        flag = "PASS" if check["passed"] else "FAIL"
        print(f"[{flag}] {check['name']}: {check['detail']}")
    print(f"\nSTATUS={report['status']} "
          f"({report['checks_passed']}/{report['checks_total']} checks passed)")
    return 0 if report["status"] == "PASS" else 1


if __name__ == "__main__":
    sys.exit(main())
