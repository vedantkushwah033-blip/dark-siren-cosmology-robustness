"""Helpers for the per-cell pipeline tests. Every run goes through real subprocesses."""
from __future__ import annotations

import hashlib
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
SCRIPTS = REPO / "scripts"
SRC = REPO / "src"
RUNNER = SCRIPTS / "run_quadratic_five_arm_replicates.py"
AUDITOR = SCRIPTS / "audit_quadratic_five_arm_replicates.py"
ARMS = ("A_catalogue_only", "B_parent_oracle", "C_known_probability_ipw", "D_map_plugin_ipw",
        "E_uncertainty_integrated_ipw")

# 2 replicates x 2 curvatures x 1 validation size x 5 arms = 20 cells.
DESIGN_STD = dict(gammas="-1,1", validation_sizes="60", validation_frame="100", h0_min="30", h0_max="110")
# 2 replicates x 1 curvature x 1 size x 5 arms = 10 cells.
DESIGN_MINI = dict(gammas="1", validation_sizes="60", validation_frame="80", h0_min="30", h0_max="110")
# Two validation sizes in one block: 20 cells.
DESIGN_SIZES = dict(gammas="1", validation_sizes="60,90", validation_frame="100", h0_min="30", h0_max="110")
# Narrow prior: some cells peak at the support boundary (the frozen SUPPORT_BOUNDARY_MODE rule fires).
DESIGN_MIXED = dict(gammas="1", validation_sizes="60", validation_frame="80", h0_min="60", h0_max="80")
MIXED_RULES = "SUPPORT_BOUNDARY_MODE"


def fault(stage: str, action: str = "raise", exception: str = "RuntimeError", max_attempt: int | None = None,
          **match) -> dict:
    spec = {"stage": stage, "action": action, "match": match}
    if action == "raise":
        spec["exception"] = exception
    if max_attempt is not None:
        spec["max_attempt"] = max_attempt
    return spec


def make_env(faults=None, src: Path = SRC, extra: dict | None = None) -> dict:
    env = dict(os.environ)
    env["PYTHONPATH"] = str(src) + (os.pathsep + env["PYTHONPATH"] if env.get("PYTHONPATH") else "")
    for name in [n for n in env if n.startswith("DSR_TEST_")]:  # never inherit ambient test controls
        del env[name]
    if faults:
        env["DSR_TEST_FAULT_INJECTION"] = json.dumps(list(faults))
    env.update(extra or {})
    return env


def runner_args(out: Path, design: dict, *, master_seed: int = 20261121, replicates: int = 2, workers: int = 2,
                resume: bool = False, rules: str = "", extra=()) -> list:
    args = [sys.executable, str(RUNNER), "--execution-mode", "cell", "--workers", str(workers),
            "--master-seed", str(master_seed), "--replicates", str(replicates), f"--gammas={design['gammas']}",
            "--n-parent", "300", "--n-detected", "4", "--validation-frame", design["validation_frame"],
            "--validation-sizes", design["validation_sizes"], "--h0-prior-min", design["h0_min"],
            "--h0-prior-max", design["h0_max"], "--h0-points", "41", "--quadrature-order", "3",
            "--prior-predictive-h0", "--retry-backoff", "0", "--output-dir", str(out)]
    if rules:
        args += ["--non-evaluable-rules", rules]
    if resume:
        args.append("--resume")
    return args + list(extra)


def run_runner(out: Path, design: dict, *, faults=None, src: Path = SRC, timeout: int = 900, env_extra=None,
               script: Path | None = None, **kwargs) -> subprocess.CompletedProcess:
    args = runner_args(out, design, **kwargs)
    if (faults or any(k.startswith("DSR_TEST_") for k in (env_extra or {}))) \
            and "--allow-fault-injection" not in args:
        args.append("--allow-fault-injection")  # test-only controls always need the explicit opt-in
    if script is not None:
        args[1] = str(script)
    return subprocess.run(args, capture_output=True, text=True, timeout=timeout,
                          env=make_env(faults, src, env_extra))


def run_audit(out: Path, *flags: str, timeout: int = 900, env_extra=None) -> subprocess.CompletedProcess:
    return subprocess.run([sys.executable, str(AUDITOR), str(out), *flags], capture_output=True, text=True,
                          timeout=timeout, env=make_env(extra=env_extra))


def audit_json(proc: subprocess.CompletedProcess) -> dict:
    assert proc.returncode == 0, proc.stderr[-2000:]
    return json.loads(proc.stdout)


def checkpoint(out: Path) -> dict:
    return json.loads((Path(out) / "cell_lifecycle_checkpoint.json").read_text())


def ledger(out: Path) -> dict:
    return {row["cell_id"]: row for row in checkpoint(out)["cell_ledger"]}


def statuses(out: Path) -> dict:
    return {cid: row["status"] for cid, row in ledger(out).items()}


def attempt_events(out: Path) -> list:
    path = Path(out) / "attempt_log.jsonl"
    return [json.loads(line) for line in path.read_text().splitlines() if line] if path.exists() else []


def events_for(out: Path, cell_id: str, event: str | None = None) -> list:
    return [e for e in attempt_events(out) if e["cell_id"] == cell_id and (event is None or e["event"] == event)]


def cell_id(replicate: int, gamma: float, size: int, arm: str) -> str:
    block = f"rep{replicate:03d}_g{gamma:+g}".replace("+", "p").replace("-", "m")
    return f"{block}_n{size}_{arm}"


def bundle(out: Path, cid: str) -> dict:
    directory = Path(out) / "cells" / cid
    return {p.name: p.read_bytes() for p in sorted(directory.iterdir())}


def normalized_result(out: Path, cid: str) -> dict:
    """The parsed cell result without the test-only fault-injection flag."""
    result = json.loads((Path(out) / "cells" / cid / "cell_result.json").read_text())
    result.pop("fault_injection_active")
    return result


def assert_cells_identical(first: Path, second: Path, cell_ids, *, ignore_fault_flag: bool = False) -> None:
    for cid in cell_ids:
        a, b = bundle(first, cid), bundle(second, cid)
        assert a.keys() == b.keys(), cid
        assert a["log_likelihood.npz"] == b["log_likelihood.npz"], f"{cid}: likelihood bytes differ"
        if ignore_fault_flag:
            assert normalized_result(first, cid) == normalized_result(second, cid), cid
        else:
            assert a == b, f"{cid}: bundle bytes differ"


def copy_run(src: Path, dst: Path) -> Path:
    shutil.copytree(src, dst, symlinks=False)
    return dst


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def rewrite_json(path: Path, mutate) -> None:
    value = json.loads(Path(path).read_text())
    mutate(value)
    Path(path).write_text(json.dumps(value, indent=2, sort_keys=True) + "\n")


def canonical_sha(value) -> str:
    return hashlib.sha256(json.dumps(value, sort_keys=True, separators=(",", ":"),
                                     allow_nan=False).encode("utf-8")).hexdigest()


def refresh_checkpoint_plan_hash(out: Path) -> None:
    """Recompute the plan hash after editing the plan (what a coordinated forger would do)."""
    def mutate(value):
        value["plan_sha256"] = canonical_sha(value["planned_cells"])
    rewrite_json(Path(out) / "cell_lifecycle_checkpoint.json", mutate)


def refresh_aggregate_manifest(out: Path) -> None:
    """Recompute every aggregate-manifest hash (a refreshed-hash attack on the exports)."""
    out = Path(out)
    manifest = json.loads((out / "manifest.json").read_text())
    files = sorted(p for p in out.rglob("*") if p.is_file() and p.name != "manifest.json"
                   and not p.name.endswith(".lock") and ".staging" not in p.parts)
    manifest["file_count"] = len(files)
    manifest["files"] = {str(p.relative_to(out)): {"bytes": p.stat().st_size, "sha256": sha256_bytes(p.read_bytes())}
                         for p in files}
    (out / "manifest.json").write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n")


def rechain_journal(out: Path, mutate) -> None:
    """Rewrite the attempt log and recompute its whole hash chain (what an insider with write access can do).

    ``mutate`` receives the list of entry bodies (without chain fields) and returns the new list.
    """
    path = Path(out) / "attempt_log.jsonl"
    bodies = [{k: v for k, v in json.loads(line).items() if k not in ("seq", "prev_sha256", "entry_sha256")}
              for line in path.read_text().splitlines() if line]
    previous, lines = "0" * 64, []
    for seq, body in enumerate(mutate(bodies)):
        entry = dict(body, seq=seq, prev_sha256=previous)
        entry["entry_sha256"] = canonical_sha(entry)
        previous = entry["entry_sha256"]
        lines.append(json.dumps(entry, sort_keys=True, separators=(",", ":"), allow_nan=False))
    path.write_text("\n".join(lines) + "\n")


def default_signals() -> None:
    """preexec_fn for children that must receive SIGINT normally even if the test session was launched as a
    background job (a non-interactive shell starts those with SIGINT ignored, which Python then honours)."""
    import signal
    signal.signal(signal.SIGINT, signal.SIG_DFL)  # exec then lets the new interpreter install its handler
