"""Independent audit of paired quadratic-logit five-arm replicate orchestration.

This file does not import the multi-replicate runner. It checks the aggregate
manifest, planned-cell/ledger reconciliation, deterministic seeds, child audit
reports, cross-curvature shared inputs, nested validation samples, and
reconstructs all aggregate metrics and paired contrasts.

Runs created with ``--execution-mode cell`` are audited by ``_audit_cell_mode``:
the expected plan is rebuilt from the frozen design (and, when supplied, an
EXTERNAL trust anchor: ``--expected-plan-sha256`` / ``--expected-design-sha256``
recorded outside the run directory), every committed cell is re-audited from the
raw shared inputs, and the lifecycle ledger, attempt-log chain, cell directories
and exported tables must agree. ``--mode final`` is strict (no unaccounted
cells); ``--mode snapshot`` audits an incomplete or in-flight run without ever
accepting an unaccounted cell as complete.
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import os
import sys
import tempfile
from datetime import datetime
from pathlib import Path, PurePosixPath

import numpy as np
import pandas as pd

ARMS=[
    "A_catalogue_only","B_parent_oracle","C_known_probability_ipw",
    "D_map_plugin_ipw","E_uncertainty_integrated_ipw",
]


REFERENCE_ARMS=("A_catalogue_only","C_known_probability_ipw")
SUPPORTED_NON_EVALUABLE_RULES=frozenset({"SUPPORT_BOUNDARY_MODE"})
FORBIDDEN_NON_EVALUABLE_RULES=frozenset({"PREDECLARED_WEIGHT_INSTABILITY","NONFINITE_LIKELIHOOD",
    "INVALID_POSTERIOR_NORMALIZATION"})
REASONS={
    "SUCCESS":frozenset({""}),
    "FAILED":frozenset({"CHILD_PROCESS_ERROR","CHILD_AUDIT_FAILED","DATA_INTEGRITY_FAILURE"}),
    "NOT_RUN":frozenset({"RUN_NOT_STARTED","RUN_INTERRUPTED","UPSTREAM_FAILURE","NOT_SCHEDULED"}),
}
ATTEMPT_GENESIS="0"*64
ATTEMPT_EVENTS=frozenset({"attempt_started","attempt_failed","retry_scheduled","attempt_succeeded","committed",
    "adopted","quarantined","run_recovered","recovered_after_failure","fault_injection_enabled"})


def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _same_series(left: pd.Series, right: pd.Series) -> bool:
    """Compare CSV/JSON values without false failures from float text round-trips."""
    if pd.api.types.is_bool_dtype(left.dtype) or pd.api.types.is_bool_dtype(right.dtype):
        return left.fillna(False).astype(bool).equals(right.fillna(False).astype(bool))
    if pd.api.types.is_numeric_dtype(left.dtype) and pd.api.types.is_numeric_dtype(right.dtype):
        return bool(np.allclose(
            pd.to_numeric(left, errors="coerce").to_numpy(float),
            pd.to_numeric(right, errors="coerce").to_numpy(float),
            rtol=0.0, atol=1e-12, equal_nan=True,
        ))
    left_text=left.astype("object").where(left.notna(),"").astype(str)
    right_text=right.astype("object").where(right.notna(),"").astype(str)
    return left_text.equals(right_text)


def _seed(master: int, replicate: int, stream: int) -> int:
    return int(np.random.SeedSequence([master,replicate,stream]).generate_state(1,dtype=np.uint32)[0])


def _h0_truth(master: int, replicate: int, prior_min: float, prior_max: float) -> tuple[int, float]:
    if not np.isfinite(prior_min) or not np.isfinite(prior_max) or prior_min >= prior_max:
        raise ValueError("H0 prior bounds must be finite and increasing")
    seed=_seed(master,replicate,2)
    truth=float(np.random.default_rng(seed).uniform(prior_min,prior_max))
    return seed,truth


def _expected_contrasts(summaries: pd.DataFrame) -> pd.DataFrame:
    rows=[]
    for (rep,gamma,nval),group in summaries.groupby(["replicate","gamma","validation_size"],sort=True):
        by_arm={str(r.arm):r for r in group.itertuples(index=False)}
        for arm in ARMS[1:]:
            for ref in REFERENCE_ARMS:
                # A pair needs only its two participating arms, both SUCCESS and audited.
                if not all(a in by_arm and by_arm[a].status=="SUCCESS"
                           and getattr(by_arm[a],"audit_status","PASS")=="PASS" for a in (arm,ref)):
                    continue
                x,y=by_arm[arm],by_arm[ref]
                rows.append({"replicate":int(rep),"gamma":float(gamma),"validation_size":int(nval),
                    "arm":arm,"reference_arm":ref,
                    "median_error_difference":float(x.median_error-y.median_error),
                    "absolute_error_difference":float(abs(x.median_error)-abs(y.median_error)),
                    "squared_error_difference":float(x.median_error**2-y.median_error**2),
                    "coverage_68_difference":int(x.q16<=x.h0_true<=x.q84)-int(y.q16<=y.h0_true<=y.q84)})
    return pd.DataFrame(rows,columns=["replicate","gamma","validation_size","arm","reference_arm",
        "median_error_difference","absolute_error_difference","squared_error_difference","coverage_68_difference"])


def _expected_aggregate(summaries: pd.DataFrame, ledger: pd.DataFrame,
                        replicates: int, max_abs_error: float,
                        max_interval_width: float = 40.0) -> pd.DataFrame:
    rows=[]
    for (gamma,nval),_ in ledger.groupby(["gamma","validation_size"],sort=True):
        for arm in ARMS:
            arm_ledger=ledger[(ledger.gamma==gamma)&(ledger.validation_size==nval)
                &(ledger.arm==arm)]
            lifecycle_counts=arm_ledger.status.value_counts().to_dict()
            g=summaries[(summaries.gamma==gamma)&(summaries.validation_size==nval)
                &(summaries.arm==arm)&(summaries.status=="SUCCESS")]
            errors=g.median_error.to_numpy(float)
            widths=(g.q84-g.q16).to_numpy(float)
            covered=((g.q16.to_numpy(float)<=g.h0_true.to_numpy(float))
                &(g.h0_true.to_numpy(float)<=g.q84.to_numpy(float)))
            failures=replicates-len(g)
            rows.append({"gamma":float(gamma),"validation_size":int(nval),"arm":arm,
                "planned_replicates":replicates,"successful_replicates":len(g),
                "non_evaluable_replicates":int(lifecycle_counts.get("NON_EVALUABLE",0)),
                "failed_replicates":int(lifecycle_counts.get("FAILED",0)),
                "not_run_replicates":int(lifecycle_counts.get("NOT_RUN",0)),
                "failed_or_non_evaluable":failures,
                "success_only_bias":float(errors.mean()) if len(errors) else np.nan,
                "success_only_rmse":float(np.sqrt(np.mean(errors**2))) if len(errors) else np.nan,
                "success_only_68pct_coverage":float(covered.mean()) if len(covered) else np.nan,
                "success_only_mean_68pct_width":float(widths.mean()) if len(widths) else np.nan,
                "failure_inclusive_rmse_lower":float(np.sqrt(np.sum(errors**2)/replicates)),
                "failure_inclusive_rmse_upper":float(np.sqrt((np.sum(errors**2)+failures*max_abs_error**2)/replicates)),
                "failure_inclusive_coverage_lower":float(np.sum(covered)/replicates),
                "failure_inclusive_coverage_upper":float((np.sum(covered)+failures)/replicates),
                "failure_inclusive_width_lower":float(np.sum(widths)/replicates),
                "failure_inclusive_width_upper":float((np.sum(widths)+failures*max_interval_width)/replicates)})
    return pd.DataFrame(rows)


def _assert_frame_equal(left: pd.DataFrame,right: pd.DataFrame,label: str) -> None:
    try:
        pd.testing.assert_frame_equal(left.reset_index(drop=True),right.reset_index(drop=True),
            check_dtype=False,check_exact=True)
    except AssertionError as exc:
        raise AssertionError(f"paired input mismatch: {label}: {exc}") from exc


def _canonical_sha(value) -> str:
    return hashlib.sha256(json.dumps(value,sort_keys=True,separators=(",",":"),allow_nan=False).encode("utf-8")).hexdigest()


def _fail(message: str):
    raise AssertionError(message)


def _inputs_dir_name(replicate: int, gamma: float) -> str:
    return f"rep{int(replicate):03d}_g{float(gamma):+g}".replace("+","p").replace("-","m")


def _load_cell_auditor():
    name="_dsr_cell_auditor"
    if name in sys.modules:
        return sys.modules[name]
    spec=importlib.util.spec_from_file_location(name,Path(__file__).with_name("audit_quadratic_five_arm_cell.py"))
    module=importlib.util.module_from_spec(spec)
    sys.modules[name]=module
    spec.loader.exec_module(module)
    return module


def _protocol_rules(design: dict) -> tuple:
    protocol=design["non_evaluable_protocol"]
    rules=tuple(protocol["enabled_rules"])
    if len(set(rules))!=len(rules):
        _fail("frozen NON_EVALUABLE protocol lists a rule twice")
    for rule in rules:
        if rule in FORBIDDEN_NON_EVALUABLE_RULES:
            _fail(f"frozen protocol enables {rule}, which may never produce NON_EVALUABLE")
        if rule not in SUPPORTED_NON_EVALUABLE_RULES:
            _fail(f"frozen protocol enables an unsupported rule: {rule}")
    return rules


def _expected_plan(design: dict, digests: dict) -> list:
    """Rebuild the planned cells from the frozen design alone (independent of the runner)."""
    master=int(design["master_seed"]); reps=int(design["replicates"])
    prior_min,prior_max=map(float,design["h0_prior_support"])
    predictive=design["h0_truth_mode"]=="prior_predictive_uniform"
    protocol_json=json.dumps({"version":design["non_evaluable_protocol"]["version"],
        "enabled_rules":sorted(design["non_evaluable_protocol"]["enabled_rules"])},sort_keys=True,separators=(",",":"))
    rows=[]
    for rep in range(reps):
        truth_seed,truth=_h0_truth(master,rep,prior_min,prior_max) if predictive else (-1,float(design["h0_true"]))
        for gamma in design["gammas"]:
            block=_inputs_dir_name(rep,gamma)
            for nval in design["validation_sizes"]:
                for arm in ARMS:
                    rows.append({"cell_id":f"{block}_n{nval}_{arm}","replicate":rep,"gamma":float(gamma),
                        "validation_size":int(nval),"arm":arm,
                        "analysis_seed":_seed(master,rep,0),"event_seed":_seed(master,rep,3),
                        "validation_seed":_seed(master,rep,1),"validation_sample_seed":_seed(master,rep,4),
                        "h0_truth_seed":truth_seed,"h0_true":truth,"master_seed":master,
                        "curvature_beta":float(design["curvature_beta"]),"prior_predictive_h0":predictive,
                        "n_parent":int(design["n_parent"]),"n_detected":int(design["n_detected"]),
                        "validation_frame":int(design["validation_frame"]),
                        "inclusion_model_degree":int(design["inclusion_model_degree"]),
                        "h0_prior_min":prior_min,"h0_prior_max":prior_max,"h0_points":int(design["h0_points"]),
                        "scott_multiplier":float(design["scott_multiplier"]),
                        "quadrature_order":int(design["quadrature_order"]),
                        "sigma_mpc":float(design["sigma_mpc"]),
                        "detection_threshold_mpc":float(design["detection_threshold_mpc"]),
                        "shared_inputs_sha256":digests[(rep,float(gamma))],
                        "non_evaluable_protocol_json":protocol_json,"execution_mode":"cell"})
    return rows


def _generation_params(row: dict, sizes: list) -> dict:
    return {"analysis_seed":int(row["analysis_seed"]),"event_seed":int(row["event_seed"]),
        "validation_seed":int(row["validation_seed"]),"validation_sample_seed":int(row["validation_sample_seed"]),
        "n_parent":int(row["n_parent"]),"n_detected":int(row["n_detected"]),
        "validation_frame":int(row["validation_frame"]),"validation_sizes":[int(n) for n in sizes],
        "h0_true":float(row["h0_true"]),"sigma_mpc":float(row["sigma_mpc"]),
        "detection_threshold_mpc":float(row["detection_threshold_mpc"]),
        "curvature_gamma":float(row["gamma"]),"curvature_beta":float(row["curvature_beta"])}


def _regenerated_digest(params: dict) -> str:
    """Regenerate one block's shared inputs from its seeds with the production generators."""
    from dark_siren_robustness.cell_execution import write_shared_inputs
    with tempfile.TemporaryDirectory(prefix="dsr-audit-regen-") as tmp:
        return write_shared_inputs(Path(tmp)/"inputs",params)


def _timestamp(value, label: str):
    if not isinstance(value,str) or not value:
        _fail(f"{label} must be a non-empty ISO-8601 timestamp")
    parsed=datetime.fromisoformat(value.replace("Z","+00:00"))
    if parsed.tzinfo is None or parsed.utcoffset() is None:
        _fail(f"{label} lacks a UTC offset")
    return parsed


def _reject_symlinks(root: Path) -> None:
    """A run is a closed directory tree: no link may point anywhere, least of all outside it."""
    for directory, directories, files in os.walk(root, followlinks=False):
        for name in directories + files:
            path=Path(directory)/name
            if path.is_symlink():
                _fail(f"run directory contains a symbolic link, which is never produced by a run: "
                      f"{path.relative_to(root)}")


def _require_inside(root: Path, relative) -> Path:
    """Resolve a manifest-listed path, refusing absolute paths, parent references and escapes."""
    if not isinstance(relative,str) or not relative or "\\" in relative \
            or PurePosixPath(relative).is_absolute() or ".." in PurePosixPath(relative).parts:
        _fail(f"aggregate manifest lists a path outside the run directory: {relative!r}")
    path=root/PurePosixPath(relative)
    resolved=path.resolve()
    if resolved!=root and root not in resolved.parents:
        _fail(f"aggregate manifest lists a path outside the run directory: {relative!r}")
    return path


def _read_anchor_file(path: Path, root: Path) -> tuple:
    """Read the plan/design hashes from an anchor file that must live OUTSIDE the audited run."""
    path=Path(path)
    if path.is_symlink() or not path.is_file():
        _fail(f"external anchor file is missing or not a regular file: {path}")
    resolved=path.resolve()
    if resolved==root or root in resolved.parents:
        _fail("the external anchor file lies inside the audited run directory, so it is not external")
    try:
        record=json.loads(path.read_text(encoding="utf-8"))
    except (OSError,ValueError) as exc:
        _fail(f"external anchor file is not valid JSON: {exc}")
    values=[]
    for key in ("plan_sha256","design_sha256"):
        value=record.get(key) if isinstance(record,dict) else None
        if not isinstance(value,str) or len(value)!=64 or any(c not in "0123456789abcdef" for c in value):
            _fail(f"external anchor file lacks a valid {key}")
        values.append(value)
    return tuple(values)


def _check_lifecycle_rows(ledger: list, declared_rules: frozenset, mode: str) -> dict:
    """Four-state invariants, implemented independently of the ledger library."""
    counts={"SUCCESS":0,"NON_EVALUABLE":0,"FAILED":0,"NOT_RUN":0}
    for row in ledger:
        status,audit_status,reason=str(row.get("status")),str(row.get("audit_status")),str(row.get("reason_code") or "")
        cid=row.get("cell_id")
        if status not in counts or audit_status not in {"PASS","NOT_PASS","NOT_RUN"}:
            _fail(f"{cid}: unknown lifecycle or audit status {status}/{audit_status}")
        allowed=declared_rules if status=="NON_EVALUABLE" else REASONS[status]
        if reason not in allowed:
            _fail(f"{cid}: reason {reason!r} is not allowed for {status}"
                  + (" (NON_EVALUABLE reasons must be declared in the frozen run configuration)"
                     if status=="NON_EVALUABLE" else ""))
        if status=="NON_EVALUABLE" and not reason:
            _fail(f"{cid}: NON_EVALUABLE requires a declared reason code")
        started,completed=row.get("started_at"),row.get("completed_at")
        if status in {"SUCCESS","NON_EVALUABLE"}:
            if audit_status!="PASS":
                _fail(f"{cid}: {status} requires an independent audit PASS")
            if row.get("audit_report_path")!=f"cells/{cid}/audit_report.json":
                _fail(f"{cid}: audit_report_path does not point at the cell's own report")
        elif status=="FAILED":
            if audit_status=="PASS":
                _fail(f"{cid}: FAILED cannot claim audit PASS")
            if not str(row.get("reason_detail") or "").strip():
                _fail(f"{cid}: FAILED cell must retain its error detail")
        else:
            if audit_status!="NOT_RUN":
                _fail(f"{cid}: NOT_RUN cell has audit status {audit_status}")
            if completed:
                _fail(f"{cid}: NOT_RUN cell has a completion timestamp")
            if started and reason not in {"RUN_NOT_STARTED","RUN_INTERRUPTED"}:
                _fail(f"{cid}: started NOT_RUN cell has reason {reason}")
            if mode=="final":
                _fail(f"{cid}: final run contains a cell that was never terminally accounted")
        if status!="NOT_RUN":
            start,end=_timestamp(started,f"{cid} started_at"),_timestamp(completed,f"{cid} completed_at")
            if end<start:
                _fail(f"{cid}: completed_at precedes started_at")
        for record in row.get("history",[]) or []:
            if record.get("status")!="FAILED" or status not in {"SUCCESS","NON_EVALUABLE"}:
                _fail(f"{cid}: only a superseded FAILED record may appear in history of a recovered cell")
            if _timestamp(record["superseded_at"],"superseded_at")<_timestamp(record["completed_at"],"history completed_at"):
                _fail(f"{cid}: failure superseded before it completed")
        counts[status]+=1
    return counts


def _read_attempt_log(path: Path, mode: str) -> list:
    if not path.is_file():
        _fail("attempt log is missing")
    data=path.read_bytes()
    if data and not data.endswith(b"\n"):
        if mode=="final":
            _fail("attempt log ends with a torn (incomplete) record in a final run")
        data=data[:data.rfind(b"\n")+1]
    entries=[json.loads(line) for line in data.decode("utf-8").split("\n") if line]
    previous=ATTEMPT_GENESIS
    for index,entry in enumerate(entries):
        body={k:v for k,v in entry.items() if k!="entry_sha256"}
        if entry.get("seq")!=index or entry.get("prev_sha256")!=previous or entry.get("entry_sha256")!=_canonical_sha(body):
            _fail(f"attempt log hash chain broken at entry {index}")
        if entry.get("event") not in ATTEMPT_EVENTS:
            _fail(f"attempt log contains an unknown event at entry {index}")
        previous=entry["entry_sha256"]
    return entries


BOUND_REPORT_FIELDS=("status","schema_version","cell_id","result_status","reason_code","cell_result_sha256",
    "log_likelihood_sha256","inputs_sha256","plan_cell_sha256")


def _report_matches(stored: dict, fresh: dict) -> bool:
    """A stored per-cell report must bind to exactly what a fresh independent audit finds.

    Identity and hash fields must be equal; the numerical-difference field is compared with a tolerance so a
    last-ulp difference between machines is not a false alarm. Newer diagnostic-only fields are not compared.
    """
    if any(stored.get(k)!=fresh.get(k) for k in BOUND_REPORT_FIELDS):
        return False
    a=float(stored.get("maximum_log_likelihood_absolute_difference",float("nan")))
    b=float(fresh["maximum_log_likelihood_absolute_difference"])
    return abs(a-b)<=1e-9*max(abs(a),abs(b))+1e-12


def _check_attempt_sequences(by_cell: dict) -> None:
    """Attempt numbering, retry announcements and commit attribution must be internally consistent.

    A new segment starts whenever attempt 1 starts again (a resume after an interruption, or a replay).
    Within a segment attempts are consecutive, every retry is announced by a retryable failure of the previous
    attempt, and a failure or commit is attributed to the attempt that actually ran.
    """
    for cid,events in by_cell.items():
        if cid=="__run__":
            continue
        segment=[]; expect_retry=None; announced=None
        for e in events:
            kind,att=e["event"],int(e["attempt"])
            if kind=="attempt_started":
                if att==1:
                    segment=[1]
                else:
                    if not segment or att!=segment[-1]+1:
                        _fail(f"{cid}: attempt {att} started out of sequence")
                    if announced!=att:
                        _fail(f"{cid}: attempt {att} started without a scheduled retry")
                    segment.append(att)
                expect_retry=None; announced=None
            elif kind=="attempt_failed":
                if not segment or att!=segment[-1]:
                    _fail(f"{cid}: failure attributed to attempt {att}, which was not the running attempt")
                expect_retry=None if e["detail"].get("terminal") else att+1
            elif kind=="retry_scheduled":
                if expect_retry!=att:
                    _fail(f"{cid}: retry {att} scheduled without a preceding retryable failure")
                announced=att; expect_retry=None
            elif kind=="committed":
                if not segment or att!=segment[-1]:
                    _fail(f"{cid}: commit attributed to attempt {att}, which was not the running attempt")
            if expect_retry is not None and kind not in {"attempt_failed","quarantined"}:
                _fail(f"{cid}: a retryable failure of attempt {expect_retry-1} was not followed by a retry")


def _check_attempt_history(entries: list, ledger: list, mode: str = "final") -> dict:
    by_cell={}
    for entry in entries:
        by_cell.setdefault(entry["cell_id"],[]).append(entry)
    _check_attempt_sequences(by_cell)
    code_changes=[e["detail"]["code_change"]["current"] for e in entries
        if e["event"]=="run_recovered" and "code_change" in e["detail"]]
    recovered=[]; unwitnessed=[]
    for row in ledger:
        cid,status=row["cell_id"],row["status"]
        events=by_cell.get(cid,[])
        names=[e["event"] for e in events]
        witnesses=names.count("committed")+names.count("adopted")
        if status in {"SUCCESS","NON_EVALUABLE"}:
            if "attempt_started" not in names and "adopted" not in names:
                _fail(f"{cid}: terminal cell has no attempt in the journal")
            if witnesses<1:
                # A crash between the ledger write and the journal "committed" event is a legitimate
                # interruption state that the next recovery pass repairs; it is never acceptable in a
                # final run, and a snapshot containing it is reported as not complete.
                if mode!="snapshot":
                    _fail(f"{cid}: terminal cell has no commit/adoption record in the attempt log")
                unwitnessed.append(cid)
        elif status=="FAILED":
            if "attempt_started" not in names:
                _fail(f"{cid}: FAILED cell has no attempt in the journal")
            if not any(e["event"]=="attempt_failed" and e["detail"].get("terminal") for e in events):
                _fail(f"{cid}: FAILED cell has no terminal failure record in the attempt log")
        else:
            if witnesses:
                _fail(f"{cid}: NOT_RUN cell has a commit/adoption record in the attempt log")
        if row.get("history"):
            if "recovered_after_failure" not in names:
                _fail(f"{cid}: ledger history records a superseded failure the attempt log never witnessed")
            recovered.append(cid)
        elif "recovered_after_failure" in names:
            _fail(f"{cid}: attempt log records a recovery but the ledger history is missing")
    unknown=set(by_cell)-{r["cell_id"] for r in ledger}-{"__run__"}
    if unknown-{c for c in unknown if all(e["event"]=="quarantined" for e in by_cell[c])}:
        _fail("attempt log references cells that are not in the plan")
    return {"entries":len(entries),"recovered_after_failure":sorted(recovered),"code_changes":code_changes,
            "unwitnessed_terminal":sorted(unwitnessed)}


def _pairs_expected(summaries: pd.DataFrame) -> pd.DataFrame:
    return _expected_contrasts(summaries)


def _expected_denominators(ledger: pd.DataFrame) -> pd.DataFrame:
    rows=[]
    for (gamma,nval),group in ledger.groupby(["gamma","validation_size"],sort=True):
        buckets={}
        for _,block in group.groupby("replicate",sort=True):
            by_arm={str(r["arm"]):r for r in block.to_dict("records")}
            for arm in ARMS[1:]:
                for ref in REFERENCE_ARMS:
                    pair=[by_arm[arm],by_arm[ref]]
                    if all(r["status"]=="SUCCESS" and r["audit_status"]=="PASS" for r in pair):
                        state="eligible_pairs"
                    else:
                        names={r["status"] for r in pair}
                        state=("excluded_failed" if "FAILED" in names else
                               "excluded_non_evaluable" if "NON_EVALUABLE" in names else "excluded_not_run")
                    bucket=buckets.setdefault((arm,ref),dict.fromkeys(
                        ("eligible_pairs","excluded_failed","excluded_non_evaluable","excluded_not_run"),0))
                    bucket[state]+=1
        for (arm,ref),bucket in buckets.items():
            rows.append({"gamma":float(gamma),"validation_size":int(nval),"arm":arm,"reference_arm":ref,
                "planned_pairs":sum(bucket.values()),**bucket})
    return pd.DataFrame(rows,columns=["gamma","validation_size","arm","reference_arm","planned_pairs",
        "eligible_pairs","excluded_failed","excluded_non_evaluable","excluded_not_run"])


def _compare_frames(left: pd.DataFrame, right: pd.DataFrame, keys: list, label: str) -> None:
    if len(left)!=len(right) or set(left.columns)!=set(right.columns):
        _fail(f"exported table {label} has the wrong shape or columns")
    if len(left)==0:
        return
    left=left.sort_values(keys).reset_index(drop=True); right=right[list(left.columns)].sort_values(keys).reset_index(drop=True)
    try:
        pd.testing.assert_frame_equal(left,right,check_dtype=False,check_exact=False,rtol=1e-10,atol=1e-12)
    except AssertionError as exc:
        raise AssertionError(f"exported table {label} differs from its independent reconstruction: {exc}") from exc


def _audit_cell_mode(root: Path, *, mode: str, trust_cell_reports: bool, regenerate_inputs: bool,
        allow_fault_injection: bool, allow_mixed_code: bool, reexecute_failed: bool,
        expected_plan_sha256: str|None, expected_design_sha256: str|None,
        require_external_anchor: bool, expected_journal_head_sha256: str|None=None) -> dict:
    cell_auditor=_load_cell_auditor()
    warnings=[]
    # --- trust anchors and the frozen design --------------------------------------------------
    provenance=json.loads((root/"run_provenance.json").read_text())
    design=provenance["design"]
    if _canonical_sha(design)!=provenance["design_sha256"]:
        _fail("run_provenance design hash does not match its design block")
    if expected_design_sha256 is not None and provenance["design_sha256"]!=expected_design_sha256:
        _fail("frozen design does not match the externally supplied design hash")
    rules=_protocol_rules(design)
    checkpoint=json.loads((root/"cell_lifecycle_checkpoint.json").read_text())
    if checkpoint.get("schema_version")!=1:
        _fail("unsupported cell lifecycle checkpoint schema")
    plan=checkpoint["planned_cells"]; ledger=checkpoint["cell_ledger"]
    if _canonical_sha(plan)!=checkpoint.get("plan_sha256"):
        _fail("immutable cell lifecycle plan hash mismatch")
    if provenance["plan_sha256"]!=checkpoint["plan_sha256"]:
        _fail("run provenance plan hash differs from the checkpoint plan hash")
    if expected_plan_sha256 is not None and checkpoint["plan_sha256"]!=expected_plan_sha256:
        _fail("checkpoint plan does not match the externally supplied plan hash")
    anchor=("plan+design" if expected_plan_sha256 and expected_design_sha256 else
            "plan" if expected_plan_sha256 else "design" if expected_design_sha256 else "none")
    if require_external_anchor and anchor=="none":
        _fail("an external trust anchor (--expected-plan-sha256 or --expected-design-sha256) is required")
    if anchor=="none":
        warnings.append("no external trust anchor supplied: a self-consistent rewrite of the design, plan, "
            "checkpoint and provenance together cannot be detected by this audit")
    config_path=root/"config.json"
    if config_path.is_file():
        config=json.loads(config_path.read_text())
        for key,value in design.items():
            if config.get(key)!=value:
                _fail(f"config.json disagrees with the frozen design at {key!r}")
    elif mode=="final":
        _fail("final run lacks config.json")
    sizes=[int(n) for n in design["validation_sizes"]]
    # --- expected plan, reconstructed from the design (seeds, identities, arms, input digests) --------
    blocks={}
    for row in plan:
        blocks.setdefault((int(row["replicate"]),float(row["gamma"])),row)
    expected_blocks={(rep,float(g)) for rep in range(int(design["replicates"])) for g in design["gammas"]}
    if set(blocks)!=expected_blocks:
        _fail("the checkpoint plan omits or invents replicate x gamma blocks")
    digests={key:str(row["shared_inputs_sha256"]) for key,row in blocks.items()}
    expected=_expected_plan(design,digests)
    if len(plan)!=len(expected) or len({r["cell_id"] for r in plan})!=len(plan):
        _fail("the checkpoint plan has missing, extra or duplicate cells relative to the frozen design")
    by_id={r["cell_id"]:r for r in plan}
    for row in expected:
        if by_id.get(row["cell_id"])!=row:
            _fail(f"planned cell {row['cell_id']} differs from the plan reconstructed from the frozen design")
    if _canonical_sha(expected)!=checkpoint["plan_sha256"] and [r["cell_id"] for r in plan]==[r["cell_id"] for r in expected]:
        _fail("reconstructed plan hash differs from the checkpoint plan hash")
    # --- lifecycle ledger ------------------------------------------------------------------------
    if [r["cell_id"] for r in ledger]!=[r["cell_id"] for r in plan]:
        _fail("ledger cell identities or order differ from the plan")
    for planned,row in zip(plan,ledger):
        for field,value in planned.items():
            if row.get(field)!=value:
                _fail(f"ledger row {row['cell_id']} differs from its plan at {field!r}")
    counts=_check_lifecycle_rows(ledger,frozenset(rules),mode)
    entries=_read_attempt_log(root/"attempt_log.jsonl",mode)
    journal_head=entries[-1]["entry_sha256"] if entries else ATTEMPT_GENESIS
    if expected_journal_head_sha256 is not None and journal_head!=expected_journal_head_sha256:
        _fail("attempt log head does not match the externally recorded journal head: the failure history was "
              "rewritten, truncated or extended after it was recorded")
    declared_faults=[e for e in entries if e["event"]=="fault_injection_enabled"]
    if declared_faults and not allow_fault_injection:
        _fail("the attempt log records that test-only fault injection was enabled during this run "
              f"({len(declared_faults)} declaration(s)); it cannot be audited as a genuine run")
    history=_check_attempt_history(entries,ledger,mode)
    if history["unwitnessed_terminal"]:
        warnings.append(f"{len(history['unwitnessed_terminal'])} terminal cell(s) have no commit record in the "
                        "attempt log (an interrupted run awaits recovery)")
    # --- on-disk state ---------------------------------------------------------------------------
    committed={r["cell_id"] for r in ledger if r["status"] in {"SUCCESS","NON_EVALUABLE"}}
    cell_dirs={p.name for p in (root/"cells").iterdir()} if (root/"cells").is_dir() else set()
    unplanned=cell_dirs-set(by_id)
    if unplanned or any(not (root/"cells"/name).is_dir() for name in cell_dirs):
        _fail(f"cells/ contains unplanned or non-directory entries: {sorted(unplanned)[:5]}")
    missing=committed-cell_dirs
    if missing:
        _fail(f"terminal cells lack their committed bundle: {sorted(missing)[:5]}")
    pending_adoption=sorted(cell_dirs-committed)
    if pending_adoption:
        if mode=="final":
            _fail(f"committed bundles exist for cells the ledger does not record as complete: {pending_adoption[:5]}")
        warnings.append(f"{len(pending_adoption)} committed bundle(s) await recovery adoption")
    stale=sorted(p.name for p in root.glob(".cell_lifecycle_checkpoint.json.*.tmp"))
    staging=sorted(p.name for p in (root/".staging").iterdir()) if (root/".staging").is_dir() else []
    if stale or staging:
        if mode=="final":
            _fail("final run has unrecovered temporary state: "+", ".join((stale+staging)[:5]))
        warnings.append("temporary/staging state present (an interrupted run awaits recovery)")
    # --- shared inputs: hash, DGP reconstruction, regeneration from seeds, cross-curvature pairing -------
    inputs_checked=0; regenerated=0; shared_by_block={}
    for key,row in sorted(blocks.items()):
        row=dict(row,_design_sizes=sizes)
        directory=root/"inputs"/_inputs_dir_name(*key)
        shared_by_block[key]=cell_auditor.audit_shared_inputs(directory,row)
        inputs_checked+=1
        if regenerate_inputs:
            if _regenerated_digest(_generation_params(row,sizes))!=row["shared_inputs_sha256"]:
                _fail(f"shared inputs do not regenerate from their seeds: {key}")
            regenerated+=1
    for rep in range(int(design["replicates"])):
        group=[(rep,float(g)) for g in design["gammas"]]
        base=root/"inputs"/_inputs_dir_name(*group[0])
        for other in group[1:]:
            directory=root/"inputs"/_inputs_dir_name(*other)
            for name,cols in (("truth/parent_truth.csv",["object_id","redshift"]),
                    ("observable/gw_events_observed.csv",None),("truth/gw_event_truth.csv",None),
                    ("truth/validation_frame_truth.csv",["frame_id","redshift"])):
                a=pd.read_csv(base/name,float_precision="round_trip"); b=pd.read_csv(directory/name,float_precision="round_trip")
                if cols: a,b=a[cols],b[cols]
                _assert_frame_equal(a,b,name)
            for n in sizes:
                a=pd.read_csv(base/f"observable/validation_n{n}.csv")[["validation_id","redshift"]]
                b=pd.read_csv(directory/f"observable/validation_n{n}.csv")[["validation_id","redshift"]]
                _assert_frame_equal(a,b,f"validation IDs/redshifts n={n}")
    # --- every committed cell, independently re-audited ------------------------------------------------
    frozen_code=provenance["code_sha256"]; allowed_code={frozen_code,*history["code_changes"]}
    results={}; reaudited=0; fault_flagged=[]
    for row in plan:
        cid=row["cell_id"]
        if cid not in committed:
            continue
        directory=root/"cells"/cid
        stored=json.loads((directory/"audit_report.json").read_text())
        result=json.loads((directory/"cell_result.json").read_text())
        if stored.get("status")!="PASS" or stored.get("cell_id")!=cid:
            _fail(f"{cid}: stored cell audit report is not a PASS for this cell")
        if stored.get("cell_result_sha256")!=hashlib.sha256((directory/"cell_result.json").read_bytes()).hexdigest():
            _fail(f"{cid}: stored audit report does not bind the committed cell result")
        if result["status"]!=next(r["status"] for r in ledger if r["cell_id"]==cid):
            _fail(f"{cid}: cell artifact status disagrees with the lifecycle ledger")
        if result.get("fault_injection_active"):
            if not allow_fault_injection:
                _fail(f"{cid}: cell was produced with test fault injection active")
            fault_flagged.append(cid)
        code=result["provenance"]["code_sha256"]
        if code not in allowed_code and not allow_mixed_code:
            _fail(f"{cid}: produced by source code that was never declared for this run")
        if code!=frozen_code and not allow_mixed_code and not history["code_changes"]:
            _fail(f"{cid}: code provenance differs from the frozen run code")
        if not trust_cell_reports:
            key=(int(row["replicate"]),float(row["gamma"]))
            try:
                fresh=cell_auditor.audit_cell(dict(row,_design_sizes=sizes),root/"inputs"/_inputs_dir_name(*key),directory,
                    allow_fault_injection=allow_fault_injection,shared=shared_by_block[key])
            except AssertionError as exc:  # AuditFailure and the shared reference checks: name the cell
                _fail(f"{cid}: independent re-audit rejected the committed cell: {exc}")
            except Exception as exc:  # damaged artifacts (truncated npz, missing keys, ...) are rejections too
                _fail(f"{cid}: independent re-audit could not process the committed cell: "
                      f"{type(exc).__name__}: {exc}")
            if not _report_matches(stored,fresh):
                _fail(f"{cid}: stored audit report differs from a fresh independent audit")
            reaudited+=1
        results[cid]=result
    if fault_flagged and not declared_faults:
        _fail("cells were produced under test fault injection that the attempt log never declared: "
              f"{sorted(fault_flagged)[:5]}")
    fault_injected=bool(declared_faults or fault_flagged)
    if fault_injected:
        warnings.append("this run used test-only fault injection: it is NOT eligible as confirmatory evidence")
    # --- FAILED cells: optional independent replay --------------------------------------------------
    replay={}
    if reexecute_failed:
        from dark_siren_robustness.cell_execution import NonEvaluableProtocol, execute_cell_to_directory
        protocol=NonEvaluableProtocol(enabled_rules=rules)
        for entry in ledger:
            if entry["status"]!="FAILED" or entry["reason_code"]=="DATA_INTEGRITY_FAILURE":
                continue
            row=by_id[entry["cell_id"]]; key=(int(row["replicate"]),float(row["gamma"]))
            with tempfile.TemporaryDirectory(prefix="dsr-replay-") as tmp:
                try:
                    execute_cell_to_directory(root/"inputs"/_inputs_dir_name(*key),row,protocol,Path(tmp)/"c")
                    cell_auditor.audit_cell(dict(row,_design_sizes=sizes),root/"inputs"/_inputs_dir_name(*key),
                        Path(tmp)/"c",allow_fault_injection=True,shared=shared_by_block[key])
                    replay[entry["cell_id"]]="WOULD_SUCCEED"
                except Exception:
                    replay[entry["cell_id"]]="FAILS_AGAIN"
        if "WOULD_SUCCEED" in replay.values():
            warnings.append("some FAILED cells replay successfully; their failures were not deterministic")
    # --- exported tables ----------------------------------------------------------------------------------
    exports_verified=False
    manifest_path=root/"manifest.json"
    if manifest_path.is_file():
        manifest=json.loads(manifest_path.read_text()); checked=0
        for rel,meta in manifest["files"].items():
            path=_require_inside(root,rel)
            if not path.is_file() or path.stat().st_size!=int(meta["bytes"]) or _sha(path)!=meta["sha256"]:
                _fail(f"aggregate manifest mismatch: {rel}")
            checked+=1
        listed=set(manifest["files"])
        on_disk={str(p.relative_to(root)).replace("\\","/") for p in root.rglob("*")
            if p.is_file() and p.name!="manifest.json" and not p.name.endswith(".lock") and ".staging" not in p.parts}
        if on_disk-listed:
            _fail(f"files exist that the aggregate manifest does not cover: {sorted(on_disk-listed)[:5]}")
        if checked!=int(manifest["file_count"]):
            _fail("aggregate manifest file count mismatch")
        ledger_df=pd.DataFrame(ledger)
        expected_status="PASS" if (ledger_df.status=="SUCCESS").all() and (ledger_df.audit_status=="PASS").all() else "INCOMPLETE"
        if manifest.get("status")!=expected_status or manifest.get("execution_mode")!="cell":
            _fail("aggregate manifest lifecycle status mismatch")
        if manifest.get("lifecycle_complete")!=bool(counts["NOT_RUN"]==0) or manifest.get("status_counts")!={k:v for k,v in sorted(counts.items()) if v}:
            _fail("aggregate manifest lifecycle accounting mismatch")
        csv=lambda name: pd.read_csv(root/name,float_precision="round_trip")
        planned_csv,ledger_csv=csv("planned_cells.csv"),csv("replicate_ledger.csv")
        if list(planned_csv.cell_id)!=[r["cell_id"] for r in plan] or list(ledger_csv.cell_id)!=[r["cell_id"] for r in ledger]:
            _fail("exported planned/ledger identities differ from the checkpoint")
        for frame,source,label in ((planned_csv,pd.DataFrame(plan),"planned_cells.csv"),
                (ledger_csv,pd.DataFrame([{k:v for k,v in dict(r,error=r.get("reason_detail","")).items() if k!="history"}|
                    ({"history_json":json.dumps(r["history"],sort_keys=True)} if r.get("history") else {})
                    for r in ledger]),"replicate_ledger.csv")):
            for column in source.columns:
                if column=="cell_id":
                    continue
                if column not in frame.columns or not _same_series(source.set_index("cell_id")[column],frame.set_index("cell_id")[column]):
                    _fail(f"exported {label} differs from the checkpoint at {column!r}")
        summary_rows=[]; diagnostic_rows=[]; evidence_rows=[]; audit_rows=[]
        plan_by_id=by_id
        for entry in ledger:
            cid=entry["cell_id"]
            if cid not in results:
                continue
            result=results[cid]; base={"replicate":int(entry["replicate"]),"gamma":float(entry["gamma"])}
            if entry["status"]=="SUCCESS":
                summary_rows.append({**base,"analysis_seed":plan_by_id[cid]["analysis_seed"],
                    "validation_seed":plan_by_id[cid]["validation_seed"],"status":"SUCCESS","audit_status":"PASS",
                    **{k:result["summary"][k] for k in ("validation_size","arm","h0_true","median_error",
                        "posterior_median","q025","q05","q16","q84","q95","q975")}})
            else:
                evidence_rows.append({**base,"validation_size":int(entry["validation_size"]),"arm":entry["arm"],
                    "reason_code":result["reason_code"],"reason_detail":result["reason_detail"],
                    "evidence_json":json.dumps(result["evidence"],sort_keys=True),
                    "protocol_json":json.dumps(result["non_evaluable_protocol"],sort_keys=True)})
            diagnostic_rows.append({**base,"validation_size":int(entry["validation_size"]),"arm":entry["arm"],
                **{k:v for k,v in result["diagnostics"].items() if k not in ("validation_size","arm")}})
            audit_rows.append({"cell_id":cid,**base,"validation_size":int(entry["validation_size"]),"arm":entry["arm"],
                "status":entry["status"],"audit_status":entry["audit_status"],
                "cell_result_sha256":hashlib.sha256((root/"cells"/cid/"cell_result.json").read_bytes()).hexdigest(),
                "log_likelihood_sha256":result["files"]["log_likelihood.npz"]["sha256"],
                "maximum_log_likelihood_absolute_difference":json.loads((root/"cells"/cid/"audit_report.json").read_text())["maximum_log_likelihood_absolute_difference"]})
        summaries=pd.DataFrame(summary_rows,columns=list(csv("replicate_posterior_summaries.csv").columns))
        _compare_frames(csv("replicate_posterior_summaries.csv"),summaries,["replicate","gamma","validation_size","arm"],"posterior summaries")
        _compare_frames(csv("replicate_weight_diagnostics.csv"),pd.DataFrame(diagnostic_rows) if diagnostic_rows else csv("replicate_weight_diagnostics.csv").iloc[0:0],
            ["replicate","gamma","validation_size","arm"],"weight diagnostics")
        _compare_frames(csv("non_evaluable_evidence.csv"),pd.DataFrame(evidence_rows,columns=list(csv("non_evaluable_evidence.csv").columns)),
            ["replicate","gamma","validation_size","arm"],"NON_EVALUABLE evidence")
        _compare_frames(csv("cell_audits.csv"),pd.DataFrame(audit_rows,columns=list(csv("cell_audits.csv").columns)),["cell_id"],"cell audits")
        _compare_frames(csv("paired_contrasts.csv"),_pairs_expected(summaries),["replicate","gamma","validation_size","arm","reference_arm"],"paired contrasts")
        _compare_frames(csv("paired_denominators.csv"),_expected_denominators(ledger_df),["gamma","validation_size","arm","reference_arm"],"paired denominators")
        bounds=json.loads((root/"config.json").read_text())["failure_bounds"]
        _compare_frames(csv("aggregate_metrics.csv"),_expected_aggregate(summaries,ledger_df,int(design["replicates"]),
            float(bounds["max_abs_median_error"]),float(bounds.get("max_interval_width",40.0))),["gamma","validation_size","arm"],"aggregate metrics")
        exports_verified=True
    elif mode=="final":
        _fail("final run lacks its aggregate manifest and exported tables")
    return {"status":"PASS","mode":mode,"execution_mode":"cell","artifact_integrity":"PASS",
        "lifecycle_complete":counts["NOT_RUN"]==0 and not history["unwitnessed_terminal"],
        "scientifically_complete":counts["SUCCESS"]==len(plan) and not history["unwitnessed_terminal"],
        "planned_cells":len(plan),"status_counts":{k:v for k,v in counts.items() if v},
        "external_anchor":anchor,"plan_sha256":checkpoint["plan_sha256"],"design_sha256":provenance["design_sha256"],
        "plan_reconstructed_cells":len(expected),"input_blocks_verified":inputs_checked,"input_blocks_regenerated":regenerated,
        "cells_reaudited":reaudited,"cells_trusted_without_reaudit":len(results)-reaudited,
        "attempt_log_entries":history["entries"],"recovered_after_failure":history["recovered_after_failure"],
        "code_changes_declared":len(history["code_changes"]),"pending_adoption":pending_adoption,
        "unwitnessed_terminal_cells":history["unwitnessed_terminal"],
        "attempt_log":{"entries":len(entries),"head_sha256":journal_head,
            "head_anchored_externally":expected_journal_head_sha256 is not None},
        "fault_injection":{"declared_in_attempt_log":len(declared_faults),"flagged_cells":sorted(fault_flagged),
            "run_is_fault_injected":fault_injected,"audited_only_because_allowed":bool(fault_injected and allow_fault_injection)},
        # Necessary conditions this audit can check; confirmatory use additionally requires the numerical
        # validation gates, which are outside the scope of an artifact audit.
        "confirmatory_audit_conditions_met":bool(mode=="final" and anchor=="plan+design" and not fault_injected
            and not history["unwitnessed_terminal"] and counts["NOT_RUN"]==0),
        "exports_verified":exports_verified,"failed_cell_replay":replay,"warnings":warnings,
        "interpretation":"Artifact integrity, lifecycle accounting, pairing and independent numerical reconstruction "
            "only; not calibration evidence. NON_EVALUABLE cells pass the artifact audit and carry no posterior row."}


def _audit_block_mode(root: Path) -> dict:
    root=root.resolve()
    cfg=json.loads((root/"config.json").read_text())
    manifest=json.loads((root/"manifest.json").read_text())
    checked=0
    for rel,meta in manifest["files"].items():
        path=_require_inside(root,rel)
        if not path.is_file() or path.stat().st_size!=int(meta["bytes"]) or _sha(path)!=meta["sha256"]:
            raise AssertionError(f"aggregate manifest mismatch: {rel}")
        checked+=1
    if checked!=int(manifest["file_count"]):
        raise AssertionError("aggregate manifest file count mismatch")

    planned=pd.read_csv(root/"planned_cells.csv")
    ledger=pd.read_csv(root/"replicate_ledger.csv")
    checkpoint_path=root/"cell_lifecycle_checkpoint.json"
    if not checkpoint_path.is_file():
        raise AssertionError("four-state cell lifecycle checkpoint is missing")
    checkpoint=json.loads(checkpoint_path.read_text())
    if checkpoint.get("schema_version")!=1:
        raise AssertionError("unsupported cell lifecycle checkpoint schema")
    canonical=json.dumps(checkpoint.get("planned_cells"),sort_keys=True,
        separators=(",",":"),allow_nan=False).encode("utf-8")
    if hashlib.sha256(canonical).hexdigest()!=checkpoint.get("plan_sha256"):
        raise AssertionError("immutable cell lifecycle plan hash mismatch")
    checkpoint_plan=pd.DataFrame(checkpoint["planned_cells"])
    checkpoint_ledger=pd.DataFrame(checkpoint["cell_ledger"])
    expected_run_status = (
        "PASS"
        if (checkpoint_ledger.status.astype(str) == "SUCCESS").all()
        and (checkpoint_ledger.audit_status.astype(str) == "PASS").all()
        else "INCOMPLETE"
    )
    if manifest.get("status") != expected_run_status:
        raise AssertionError(
            "aggregate manifest lifecycle status mismatch: "
            f"expected {expected_run_status}, observed {manifest.get('status')}"
        )
    if set(checkpoint_plan.cell_id.astype(str))!=set(planned.cell_id.astype(str)):
        raise AssertionError("checkpoint plan and exported planned-cell keys differ")
    if set(checkpoint_ledger.cell_id.astype(str))!=set(ledger.cell_id.astype(str)):
        raise AssertionError("checkpoint ledger and exported lifecycle keys differ")
    for frame_name,frame in (("plan",checkpoint_plan),("ledger",checkpoint_ledger)):
        if frame.cell_id.duplicated().any():
            raise AssertionError(f"duplicate cell ID in checkpoint {frame_name}")
    for column in checkpoint_plan.columns:
        if column=="cell_id":
            continue  # Cell IDs are compared as keys above, not as value columns.
        left=checkpoint_plan.set_index("cell_id")[column].sort_index()
        right=planned.set_index("cell_id")[column].sort_index()
        if not _same_series(left,right):
            raise AssertionError(f"checkpoint/exported planned-cell mismatch: {column}")
    for column in checkpoint_ledger.columns:
        if column=="cell_id":
            continue  # Cell IDs are compared as keys above, not as value columns.
        left=checkpoint_ledger.set_index("cell_id")[column].sort_index()
        right=ledger.set_index("cell_id")[column].sort_index()
        if not _same_series(left,right):
            raise AssertionError(f"checkpoint/exported lifecycle mismatch: {column}")
    for column in checkpoint_plan.columns:
        if column=="cell_id":
            continue
        if column not in checkpoint_ledger.columns:
            raise AssertionError(f"checkpoint ledger omits planned provenance field: {column}")
        expected=checkpoint_plan.set_index("cell_id")[column].sort_index()
        observed=checkpoint_ledger.set_index("cell_id")[column].sort_index()
        if not _same_series(expected,observed):
            raise AssertionError(f"checkpoint plan/ledger provenance mismatch: {column}")
    allowed_status={"SUCCESS","NON_EVALUABLE","FAILED","NOT_RUN"}
    allowed_audit={"PASS","NOT_PASS","NOT_RUN"}
    reasons={
        "SUCCESS":{""},
        "NON_EVALUABLE":{"NONFINITE_LIKELIHOOD","INVALID_POSTERIOR_NORMALIZATION","SUPPORT_BOUNDARY_MODE","PREDECLARED_WEIGHT_INSTABILITY"},
        "FAILED":{"CHILD_PROCESS_ERROR","CHILD_AUDIT_FAILED","DATA_INTEGRITY_FAILURE"},
        "NOT_RUN":{"RUN_NOT_STARTED","RUN_INTERRUPTED","UPSTREAM_FAILURE","NOT_SCHEDULED"},
    }
    for row in checkpoint_ledger.to_dict("records"):
        status=str(row.get("status")); audit_status=str(row.get("audit_status"))
        reason=str(row.get("reason_code") or "")
        if status=="NON_EVALUABLE":
            raise AssertionError("undeclared NON_EVALUABLE cell: block-mode runs freeze no NON_EVALUABLE protocol")
        if status not in allowed_status or audit_status not in allowed_audit or reason not in reasons[status]:
            raise AssertionError("checkpoint contains an invalid lifecycle status/audit/reason tuple")
        if status in {"SUCCESS","NON_EVALUABLE"}:
            if audit_status!="PASS" or not row.get("audit_report_path"):
                raise AssertionError("successful/evaluable cell lacks audit PASS or report path")
        elif audit_status=="PASS":
            raise AssertionError("failed/unrun cell cannot claim audit PASS")
        if status=="NOT_RUN" and audit_status!="NOT_RUN":
            raise AssertionError("NOT_RUN cell has a terminal audit status")
        if status in {"SUCCESS","NON_EVALUABLE","FAILED"}:
            if not row.get("started_at") or not row.get("completed_at"):
                raise AssertionError("terminal lifecycle cell lacks start/completion timestamp")
            from datetime import datetime
            start=datetime.fromisoformat(str(row["started_at"]).replace("Z","+00:00"))
            end=datetime.fromisoformat(str(row["completed_at"]).replace("Z","+00:00"))
            if start.tzinfo is None or end.tzinfo is None or end<start:
                raise AssertionError("invalid lifecycle timestamp ordering/offset")
    if (checkpoint_ledger.status=="NOT_RUN").any():
        raise AssertionError("finalized artifact contains planned cells that were never terminally accounted")
    summaries=pd.read_csv(root/"replicate_posterior_summaries.csv")
    diagnostics=pd.read_csv(root/"replicate_weight_diagnostics.csv")
    aggregates=pd.read_csv(root/"aggregate_metrics.csv")
    contrasts=pd.read_csv(root/"paired_contrasts.csv")
    inclusion_degree=int(cfg.get("inclusion_model_degree",1))
    if inclusion_degree not in (1,2):
        raise AssertionError("aggregate inclusion model degree must be 1 or 2")
    reps=int(cfg["replicates"]); gammas=[float(x) for x in cfg["gammas"]]
    sizes=[int(x) for x in cfg["validation_sizes"]]
    expected_n=reps*len(gammas)*len(sizes)*len(ARMS)
    if len(planned)!=expected_n or len(ledger)!=expected_n:
        raise AssertionError("planned or ledger row count does not match frozen design")
    if planned.cell_id.duplicated().any() or ledger.cell_id.duplicated().any():
        raise AssertionError("duplicate planned/ledger cell ID")
    if set(planned.cell_id)!=set(ledger.cell_id):
        raise AssertionError("planned cell IDs and ledger cell IDs differ")
    prior_min,prior_max=map(float,cfg["h0_prior_support"])
    prior_predictive=cfg.get("h0_truth_mode")=="prior_predictive_uniform"
    if prior_predictive and cfg.get("h0_true") is not None:
        raise AssertionError("prior-predictive config must not advertise one fixed H0 truth")
    truth_schedule={int(x["replicate"]):x for x in cfg.get("h0_truth_schedule",[])}
    if set(truth_schedule)!=set(range(reps)):
        raise AssertionError("H0 truth schedule does not cover every replicate exactly once")
    for rep,entry in truth_schedule.items():
        expected_seed,expected_truth=_h0_truth(int(cfg["master_seed"]),rep,prior_min,prior_max) if prior_predictive else (-1,float(cfg["h0_true"]))
        if int(entry["h0_truth_seed"])!=expected_seed or float(entry["h0_true"])!=expected_truth:
            raise AssertionError(f"H0 truth schedule reconstruction mismatch at replicate {rep}")
    seed_schedule={int(x["replicate"]):x for x in cfg.get("seed_schedule",[])}
    if set(seed_schedule)!=set(range(reps)):
        raise AssertionError("named seed schedule does not cover every replicate exactly once")
    for rep,entry in seed_schedule.items():
        expected={"population_seed":_seed(int(cfg["master_seed"]),rep,0),
            "validation_frame_seed":_seed(int(cfg["master_seed"]),rep,1),
            "h0_truth_seed":int(truth_schedule[rep]["h0_truth_seed"]),
            "event_seed":_seed(int(cfg["master_seed"]),rep,3),
            "validation_sample_seed":_seed(int(cfg["master_seed"]),rep,4)}
        for name,value in expected.items():
            if int(entry[name])!=value:
                raise AssertionError(f"named seed schedule mismatch for {name} at replicate {rep}")
    identity=["replicate","gamma","validation_size","arm","analysis_seed","event_seed",
        "validation_seed","validation_sample_seed","h0_truth_seed","h0_true"]
    joined=planned[["cell_id",*identity]].merge(ledger[["cell_id",*identity]],on="cell_id",
        how="inner",suffixes=("_planned","_ledger"),validate="one_to_one")
    for name in identity:
        if not np.array_equal(joined[f"{name}_planned"].to_numpy(),joined[f"{name}_ledger"].to_numpy()):
            raise AssertionError(f"planned/ledger mismatch: {name}")
    allowed={"SUCCESS","NON_EVALUABLE","FAILED","NOT_RUN"}
    if not set(ledger.status).issubset(allowed):
        raise AssertionError("unknown lifecycle status")
    if not set(ledger.audit_status).issubset({"PASS","NOT_RUN","NOT_PASS"}):
        raise AssertionError("unknown child audit status")

    child_dirs={}
    child_audits=0
    for (rep,gamma),group in ledger.groupby(["replicate","gamma"],sort=True):
        statuses=set(group.status.astype(str))
        audit_statuses=set(group.audit_status.astype(str))
        if statuses.issubset({"SUCCESS","NON_EVALUABLE"}) and audit_statuses=={"PASS"}:
            status="SUCCESS"
            audit_status="PASS"
        elif statuses=={"FAILED"} and audit_statuses.issubset({"NOT_PASS","NOT_RUN"}):
            status="FAILED"
            audit_status=next(iter(audit_statuses))
        else:
            raise AssertionError("child block has an invalid mix of lifecycle/audit outcomes")
        if status=="SUCCESS":
            rel=f"replicates/rep{int(rep):03d}_g{float(gamma):+g}".replace("+","p").replace("-","m")
            d=root/rel
            report=json.loads((d/"audit_report.json").read_text())
            if report.get("status")!="PASS":
                raise AssertionError(f"child audit report is not PASS: {rel}")
            child_cfg=json.loads((d/"config.json").read_text())
            if (int(child_cfg["seed"])!=_seed(int(cfg["master_seed"]),int(rep),0)
            or int(child_cfg.get("event_seed",-1))!=_seed(int(cfg["master_seed"]),int(rep),3)
                or int(child_cfg["validation_seed"])!=_seed(int(cfg["master_seed"]),int(rep),1)
                or int(child_cfg.get("validation_sample_seed",-1))!=_seed(int(cfg["master_seed"]),int(rep),4)
                or int(child_cfg.get("quadratic_calibration",{}).get("validation_sample_seed",-1))
                    !=_seed(int(cfg["master_seed"]),int(rep),4)
                or float(child_cfg["curvature_gamma"])!=float(gamma)
                or int(child_cfg["n_detected"])!=int(cfg["n_detected"])
                or int(child_cfg["n_parent"])!=int(cfg["n_parent"])
                or float(child_cfg["h0_true"])!=float(truth_schedule[int(rep)]["h0_true"])
                or int(child_cfg.get("inclusion_model_degree",1))!=inclusion_degree
                or list(map(float,child_cfg.get("h0_prior_support",[50.0,90.0])))
                    !=list(map(float,cfg.get("h0_prior_support",[50.0,90.0])))):
                raise AssertionError(f"child configuration/seed mismatch: {rel}")
            if list(map(int,child_cfg["validation_sizes"]))!=sizes:
                raise AssertionError(f"child validation sizes mismatch: {rel}")
            expected_audit_path=str((d/"audit_report.json").relative_to(root))
            for cell_row in group.itertuples(index=False):
                if str(cell_row.audit_report_path)!=expected_audit_path:
                    raise AssertionError("cell lifecycle audit_report_path does not match its child report")
            child_summary=pd.read_csv(d/"results"/"posterior_summaries.csv")
            expected=summaries[(summaries.replicate==rep)&(summaries.gamma==gamma)]
            ledger_status=group[["validation_size","arm","status"]].sort_values(
                ["validation_size","arm"]).reset_index(drop=True)
            summary_status=child_summary[["validation_size","arm","status"]].sort_values(
                ["validation_size","arm"]).reset_index(drop=True)
            pd.testing.assert_frame_equal(ledger_status,summary_status,check_dtype=False,check_exact=True)
            cols=["validation_size","arm","status","h0_true","median_error","posterior_median",
                "q025","q05","q16","q84","q95","q975"]
            left=child_summary[cols].sort_values(["validation_size","arm"]).reset_index(drop=True)
            right=expected[cols].sort_values(["validation_size","arm"]).reset_index(drop=True)
            pd.testing.assert_frame_equal(left,right,check_dtype=False,check_exact=False,
                rtol=2e-10,atol=2e-10)
            child_dirs[(int(rep),float(gamma))]=d
            child_audits+=1
        else:
            if audit_status=="PASS" or not str(group.error.iloc[0]):
                raise AssertionError("failed child must retain error and cannot claim audit PASS")

    # Within replicate, parent redshifts, GW events, validation frame and sampled
    # validation IDs/redshifts are paired across curvature; retention differs.
    pairing_blocks=0
    for rep in range(reps):
        available=[(rep,g) for g in gammas if (rep,g) in child_dirs]
        if len(available)<2:
            continue
        base=child_dirs[available[0]]
        parent0=pd.read_csv(base/"truth"/"parent_truth.csv")[["object_id","redshift"]]
        events0=pd.read_csv(base/"observable"/"gw_events_observed.csv")
        event_truth0=pd.read_csv(base/"truth"/"gw_event_truth.csv")
        frame0=pd.read_csv(base/"truth"/"validation_frame_truth.csv")[["frame_id","redshift"]]
        for key in available[1:]:
            d=child_dirs[key]
            _assert_frame_equal(parent0,pd.read_csv(d/"truth"/"parent_truth.csv")[["object_id","redshift"]],"parent")
            _assert_frame_equal(events0,pd.read_csv(d/"observable"/"gw_events_observed.csv"),"GW events")
            _assert_frame_equal(event_truth0,pd.read_csv(d/"truth"/"gw_event_truth.csv"),"GW event truth")
            _assert_frame_equal(frame0,pd.read_csv(d/"truth"/"validation_frame_truth.csv")[["frame_id","redshift"]],"validation frame")
        for n in sizes:
            reference=pd.read_csv(base/"observable"/f"validation_n{n}.csv")[["validation_id","redshift"]]
            for key in available[1:]:
                current=pd.read_csv(child_dirs[key]/"observable"/f"validation_n{n}.csv")[["validation_id","redshift"]]
                _assert_frame_equal(reference,current,f"validation IDs/redshifts n={n}")
            pairing_blocks+=1

    # Independently reconstruct the top-level seed schedule.
    for row in planned[["replicate","analysis_seed","event_seed","validation_seed","validation_sample_seed","h0_truth_seed","h0_true"]].drop_duplicates().itertuples(index=False):
        rep=int(row.replicate)
        if int(row.analysis_seed)!=_seed(int(cfg["master_seed"]),rep,0):
            raise AssertionError("analysis seed schedule mismatch")
        if int(row.validation_seed)!=_seed(int(cfg["master_seed"]),rep,1):
            raise AssertionError("validation seed schedule mismatch")
        if int(row.event_seed)!=_seed(int(cfg["master_seed"]),rep,3):
            raise AssertionError("event seed schedule mismatch")
        if int(row.validation_sample_seed)!=_seed(int(cfg["master_seed"]),rep,4):
            raise AssertionError("validation sample seed schedule mismatch")
        expected_seed=int(truth_schedule[rep]["h0_truth_seed"])
        expected_truth=float(truth_schedule[rep]["h0_true"])
        if int(row.h0_truth_seed)!=expected_seed or not np.isclose(float(row.h0_true),expected_truth,rtol=0.0,atol=1e-12):
            raise AssertionError("planned/ledger H0 truth differs from independently reconstructed schedule")

    expected_contrasts=_expected_contrasts(summaries)
    pd.testing.assert_frame_equal(
        contrasts.sort_values(list(contrasts.columns)).reset_index(drop=True),
        expected_contrasts.sort_values(list(expected_contrasts.columns)).reset_index(drop=True),
        check_dtype=False,check_exact=False,rtol=1e-10,atol=1e-12)
    max_error=float(cfg["failure_bounds"]["max_abs_median_error"])
    max_width=float(cfg["failure_bounds"].get("max_interval_width",40.0))
    expected_aggregates=_expected_aggregate(summaries,ledger,reps,max_error,max_width)
    pd.testing.assert_frame_equal(
        aggregates.sort_values(list(aggregates.columns)).reset_index(drop=True),
        expected_aggregates.sort_values(list(expected_aggregates.columns)).reset_index(drop=True),
        check_dtype=False,check_exact=False,rtol=1e-10,atol=1e-12)

    return {"status":"PASS","run_status":expected_run_status,"planned_cells":len(planned),
        "status_counts":ledger.status.value_counts().to_dict(),
        "successful_child_runs":child_audits,
        "aggregate_manifest_entries_verified":checked,
        "cross_curvature_paired_validation_blocks":pairing_blocks,
        "paired_contrast_rows_reconstructed":len(expected_contrasts),
        "aggregate_metric_rows_reconstructed":len(expected_aggregates),
        "interpretation":"Lifecycle, pairing, child-audit attestations and aggregate arithmetic only; not calibration evidence."}


def audit(root: Path, *, mode: str = "final", trust_cell_reports: bool = False,
          regenerate_inputs: bool = True, allow_fault_injection: bool = False,
          allow_mixed_code: bool = False, reexecute_failed: bool = False,
          expected_plan_sha256: str | None = None, expected_design_sha256: str | None = None,
          require_external_anchor: bool = False, anchor_file: Path | None = None,
          expected_journal_head_sha256: str | None = None) -> dict:
    """Audit a run. ``final`` is strict; ``snapshot`` accepts an incomplete run but never calls it complete."""
    if mode not in ("final","snapshot"):
        raise ValueError("audit mode must be 'final' or 'snapshot'")
    root=Path(root).resolve()
    if anchor_file is not None:
        file_plan,file_design=_read_anchor_file(anchor_file,root)
        if expected_plan_sha256 not in (None,file_plan):
            _fail("external anchor file contradicts the explicitly supplied plan hash")
        if expected_design_sha256 not in (None,file_design):
            _fail("external anchor file contradicts the explicitly supplied design hash")
        expected_plan_sha256,expected_design_sha256=file_plan,file_design
    if allow_fault_injection and (require_external_anchor or expected_plan_sha256 or expected_design_sha256):
        # An anchored audit is a confirmatory-grade audit; fault-injected runs can never be one.
        raise AssertionError("--allow-fault-injection cannot be combined with an external trust anchor "
                             "(confirmatory audits reject fault-injected runs unconditionally)")
    _reject_symlinks(root)
    checkpoint_file=root/"cell_lifecycle_checkpoint.json"
    if not (root/"run_provenance.json").is_file() and checkpoint_file.is_file():
        planned=json.loads(checkpoint_file.read_text()).get("planned_cells") or [{}]
        if planned[0].get("execution_mode")=="cell":
            raise AssertionError("cell-mode checkpoint lacks run_provenance.json: an audit downgrade to "
                                 "the block-mode checks is refused")
    if (root/"run_provenance.json").is_file():
        return _audit_cell_mode(root,mode=mode,trust_cell_reports=trust_cell_reports,
            regenerate_inputs=regenerate_inputs,allow_fault_injection=allow_fault_injection,
            allow_mixed_code=allow_mixed_code,reexecute_failed=reexecute_failed,
            expected_plan_sha256=expected_plan_sha256,expected_design_sha256=expected_design_sha256,
            require_external_anchor=require_external_anchor,
            expected_journal_head_sha256=expected_journal_head_sha256)
    if (root/"manifest.json").is_file() and json.loads((root/"manifest.json").read_text()).get("execution_mode")=="cell":
        raise AssertionError("cell-mode run lacks run_provenance.json")
    if expected_plan_sha256 or expected_design_sha256 or require_external_anchor:
        raise AssertionError("block-mode runs carry no frozen design to anchor; use a cell-mode run")
    if mode=="snapshot":
        return _audit_block_snapshot(root)
    return _audit_block_mode(root)


def _audit_block_snapshot(root: Path) -> dict:
    """Checkpoint-only audit of an incomplete block-mode run (no exports exist yet)."""
    checkpoint=json.loads((root/"cell_lifecycle_checkpoint.json").read_text())
    if checkpoint.get("schema_version")!=1 or _canonical_sha(checkpoint["planned_cells"])!=checkpoint.get("plan_sha256"):
        _fail("immutable cell lifecycle plan hash mismatch")
    ledger=checkpoint["cell_ledger"]
    if [r["cell_id"] for r in ledger]!=[r["cell_id"] for r in checkpoint["planned_cells"]]:
        _fail("ledger cell identities or order differ from the plan")
    counts=_check_lifecycle_rows([dict(r) for r in ledger if r["status"]!="NON_EVALUABLE"],frozenset(),"snapshot")
    if any(r["status"]=="NON_EVALUABLE" for r in ledger):
        _fail("undeclared NON_EVALUABLE cell: block-mode runs freeze no NON_EVALUABLE protocol")
    return {"status":"PASS","mode":"snapshot","execution_mode":"block","artifact_integrity":"PASS",
        "lifecycle_complete":counts["NOT_RUN"]==0,"planned_cells":len(ledger),"external_anchor":"none",
        "status_counts":{k:v for k,v in counts.items() if v},"exports_verified":False,
        "interpretation":"Checkpoint integrity and lifecycle invariants only; no exports were audited."}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("artifact_dir",type=Path); p.add_argument("--output",type=Path)
    p.add_argument("--mode",choices=("final","snapshot"),default="final")
    p.add_argument("--expected-plan-sha256",help="externally recorded plan hash (trust anchor)")
    p.add_argument("--expected-design-sha256",help="externally recorded design hash (trust anchor)")
    p.add_argument("--require-external-anchor",action="store_true")
    p.add_argument("--anchor-file",type=Path,help="anchor file (plan_sha256, design_sha256) stored OUTSIDE the run")
    p.add_argument("--expected-journal-head-sha256",
        help="externally recorded head of the attempt log (detects a rewritten or truncated failure history)")
    p.add_argument("--trust-cell-reports",action="store_true",help="skip per-cell re-audit (structural checks only)")
    p.add_argument("--skip-input-regeneration",action="store_true")
    p.add_argument("--allow-fault-injection",action="store_true")
    p.add_argument("--allow-mixed-code",action="store_true")
    p.add_argument("--reexecute-failed",action="store_true",help="replay FAILED cells in scratch space and report")
    a=p.parse_args()
    result=audit(a.artifact_dir,mode=a.mode,trust_cell_reports=a.trust_cell_reports,
        regenerate_inputs=not a.skip_input_regeneration,allow_fault_injection=a.allow_fault_injection,
        allow_mixed_code=a.allow_mixed_code,reexecute_failed=a.reexecute_failed,
        expected_plan_sha256=a.expected_plan_sha256,expected_design_sha256=a.expected_design_sha256,
        require_external_anchor=a.require_external_anchor,anchor_file=a.anchor_file,
        expected_journal_head_sha256=a.expected_journal_head_sha256)
    rendered=json.dumps(result,indent=2,sort_keys=True)+"\n"
    if a.output: a.output.write_text(rendered)
    print(rendered)


if __name__=="__main__": main()
