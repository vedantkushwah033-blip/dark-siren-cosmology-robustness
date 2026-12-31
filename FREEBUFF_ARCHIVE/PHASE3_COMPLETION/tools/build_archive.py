"""Build the complete dark-siren research archive under repo/FREEBUFF_ARCHIVE.

The archive branch is separate from all research branches. This script:
- copies Phase 1 and Phase 2 packages exactly;
- snapshots all original dark-siren research packages (filtered);
- creates thematic copies of key evidence;
- excludes third-party full texts, private session logs and generated caches
  with an explicit register;
- redacts personal email addresses from three text documents;
- writes a full SHA-256 manifest and index.
"""
from __future__ import annotations
import csv, hashlib, os, re, shutil, sys

WS = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
REPO = os.path.join(WS, "dark-siren-cosmology-robustness")
ARCH = os.path.join(REPO, "FREEBUFF_ARCHIVE")

PHASE1 = "FREEBUFF_DARK_SIREN_COMPLETION"
PHASE2 = "FREEBUFF_DARK_SIREN_PHASE2"
PHASE3 = "FREEBUFF_DARK_SIREN_PHASE3"
ORIGINALS = [
    "finite-catalogue-research",
    "paper1-final-execution_20261229",
    "paper1-external-review_20261229",
    "paper1-final-finishing_20261229",
    "paper1-final-publication_20261229",
    "paper1-final-publication-completion_20261229",
    "three-paper-completion_20261229",
    "three-paper-final-completion_20261229",
    "three-paper-final-execution_20261229",
    "dark-siren-worktree-61e97a54",
    "modular-calibration-worktree-5afeaa0d",
]
REDACT_FILES = {
    "paper1-final-finishing_20261229/EXPERT_REVIEWER_SHORTLIST.md",
    "paper1-final-publication-completion_20261229/FINAL_TASK_STATUS.md",
    "paper1-final-publication-completion_20261229/REVIEWER_INVITATION_PACKAGE.md",
}
TEXT_EXTS = {".md", ".txt", ".csv", ".json", ".py", ".tex", ".yml", ".yaml", ".toml", ".bib", ".jsonl"}
EMAIL_RX = re.compile(r"[A-Za-z0-9._%+-]+@[A-Za-z0-9.-]+\.[A-Za-z]{2,}")
exclusions = []
redactions = []
index_rows = []


def wp(path):
    if os.name == "nt":
        p = os.path.abspath(path)
        pref = chr(92) + chr(92) + "?" + chr(92)
        if not p.startswith(pref):
            return pref + p
    return path


def sha256(path):
    h = hashlib.sha256()
    with open(wp(path), "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def add_index(arch_path, src_path, category, redacted=False):
    rel = os.path.relpath(arch_path, REPO).replace(os.sep, "/")
    index_rows.append({
        "archive_path": rel,
        "source_path": src_path.replace(os.sep, "/"),
        "size_bytes": os.path.getsize(wp(arch_path)),
        "sha256": sha256(arch_path),
        "category": category,
        "redacted": str(redacted).lower(),
    })


def copy_one(src, dest, src_label, category, exact=False):
    os.makedirs(wp(os.path.dirname(dest)), exist_ok=True)
    relsrc = src_label.replace(os.sep, "/")
    name = os.path.basename(src)
    ext = os.path.splitext(name)[1].lower()
    # exact copies for Phase 1/2: no filtering/redaction
    if exact or not (ext in TEXT_EXTS and relsrc in REDACT_FILES):
        shutil.copy2(wp(src), wp(dest))
        add_index(dest, src_label, category, False)
        return
    text = open(wp(src), encoding="utf-8", errors="replace").read()
    red = EMAIL_RX.sub("[EMAIL_REDACTED]", text)
    with open(wp(dest), "w", encoding="utf-8", newline="") as fh:
        fh.write(red)
    redactions.append({
        "original_path": relsrc,
        "archive_path": os.path.relpath(dest, REPO).replace(os.sep, "/"),
        "reason": "Contained personal email addresses. Archive copy is redacted; original stays local.",
        "original_sha256": sha256(src),
        "archive_sha256": sha256(dest),
    })
    add_index(dest, src_label, category, True)


def copy_tree_exact(src_root, dest_root, category):
    for dp, dn, fn in os.walk(src_root):
        dn.sort()
        for f in sorted(fn):
            src = os.path.join(dp, f)
            rel = os.path.relpath(src, src_root)
            dest = os.path.join(dest_root, rel)
            copy_one(src, dest, os.path.join(os.path.basename(src_root), rel), category, exact=True)


def excluded_reason(rel_parts, name):
    ext = os.path.splitext(name)[1].lower()
    if name == ".git":
        return "Nested Git metadata file (not uploaded; worktree history is on an existing remote branch)"
    if any(p in {".git", "__pycache__", ".pytest_cache", "session_copy"} for p in rel_parts):
        return "cache/private-session/nested-git directory (not research evidence; not uploaded)"
    if ext == ".pyc":
        return "Python bytecode cache (generated; not research evidence)"
    if "fulltexts" in rel_parts and ext in {".pdf", ".txt"}:
        return "Third-party paper full text or extracted text (copyright; not redistributed)"
    return None


def copy_tree_filtered(src_root, dest_root, category, record_exclusions=True):
    for dp, dn, fn in os.walk(src_root):
        dn[:] = sorted([d for d in dn if d not in {".git", "__pycache__", ".pytest_cache", "session_copy"}])
        rel_dir = os.path.relpath(dp, src_root)
        parts = [p for p in rel_dir.replace(os.sep, "/").split("/") if p and p != "."]
        for f in sorted(fn):
            src = os.path.join(dp, f)
            rel = os.path.relpath(src, src_root)
            reason = excluded_reason(parts, f)
            if reason:
                if record_exclusions:
                    ex = {
                        "source_path": os.path.join(os.path.basename(src_root), rel).replace(os.sep, "/"),
                        "size_bytes": os.path.getsize(src),
                        "sha256": sha256(src),
                        "reason": reason,
                        "retrieval": "",
                    }
                    if "fulltexts" in parts and os.path.splitext(f)[1].lower() in {".pdf", ".txt"}:
                        m = re.search(r"(\d{4}\.\d{4,5})", f)
                        if m:
                            ex["retrieval"] = f"https://arxiv.org/abs/{m.group(1)} (or publisher DOI from the associated literature record)"
                        else:
                            ex["retrieval"] = "Locate via the citation in the associated literature-review record."
                    exclusions.append(ex)
                continue
            dest = os.path.join(dest_root, rel)
            copy_one(src, dest, os.path.join(os.path.basename(src_root), rel), category, exact=False)


def copy_from_arch(theme, src_under_arch, label=None):
    src = os.path.join(ARCH, src_under_arch)
    if not os.path.exists(src):
        print("WARN missing thematic source", src)
        return
    label = label or src_under_arch
    dest = os.path.join(ARCH, theme, label)
    if os.path.isdir(src):
        for dp, dn, fn in os.walk(src):
            for f in fn:
                s = os.path.join(dp, f)
                rel = os.path.relpath(s, src)
                d = os.path.join(dest, rel)
                os.makedirs(wp(os.path.dirname(d)), exist_ok=True)
                shutil.copy2(wp(s), wp(d))
                add_index(d, "FREEBUFF_ARCHIVE/" + os.path.relpath(s, ARCH).replace(os.sep, "/"), theme, False)
    else:
        os.makedirs(wp(os.path.dirname(dest)), exist_ok=True)
        shutil.copy2(wp(src), wp(dest))
        add_index(dest, "FREEBUFF_ARCHIVE/" + src_under_arch, theme, False)


def copy_matching(theme, base_under_arch, predicate):
    base = os.path.join(ARCH, base_under_arch)
    if not os.path.isdir(base):
        return
    for dp, dn, fn in os.walk(base):
        for f in sorted(fn):
            if not predicate(f):
                continue
            s = os.path.join(dp, f)
            rel = os.path.relpath(s, base)
            dest = os.path.join(ARCH, theme, rel)
            os.makedirs(wp(os.path.dirname(dest)), exist_ok=True)
            shutil.copy2(wp(s), wp(dest))
            add_index(dest, "FREEBUFF_ARCHIVE/" + os.path.relpath(s, ARCH).replace(os.sep, "/"), theme, False)


def rmtree_long(path):
    if not os.path.exists(wp(path)):
        return
    for dp, dn, fn in os.walk(wp(path), topdown=False):
        for f in fn:
            os.unlink(os.path.join(dp, f))
        for d in dn:
            os.rmdir(os.path.join(dp, d))
    os.rmdir(wp(path))


def audit_original_omissions():
    """Record every source file in ORIGINALS not present in its archive snapshot."""
    seen = {e["source_path"] for e in exclusions}
    for pkg in ORIGINALS:
        src_root = os.path.join(WS, pkg)
        dst_root = os.path.join(ARCH, "ORIGINAL_RESEARCH", pkg)
        for dp, dn, fn in os.walk(src_root):
            rel_dir = os.path.relpath(dp, src_root)
            parts = [p for p in rel_dir.replace(os.sep, "/").split("/") if p and p != "."]
            for f in sorted(fn):
                src = os.path.join(dp, f)
                rel = os.path.relpath(src, src_root)
                dst = os.path.join(dst_root, rel)
                if os.path.isfile(wp(dst)):
                    continue
                label = os.path.join(pkg, rel).replace(os.sep, "/")
                if label in seen:
                    continue
                ext = os.path.splitext(f)[1].lower()
                if "session_copy" in parts:
                    reason = "Private session transcript with personal data (not uploaded; original remains local)"
                    retrieval = "Held locally; not part of scientific evidence."
                elif any(p in {".git"} for p in parts) or f == ".git":
                    reason = "Nested Git metadata (not uploaded; worktree history is on an existing remote branch)"
                    retrieval = "Existing remote branch / local working tree"
                elif any(p in {"__pycache__", ".pytest_cache"} for p in parts) or ext == ".pyc":
                    reason = "Generated Python cache or bytecode (not research evidence)"
                    retrieval = "Regenerate by running the Python scripts/tests."
                elif "fulltexts" in parts and ext in {".pdf", ".txt"}:
                    reason = "Third-party paper full text or extracted text (copyright; not redistributed)"
                    m = re.search(r"(\d{4}\.\d{4,5})", f)
                    retrieval = f"https://arxiv.org/abs/{m.group(1)}" if m else "Locate via the citation in the associated literature record."
                else:
                    reason = "Omitted by archive filter (investigate)"
                    retrieval = ""
                exclusions.append({"source_path": label, "size_bytes": os.path.getsize(wp(src)),
                                   "sha256": sha256(src), "reason": reason, "retrieval": retrieval})


def main():
    if os.path.exists(wp(ARCH)):
        rmtree_long(ARCH)
    os.makedirs(ARCH, exist_ok=True)
    for d in ["PHASE1_COMPLETION", "PHASE2_COMPLETION", "PHASE3_COMPLETION", "ORIGINAL_RESEARCH"]:
        os.makedirs(os.path.join(ARCH, d), exist_ok=True)

    # exact Phase 1, Phase 2 and Phase 3 packages
    copy_tree_exact(os.path.join(WS, PHASE1), os.path.join(ARCH, "PHASE1_COMPLETION"), "PHASE1_COMPLETION")
    copy_tree_exact(os.path.join(WS, PHASE2), os.path.join(ARCH, "PHASE2_COMPLETION"), "PHASE2_COMPLETION")
    copy_tree_exact(os.path.join(WS, PHASE3), os.path.join(ARCH, "PHASE3_COMPLETION"), "PHASE3_COMPLETION")

    # original research packages
    for pkg in ORIGINALS:
        src = os.path.join(WS, pkg)
        dest = os.path.join(ARCH, "ORIGINAL_RESEARCH", pkg)
        copy_tree_filtered(src, dest, "ORIGINAL_RESEARCH")
    # snapshot of the original repo working tree (excluding .git and this archive)
    repo_src = REPO
    dest = os.path.join(ARCH, "ORIGINAL_RESEARCH", "dark-siren-cosmology-robustness_main")
    for dp, dn, fn in os.walk(repo_src):
        dn[:] = sorted([d for d in dn if d not in {".git", "__pycache__", ".pytest_cache", "session_copy", "FREEBUFF_ARCHIVE"}])
        for f in sorted(fn):
            if f.endswith(".pyc") or f == ".git":
                continue
            src = os.path.join(dp, f)
            rel = os.path.relpath(src, repo_src)
            d = os.path.join(dest, rel)
            os.makedirs(os.path.dirname(d), exist_ok=True)
            copy_one(src, d, os.path.join("dark-siren-cosmology-robustness_main", rel), "ORIGINAL_RESEARCH", exact=False)

    # thematic copies from archive snapshots
    for label in ["01_DATA_PROVENANCE", "02_INDEPENDENT_REPRODUCTION", "11_REPRODUCIBILITY_PACKAGE"]:
        copy_from_arch("INDEPENDENT_REPRODUCTION", f"PHASE1_COMPLETION/{label}", f"PHASE1_COMPLETION/{label}")
    copy_from_arch("INDEPENDENT_REPRODUCTION", "PHASE2_COMPLETION/06_REPRODUCIBILITY", "PHASE2_COMPLETION/06_REPRODUCIBILITY")
    copy_from_arch("INDEPENDENT_REPRODUCTION", "ORIGINAL_RESEARCH/paper1-final-execution_20261229/code", "ORIGINAL_RESEARCH/paper1-final-execution_20261229/code")

    copy_from_arch("H0_DISCREPANCY", "PHASE1_COMPLETION/03_H0_DISCREPANCY", "PHASE1_COMPLETION/03_H0_DISCREPANCY")

    for rel in ["05_THEOREM_STATEMENTS.md", "06_COMPLETE_PROOFS.md", "07_COUNTEREXAMPLES_AND_LIMITATIONS.md"]:
        copy_from_arch("MATHEMATICAL_RESULTS", f"ORIGINAL_RESEARCH/finite-catalogue-research/{rel}", f"ORIGINAL_RESEARCH/finite-catalogue-research/{rel}")
    for rel in ["PAPER1_MATHEMATICAL_APPENDIX.md", "INDEPENDENT_MATHEMATICAL_VERIFICATION.md"]:
        copy_from_arch("MATHEMATICAL_RESULTS", f"ORIGINAL_RESEARCH/paper1-final-execution_20261229/{rel}", f"ORIGINAL_RESEARCH/paper1-final-execution_20261229/{rel}")
    copy_from_arch("MATHEMATICAL_RESULTS", "PHASE1_COMPLETION/05_MATHEMATICAL_RESULTS", "PHASE1_COMPLETION/05_MATHEMATICAL_RESULTS")
    copy_from_arch("MATHEMATICAL_RESULTS", "PHASE2_COMPLETION/03_MATH_REASSESSMENT", "PHASE2_COMPLETION/03_MATH_REASSESSMENT")

    copy_from_arch("SIMULATIONS", "PHASE1_COMPLETION/06_SIMULATIONS", "PHASE1_COMPLETION/06_SIMULATIONS")
    copy_from_arch("SIMULATIONS", "PHASE2_COMPLETION/01_CLUSTER_ROBUSTNESS", "PHASE2_COMPLETION/01_CLUSTER_ROBUSTNESS")
    copy_from_arch("SIMULATIONS", "PHASE3_COMPLETION/cluster_informative_study.py", "PHASE3_COMPLETION/cluster_informative_study.py")
    for label in ["cluster_informative_phase3_results.csv", "cluster_informative_phase3_meta.json", "cluster_informative_phase3_stdout.txt", "cluster_informative_report.md"]:
        copy_from_arch("SIMULATIONS", "PHASE3_COMPLETION/" + label, "PHASE3_COMPLETION/" + label)
    copy_from_arch("SIMULATIONS", "ORIGINAL_RESEARCH/finite-catalogue-research/code", "ORIGINAL_RESEARCH/finite-catalogue-research/code")
    copy_from_arch("SIMULATIONS", "ORIGINAL_RESEARCH/finite-catalogue-research/results", "ORIGINAL_RESEARCH/finite-catalogue-research/results")
    copy_from_arch("SIMULATIONS", "ORIGINAL_RESEARCH/finite-catalogue-research/09_SIMULATION_PROTOCOL.md", "ORIGINAL_RESEARCH/finite-catalogue-research/09_SIMULATION_PROTOCOL.md")
    copy_from_arch("SIMULATIONS", "ORIGINAL_RESEARCH/finite-catalogue-research/10_SIMULATION_RESULTS.md", "ORIGINAL_RESEARCH/finite-catalogue-research/10_SIMULATION_RESULTS.md")

    copy_from_arch("REAL_DATA_ANALYSIS", "PHASE1_COMPLETION/07_REAL_DATA_ANALYSIS", "PHASE1_COMPLETION/07_REAL_DATA_ANALYSIS")
    copy_from_arch("REAL_DATA_ANALYSIS", "PHASE2_COMPLETION/02_REAL_DATA_COMPLETENESS", "PHASE2_COMPLETION/02_REAL_DATA_COMPLETENESS")
    copy_from_arch("REAL_DATA_ANALYSIS", "PHASE3_COMPLETION/provenance", "PHASE3_COMPLETION/provenance")
    copy_from_arch("REAL_DATA_ANALYSIS", "PHASE3_COMPLETION/provenance_and_real_data_report.md", "PHASE3_COMPLETION/provenance_and_real_data_report.md")

    copy_from_arch("RED_TEAM", "PHASE1_COMPLETION/08_RED_TEAM", "PHASE1_COMPLETION/08_RED_TEAM")
    copy_from_arch("RED_TEAM", "PHASE2_COMPLETION/04_EXTERNAL_REVIEW", "PHASE2_COMPLETION/04_EXTERNAL_REVIEW")
    copy_from_arch("RED_TEAM", "PHASE2_COMPLETION/00_AUDIT", "PHASE2_COMPLETION/00_AUDIT")
    copy_from_arch("RED_TEAM", "ORIGINAL_RESEARCH/paper1-external-review_20261229", "ORIGINAL_RESEARCH/paper1-external-review_20261229")

    copy_from_arch("MANUSCRIPTS", "PHASE1_COMPLETION/09_MANUSCRIPT", "PHASE1_COMPLETION/09_MANUSCRIPT")
    copy_from_arch("MANUSCRIPTS", "PHASE2_COMPLETION/05_MANUSCRIPT", "PHASE2_COMPLETION/05_MANUSCRIPT")
    copy_from_arch("MANUSCRIPTS", "PHASE3_COMPLETION/manuscript", "PHASE3_COMPLETION/manuscript")
    copy_from_arch("MANUSCRIPTS", "PHASE3_COMPLETION/external_review", "PHASE3_COMPLETION/external_review")

    copy_from_arch("SUPPLEMENTARY_MATERIAL", "PHASE1_COMPLETION/10_SUPPLEMENTARY_MATERIAL", "PHASE1_COMPLETION/10_SUPPLEMENTARY_MATERIAL")
    copy_from_arch("SUPPLEMENTARY_MATERIAL", "PHASE2_COMPLETION/05_MANUSCRIPT/supplement.tex", "PHASE2_COMPLETION/supplement.tex")
    copy_from_arch("SUPPLEMENTARY_MATERIAL", "PHASE2_COMPLETION/05_MANUSCRIPT/build/supplement.pdf", "PHASE2_COMPLETION/supplement.pdf")

    # figures and tables: all author images and figure/table outputs in Phase 1/2
    for base in ["PHASE1_COMPLETION", "PHASE2_COMPLETION"]:
        copy_matching("FIGURES_AND_TABLES", base, lambda f: f.lower().endswith((".png", ".jpg", ".jpeg", ".eps")) or f.lower().endswith(".csv"))
    copy_matching("FIGURES_AND_TABLES", "ORIGINAL_RESEARCH", lambda f: f.lower().endswith((".png", ".jpg", ".jpeg")) and "fulltexts" not in f.lower())

    copy_from_arch("TESTS", "PHASE1_COMPLETION/11_REPRODUCIBILITY_PACKAGE", "PHASE1_COMPLETION/11_REPRODUCIBILITY_PACKAGE")
    copy_from_arch("TESTS", "PHASE2_COMPLETION/06_REPRODUCIBILITY", "PHASE2_COMPLETION/06_REPRODUCIBILITY")
    copy_from_arch("TESTS", "PHASE3_COMPLETION/phase3_audit.py", "PHASE3_COMPLETION/phase3_audit.py")
    copy_from_arch("TESTS", "PHASE3_COMPLETION/phase3_audit_output.txt", "PHASE3_COMPLETION/phase3_audit_output.txt")
    copy_from_arch("TESTS", "PHASE3_COMPLETION/phase1_tests_rerun.txt", "PHASE3_COMPLETION/phase1_tests_rerun.txt")
    copy_from_arch("TESTS", "PHASE3_COMPLETION/phase2_tests_rerun.txt", "PHASE3_COMPLETION/phase2_tests_rerun.txt")
    copy_from_arch("REPRODUCIBILITY", "PHASE3_COMPLETION/phase3_audit.py", "PHASE3_COMPLETION/phase3_audit.py")
    copy_from_arch("REPRODUCIBILITY", "PHASE1_COMPLETION/11_REPRODUCIBILITY_PACKAGE", "PHASE1_COMPLETION/11_REPRODUCIBILITY_PACKAGE")
    copy_from_arch("REPRODUCIBILITY", "PHASE2_COMPLETION/06_REPRODUCIBILITY", "PHASE2_COMPLETION/06_REPRODUCIBILITY")
    copy_from_arch("TESTS", "ORIGINAL_RESEARCH/dark-siren-cosmology-robustness_main/tests", "ORIGINAL_RESEARCH/dark-siren-cosmology-robustness_main/tests")
    copy_from_arch("REPRODUCIBILITY", "ORIGINAL_RESEARCH/dark-siren-cosmology-robustness_main/README.md", "ORIGINAL_RESEARCH/dark-siren-cosmology-robustness_main/README.md")

    copy_from_arch("LITERATURE", "PHASE1_COMPLETION/04_LITERATURE_AND_NOVELTY", "PHASE1_COMPLETION/04_LITERATURE_AND_NOVELTY")
    copy_from_arch("LITERATURE", "ORIGINAL_RESEARCH/finite-catalogue-research/03_COMPLETE_PRIOR_ART_REVIEW.md", "ORIGINAL_RESEARCH/finite-catalogue-research/03_COMPLETE_PRIOR_ART_REVIEW.md")
    copy_from_arch("LITERATURE", "ORIGINAL_RESEARCH/finite-catalogue-research/04_NOVELTY_COMPARISON_MATRIX.csv", "ORIGINAL_RESEARCH/finite-catalogue-research/04_NOVELTY_COMPARISON_MATRIX.csv")
    copy_matching("LITERATURE", "ORIGINAL_RESEARCH", lambda f: any(k in f.upper() for k in ["LITERATURE", "REFERENCE", "NOVELTY", "PRIOR_ART"]) and f.lower().endswith((".md", ".csv", ".json", ".txt")))

    copy_from_arch("FINAL_ASSESSMENTS", "PHASE1_COMPLETION/13_FINAL_ASSESSMENT", "PHASE1_COMPLETION/13_FINAL_ASSESSMENT")
    copy_from_arch("FINAL_ASSESSMENTS", "PHASE2_COMPLETION/07_FINAL_ASSESSMENT", "PHASE2_COMPLETION/07_FINAL_ASSESSMENT")
    copy_from_arch("FINAL_ASSESSMENTS", "PHASE2_COMPLETION/consolidated_report.md", "PHASE2_COMPLETION/consolidated_report.md")
    copy_from_arch("FINAL_ASSESSMENTS", "PHASE2_COMPLETION/PHASE2_CHANGES.md", "PHASE2_COMPLETION/PHASE2_CHANGES.md")
    for label in ["scientific_audit_report.md", "math_novelty_assessment.md", "author_input_register.md", "publication_costs_and_venues.md"]:
        copy_from_arch("FINAL_ASSESSMENTS", "PHASE3_COMPLETION/" + label, "PHASE3_COMPLETION/" + label)
    copy_matching("FINAL_ASSESSMENTS", "ORIGINAL_RESEARCH", lambda f: any(k in f.upper() for k in ["FINAL_", "COMPLETION_REPORT", "MISSION_STATUS", "VERDICT", "ASSESSMENT"]) and f.lower().endswith((".md", ".txt", ".csv", ".pdf")))

    os.makedirs(os.path.join(ARCH, "HASH_MANIFESTS"), exist_ok=True)
    for label, src_rel in [("PHASE1_FINAL_HASHES.txt", "PHASE1_COMPLETION/FINAL_HASHES.txt"),
                           ("PHASE2_FINAL_HASHES.txt", "PHASE2_COMPLETION/FINAL_HASHES.txt")]:
        s = os.path.join(ARCH, src_rel)
        if os.path.exists(s):
            d = os.path.join(ARCH, "HASH_MANIFESTS", label)
            shutil.copy2(s, d)
            add_index(d, "FREEBUFF_ARCHIVE/" + src_rel, "HASH_MANIFESTS", False)
    # original manifests
    for dp, dn, fn in os.walk(os.path.join(ARCH, "ORIGINAL_RESEARCH")):
        for f in fn:
            if f == "FINAL_HASHES.txt":
                s = os.path.join(dp, f)
                rel = os.path.relpath(s, ARCH).replace(os.sep, "/")
                d = os.path.join(ARCH, "HASH_MANIFESTS", "ORIGINAL", rel)
                os.makedirs(os.path.dirname(d), exist_ok=True)
                shutil.copy2(s, d)
                add_index(d, "FREEBUFF_ARCHIVE/" + rel, "HASH_MANIFESTS", False)

    audit_original_omissions()

    # worktree provenance note
    wt_lines = ["# Original research packages: scope and provenance", "",
                "The archive contains snapshots of all dark-siren research packages in the workspace.", "",
                "| Snapshot | Files | Notes |", "|---|---|---|"]
    for pkg in ORIGINALS:
        d = os.path.join(ARCH, "ORIGINAL_RESEARCH", pkg)
        n = sum(len(fn) for _, _, fn in os.walk(d))
        wt_lines.append(f"| `ORIGINAL_RESEARCH/{pkg}` | {n} | Working-tree snapshot; nested `.git`, caches, third-party full texts and private session logs are excluded and listed in `EXCLUSIONS_AND_REDISTRIBUTION.md`. |")
    wt_lines += ["", "The two worktree snapshots correspond to existing remote research branches:",
                 "- `dark-siren-worktree-61e97a54`: branch `research/bayesian-modular-calibration-phase1-3-20261212`, commit `61e97a54ff679d741fc32812eac2d9829d20ad76` (plus untracked working files).",
                 "- `modular-calibration-worktree-5afeaa0d`: branch `research/bayesian-modular-calibration-phaseI-pagelevel-20261214`, commit `5afeaa0d8527a5cebccad83377ff09b6207f1428` (plus untracked working files).",
                 "", "The unrelated `hamilton-astronomy` repository and `.freebuff` application configuration are outside the dark-siren programme and are not part of this archive."]
    with open(os.path.join(ARCH, "SOURCE_PACKAGES_AND_WORKTREES.md"), "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(wt_lines) + "\n")

    # exclusion register
    ex_lines = ["# Exclusions and Redistribution Register", "",
                "Every file not uploaded is listed below with a reason and, where possible, retrieval instructions.", "",
                "## Summary", ""]
    from collections import Counter
    cnt = Counter(e["reason"] for e in exclusions)
    for r, c in cnt.items():
        ex_lines.append(f"- {c} files: {r}")
    ex_lines += ["", "## Excluded files", "", "| Source path | Size (bytes) | SHA-256 | Reason | Retrieval |", "|---|---|---|---|---|"]
    for e in sorted(exclusions, key=lambda x: x["source_path"]):
        ex_lines.append(f"| `{e['source_path']}` | {e['size_bytes']} | `{e['sha256']}` | {e['reason']} | {e['retrieval']} |")
    ex_lines += ["", "## Redacted files (content preserved with emails removed)", "", "| Original path | Archive path | Original SHA-256 | Archive SHA-256 | Reason |", "|---|---|---|---|---|"]
    for r in sorted(redactions, key=lambda x: x["original_path"]):
        ex_lines.append(f"| `{r['original_path']}` | `{r['archive_path']}` | `{r['original_sha256']}` | `{r['archive_sha256']}` | {r['reason']} |")
    with open(os.path.join(ARCH, "EXCLUSIONS_AND_REDISTRIBUTION.md"), "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(ex_lines) + "\n")

    # README
    readme = """# FREEBUFF Dark-Siren Research Archive

This branch is the complete, verifiable archive of the dark-siren cosmology research programme led by the Freebuff work. It is separate from all research branches and does not modify them.

## Structure

- `PHASE1_COMPLETION/`: exact snapshot of `FREEBUFF_DARK_SIREN_COMPLETION/` (Phase 1).
- `PHASE2_COMPLETION/`: exact snapshot of `FREEBUFF_DARK_SIREN_PHASE2/` (Phase 2).
- `PHASE3_COMPLETION/`: exact snapshot of `FREEBUFF_DARK_SIREN_PHASE3/` (Phase 3 audit, informative-selection study, SDSS provenance, final manuscript, external review package and verification outputs).
- `ORIGINAL_RESEARCH/`: snapshots of all original dark-siren research packages and the original repository working tree.
- `INDEPENDENT_REPRODUCTION/`: reproduction scripts, data provenance and reproducibility materials.
- `H0_DISCREPANCY/`: attribution and mechanism tests.
- `MATHEMATICAL_RESULTS/`: proofs, counterexamples and mathematical reassessment.
- `SIMULATIONS/`: simulation code, configurations and results.
- `REAL_DATA_ANALYSIS/`: real-data diagnostics and SDSS completeness outputs.
- `RED_TEAM/`: internal red-team reviews, audits and review-package drafts.
- `MANUSCRIPTS/`: manuscript sources, compiled PDFs and submission materials.
- `SUPPLEMENTARY_MATERIAL/`: supplementary sources and PDFs.
- `FIGURES_AND_TABLES/`: author-created figures, tables and data tables.
- `TESTS/`: test suites and test outputs.
- `REPRODUCIBILITY/`: instructions, environment files and verification scripts.
- `LITERATURE/`: literature-review reports, reference records and novelty assessments.
- `FINAL_ASSESSMENTS/`: final verdicts, gate assessments and completion reports.
- `HASH_MANIFESTS/`: SHA-256 manifests, including the archive manifest and a hash verifier.

## What is not uploaded

Third-party paper full texts and extracted full-text files are not redistributed for copyright reasons. Private session transcripts, generated bytecode caches and nested `.git` directories are also excluded. Three documents containing personal email addresses are archived in redacted form. Every excluded or redacted file is listed in `EXCLUSIONS_AND_REDISTRIBUTION.md` with size, SHA-256, reason and retrieval instructions where available.

## Verification

`HASH_MANIFESTS/ARCHIVE_SHA256_MANIFEST.txt` lists the SHA-256 of every archived file except itself. To verify a fresh clone, run:

```bash
python HASH_MANIFESTS/verify_archive_hashes.py
```

The script recalculates every hash and reports each match and mismatch. `HASH_VERIFICATION_REPORT.md` records the remote verification performed after push.

## Provenance

Phase 1, Phase 2 and Phase 3 packages retain their original filenames and relative paths. Original packages are snapshotted under `ORIGINAL_RESEARCH/<original-package-name>/`. See `SOURCE_PACKAGES_AND_WORKTREES.md` for the package and worktree list.

Repository: https://github.com/vedantkushwah033-blip/dark-siren-cosmology-robustness
Branch: `archive/dark-siren-freebuff-complete-20261231`
"""
    with open(os.path.join(ARCH, "README.md"), "w", encoding="utf-8", newline="\n") as fh:
        fh.write(readme)
    with open(os.path.join(ARCH, ".gitattributes"), "w", encoding="utf-8", newline="\n") as fh:
        fh.write("* -text\n")
    # hash verification report from Phase 3 archival evidence
    hv_src = os.path.join(WS, PHASE3, "archival", "HASH_VERIFICATION_REPORT.md")
    if os.path.exists(hv_src):
        shutil.copy2(hv_src, os.path.join(ARCH, "HASH_VERIFICATION_REPORT.md"))
        add_index(os.path.join(ARCH, "HASH_VERIFICATION_REPORT.md"), "generated:hash_verification_report", "ARCHIVE_DOC", False)
    add_index(os.path.join(ARCH, "README.md"), "generated:archive_readme", "ARCHIVE_DOC", False)
    add_index(os.path.join(ARCH, "EXCLUSIONS_AND_REDISTRIBUTION.md"), "generated:exclusions_register", "ARCHIVE_DOC", False)
    add_index(os.path.join(ARCH, "SOURCE_PACKAGES_AND_WORKTREES.md"), "generated:package_provenance", "ARCHIVE_DOC", False)

    # verifier script
    verifier = '''"""Verify every file in FREEBUFF_ARCHIVE against ARCHIVE_SHA256_MANIFEST.txt."""
from __future__ import annotations
import hashlib, os, sys

def wp(path):
    if os.name == "nt":
        p = os.path.abspath(path)
        pref = chr(92) + chr(92) + "?" + chr(92)
        if not p.startswith(pref):
            return pref + p
    return path

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MANIFEST = os.path.join(ROOT, "HASH_MANIFESTS", "ARCHIVE_SHA256_MANIFEST.txt")
ok = 0
bad = []
missing = []
for line in open(MANIFEST, encoding="utf-8"):
    line = line.rstrip("\\n")
    if not line:
        continue
    h, rel = line.split(" *", 1)
    p = os.path.join(ROOT, rel)
    if not os.path.isfile(wp(p)):
        missing.append(rel)
        continue
    hh = hashlib.sha256(open(wp(p), "rb").read()).hexdigest()
    if hh == h:
        ok += 1
    else:
        bad.append((rel, h, hh))
print(f"MATCH {ok}")
print(f"MISMATCH {len(bad)}")
print(f"MISSING {len(missing)}")
for rel, h, hh in bad:
    print("MISMATCH_FILE", rel, h, hh)
for rel in missing:
    print("MISSING_FILE", rel)
raise SystemExit(1 if (bad or missing) else 0)
'''
    with open(os.path.join(ARCH, "HASH_MANIFESTS", "verify_archive_hashes.py"), "w", encoding="utf-8", newline="\n") as fh:
        fh.write(verifier)

    # write index CSV (excluding manifest itself)
    index_rows.sort(key=lambda r: r["archive_path"])
    with open(os.path.join(ARCH, "ARCHIVE_FILE_INDEX.csv"), "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["archive_path", "source_path", "size_bytes", "sha256", "category", "redacted"])
        w.writeheader()
        w.writerows(index_rows)

    # write archive manifest over all files except manifest itself
    manifest_path = os.path.join(ARCH, "HASH_MANIFESTS", "ARCHIVE_SHA256_MANIFEST.txt")
    entries = []
    base = wp(ARCH)
    for dp, dn, fn in os.walk(base):
        for f in fn:
            p = os.path.join(dp, f)
            rel = os.path.relpath(p, base).replace(os.sep, "/")
            if rel == "HASH_MANIFESTS/ARCHIVE_SHA256_MANIFEST.txt":
                continue
            entries.append((sha256(p), rel))
    entries.sort(key=lambda x: x[1])
    with open(wp(manifest_path), "w", encoding="utf-8", newline="\n") as fh:
        for h, rel in entries:
            fh.write(f"{h} *{rel}\n")
    total_size = sum(os.path.getsize(os.path.join(dp, f)) for dp, _, fn in os.walk(base) for f in fn)
    print("archive files (incl manifest):", len(entries) + 1)
    print("archive size bytes:", total_size)
    print("excluded:", len(exclusions), "redacted:", len(redactions))


if __name__ == "__main__":
    main()
