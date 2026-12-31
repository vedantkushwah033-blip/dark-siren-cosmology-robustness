import json, hashlib, os, subprocess
root = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
mission = os.path.join(root, "mission_20261229")
pre = json.load(open(os.path.join(mission, "results", "preflight_env.json")))


def sha(p):
    h = hashlib.sha256()
    h.update(open(p, "rb").read())
    return h.hexdigest()


old_ok = True
changed = []
for f, h in pre["old_files"].items():
    p = os.path.join(root, f)
    if not os.path.exists(p) or sha(p) != h:
        old_ok = False
        changed.append(f)
for f, h in pre["old_code_hashes"].items():
    p = os.path.join(root, "code", f)
    if not os.path.exists(p) or sha(p) != h:
        old_ok = False
        changed.append("code/" + f)
ws = os.path.dirname(root)
git_rows = {}
for name, path in [("main", os.path.join(ws, "dark-siren-cosmology-robustness")),
                   ("worktree61", os.path.join(ws, "dark-siren-worktree-61e97a54")),
                   ("modular", os.path.join(ws, "modular-calibration-worktree-5afeaa0d"))]:
    if os.path.isdir(path):
        head = subprocess.check_output(["git", "-C", path, "rev-parse", "HEAD"], text=True).strip()
        br = subprocess.check_output(["git", "-C", path, "rev-parse", "--abbrev-ref", "HEAD"], text=True).strip()
        st = subprocess.check_output(["git", "-C", path, "status", "--porcelain"], text=True).strip().splitlines()
        key = {"main": "main", "worktree61": "worktree61", "modular": "modular"}[name]
        exp = pre.get(key, {})
        git_rows[name] = {"head": head, "expected_head": exp.get("head"), "branch": br,
                          "status": st, "status_matches_preflight": st == exp.get("status")}
audit = {"old_files_unchanged": old_ok, "changed_old_files": changed, "git": git_rows,
         "note": "Old file/code hashes compared to preflight_env.json; manifest in results/MISSION_SHA256SUMS.json (manifest itself excluded)."}
apath = os.path.join(mission, "results", "final_preservation_audit.json")
json.dump(audit, open(apath, "w"), indent=2)
man = {}
for dp, dn, fn in os.walk(mission):
    if "__pycache__" in dp:
        continue
    for f in sorted(fn):
        p = os.path.join(dp, f)
        rel = os.path.relpath(p, mission).replace(os.sep, "/")
        if rel == "results/MISSION_SHA256SUMS.json":
            continue
        man[rel] = sha(p)
json.dump(man, open(os.path.join(mission, "results", "MISSION_SHA256SUMS.json"), "w"), indent=2)
print("old files unchanged:", old_ok, "changed:", changed)
print("mission files hashed:", len(man))
for k, v in git_rows.items():
    print(k, "HEAD", v["head"][:12], "branch", v["branch"], "status", v["status"][:2], "matches_preflight", v["status_matches_preflight"])
print("audit written")
