"""Verify every file in FREEBUFF_ARCHIVE against ARCHIVE_SHA256_MANIFEST.txt."""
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
    line = line.rstrip("\n")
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
