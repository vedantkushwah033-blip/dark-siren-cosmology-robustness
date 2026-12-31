#!/usr/bin/env python3
"""Independent source->backup hash audit (reads actual files; no prior hash records used)."""
import os,hashlib,csv,sys
SRC="/home/claude/dark-siren-cosmology-robustness"; DST="/root/external_backup_20261203/dark-siren-cosmology-robustness"
OUT=os.path.join(SRC,"research_completion/15_final_preservation")
EXCL_DIRS={"__pycache__",".pytest_cache"}
def h(p):
    s=hashlib.sha256()
    with open(p,"rb") as f:
        for b in iter(lambda:f.read(1<<20),b""): s.update(b)
    return s.hexdigest()
rows=[];exc=0
for r,d,fs in os.walk(SRC):
    d[:]=[x for x in d if x not in EXCL_DIRS]
    if os.path.abspath(r).startswith(os.path.join(SRC,"research_completion/15_final_preservation")): continue
    for f in fs:
        if f.endswith(".pyc"): continue
        o=os.path.join(r,f); rel=os.path.relpath(o,SRC); a=os.path.join(DST,rel)
        try: os_=os.path.getsize(o); oh=h(o)
        except Exception as e: rows.append([o,a,"","","","","","SOURCE_INACCESSIBLE"]);continue
        if not os.path.exists(a): rows.append([o,a,os_,"",oh,"","no","ARCHIVE_MISSING"]);continue
        as_=os.path.getsize(a); ah=h(a)
        st="VERIFIED_IDENTICAL" if oh==ah and os_==as_ else ("SIZE_MISMATCH" if os_!=as_ else "HASH_MISMATCH")
        rows.append([o,a,os_,as_,oh,ah,"yes" if oh==ah else "no",st])
w=csv.writer(open(os.path.join(OUT,"SOURCE_ARCHIVE_HASH_AUDIT_REVERIFY_2.csv"),"w",newline=""))
w.writerow(["original_path","archive_path","original_size","archive_size","original_sha256","archive_sha256","hash_match","status"]);w.writerows(rows)
from collections import Counter
print(Counter(r[-1] for r in rows),len(rows),sum(int(r[2]) for r in rows if r[2]!=""))
