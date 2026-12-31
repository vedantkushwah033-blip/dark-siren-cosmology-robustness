"""Query SDSS DR18 for magnitude counts and spectroscopic completeness in the sky box.

Saves aggregate counts only. Uses the same sky box as the preserved extract.
"""
from __future__ import annotations
import json, os, urllib.parse, urllib.request

HERE = os.path.dirname(os.path.abspath(__file__))
BASE = "https://skyserver.sdss.org/dr18/SkyServerWS/SearchTools/SqlSearch"
BOX = "ra BETWEEN 0.0 AND 6.3 AND dec BETWEEN -1.5 AND 1.5"

QUERIES = {
    "photo_counts_r": f"""
        SELECT CAST(FLOOR(modelMag_r * 2) / 2 AS FLOAT) AS rbin, COUNT(*) AS n
        FROM PhotoPrimary
        WHERE {BOX} AND modelMag_r < 19.0 AND type = 3
        GROUP BY CAST(FLOOR(modelMag_r * 2) / 2 AS FLOAT)
        ORDER BY rbin
    """,
    "spec_counts_r": f"""
        SELECT CAST(FLOOR(p.modelMag_r * 2) / 2 AS FLOAT) AS rbin, COUNT(*) AS n
        FROM SpecObjAll s JOIN PhotoPrimary p ON s.bestObjID = p.objID
        WHERE s.ra BETWEEN 0.0 AND 6.3 AND s.dec BETWEEN -1.5 AND 1.5
          AND p.modelMag_r < 19.0 AND s.class = 'GALAXY' AND s.zWarning = 0
        GROUP BY CAST(FLOOR(p.modelMag_r * 2) / 2 AS FLOAT)
        ORDER BY rbin
    """,
    "spec_counts_r_z012": f"""
        SELECT CAST(FLOOR(p.modelMag_r * 2) / 2 AS FLOAT) AS rbin, COUNT(*) AS n
        FROM SpecObjAll s JOIN PhotoPrimary p ON s.bestObjID = p.objID
        WHERE s.ra BETWEEN 0.0 AND 6.3 AND s.dec BETWEEN -1.5 AND 1.5
          AND p.modelMag_r < 19.0 AND s.class = 'GALAXY' AND s.zWarning = 0
          AND s.z BETWEEN 0.005 AND 0.12
        GROUP BY CAST(FLOOR(p.modelMag_r * 2) / 2 AS FLOAT)
        ORDER BY rbin
    """,
}


def fetch(sql, timeout=120):
    data = urllib.parse.urlencode({"cmd": sql, "format": "json"}).encode()
    req = urllib.request.Request(BASE + "?" + data.decode())
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        payload = json.loads(resp.read().decode())
    if isinstance(payload, list):
        for item in payload:
            if item.get("TableName") == "Table1" or "Rows" in item:
                return item["Rows"]
    return payload.get("Rows", [])


def main():
    out = {"source": BASE, "box": "ra 0-6.3, dec -1.5 to 1.5", "queries": {}}
    for name, sql in QUERIES.items():
        rows = fetch(sql)
        out["queries"][name] = {"rows": rows, "sql": " ".join(sql.split())}
        print(name, len(rows), rows[:3], flush=True)
    with open(os.path.join(HERE, "sdss_completeness_counts.json"), "w") as fh:
        json.dump(out, fh, indent=2)


if __name__ == "__main__":
    main()
