"""Fetch SDSS DR18 galaxies in the GW230529 99% sky box and save CSV files."""
from __future__ import annotations
import csv, json, os, requests

BASE = "https://skyserver.sdss.org/dr18/SkyServerWS/SearchTools/SqlSearch"
OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "results")

QUERIES = {
    "sdss_gw230529_spec.csv": (
        "SELECT s.specObjID, s.bestObjID, s.ra, s.dec, s.z, s.zErr, s.zWarning, "
        "p.modelMag_r, p.modelMag_g, p.type AS photoType, p.clean "
        "FROM SpecObjAll s JOIN PhotoPrimary p ON s.bestObjID = p.objID "
        "WHERE s.ra BETWEEN 0.0 AND 6.3 AND s.dec BETWEEN -1.5 AND 1.5 "
        "AND s.z BETWEEN 0.005 AND 0.12 AND s.class = 'GALAXY' AND s.zWarning = 0 "
        "ORDER BY s.ra, s.dec"
    ),
    "sdss_gw230529_photo.csv": (
        "SELECT objID, ra, dec, modelMag_r, modelMag_g, type AS photoType, clean "
        "FROM PhotoPrimary WHERE ra BETWEEN 0.0 AND 6.3 AND dec BETWEEN -1.5 AND 1.5 "
        "AND modelMag_r < 17.77 AND type = 3 ORDER BY ra, dec"
    ),
}

def main() -> int:
    os.makedirs(OUT, exist_ok=True)
    meta = {"source": BASE, "survey": "SDSS DR18 SkyServer SQL", "event": "GW230529_181500",
            "box": {"ra_min": 0.0, "ra_max": 6.3, "dec_min": -1.5, "dec_max": 1.5},
            "queries": {}}
    for name, sql in QUERIES.items():
        r = requests.get(BASE, params={"cmd": sql, "format": "json"}, timeout=120)
        r.raise_for_status()
        payload = r.json()
        rows = payload[0]["Rows"] if isinstance(payload, list) else payload["Rows"]
        path = os.path.join(OUT, name)
        with open(path, "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
            w.writeheader(); w.writerows(rows)
        meta["queries"][name] = {"sql": sql, "n_rows": len(rows), "columns": list(rows[0].keys())}
        print(name, len(rows))
    with open(os.path.join(OUT, "sdss_query_meta.json"), "w", encoding="utf-8") as fh:
        json.dump(meta, fh, indent=2)
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
