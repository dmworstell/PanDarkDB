#!/usr/bin/env python3
"""Check upstream GENCODE and Dfam releases against pipeline/versions.json."""
import json
import re
import sys
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
VERS_PATH = ROOT / "pipeline" / "versions.json"

def fetch_text(url: str, timeout: int = 12) -> str:
    req = urllib.request.Request(url, headers={"User-Agent": "PanDarkDB-version-check/1.0"})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return r.read().decode("utf-8", errors="replace")

def main():
    cfg = json.loads(VERS_PATH.read_text(encoding="utf-8"))
    cur_gc = int(cfg["gencode"]["release"])
    cur_dfam = str(cfg["repeatmasker"]["dfam_version"])
    updates = 0
    failed = 0

    try:
        html = fetch_text(cfg["gencode"]["index_url"])
        rels = sorted({int(m) for m in re.findall(r"release_(\d+)", html)})
        if not rels:
            failed += 1
            print(f"GENCODE: pinned v{cur_gc}, UNKNOWN (could not parse any release_N from index)")
        else:
            latest_gc = rels[-1]
            status = "UP TO DATE" if latest_gc == cur_gc else f"UPDATE AVAILABLE (v{cur_gc} -> v{latest_gc})"
            if latest_gc > cur_gc:
                updates += 1
            print(f"GENCODE: pinned v{cur_gc}, latest upstream v{latest_gc} — {status}")
    except Exception as exc:
        failed += 1
        print(f"GENCODE: pinned v{cur_gc}, UNKNOWN / check failed ({exc})")

    try:
        html = fetch_text(cfg["repeatmasker"]["dfam_index_url"])
        rels = sorted({m for m in re.findall(r"Dfam_(\d+\.\d+)/", html)}, key=lambda s: [int(x) for x in s.split(".")])
        if not rels:
            failed += 1
            print(f"Dfam:    pinned {cur_dfam}, UNKNOWN (could not parse any Dfam_X.Y from index)")
        else:
            latest_dfam = rels[-1]
            status = "UP TO DATE" if latest_dfam == cur_dfam else f"UPDATE AVAILABLE ({cur_dfam} -> {latest_dfam})"
            if [int(x) for x in latest_dfam.split(".")] > [int(x) for x in cur_dfam.split(".")]:
                updates += 1
            print(f"Dfam:    pinned {cur_dfam}, latest upstream {latest_dfam} — {status}")
    except Exception as exc:
        failed += 1
        print(f"Dfam:    pinned {cur_dfam}, UNKNOWN / check failed ({exc})")

    if failed:
        print(f"\nCHECK FAILED / UNKNOWN: {failed} upstream lookup(s) failed or could not be parsed.")
        sys.exit(1)
    if updates:
        print("\nTo update GENCODE on Pax:")
        print("  sbatch --export=ALL,GC_VER=<latest> /cluster/tufts/coffinlab/dworst01/pandarkdb_rebuild_20261217/sbatch/update_gencode_release.sbatch")
        sys.exit(2)
    print("\nAll checked upstream references match pipeline/versions.json.")

if __name__ == "__main__":
    main()
