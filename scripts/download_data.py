"""
SPARC NGC 2403 Data Acquisition with Immutable Commit-SHA Provenance
===================================================================
Retrieves NGC2403_rotmod.dat from a pinned commit SHA of Rotmod_LTG,
preserves the exact raw bytes at data/raw/NGC2403_rotmod.dat, records its
SHA-256, and converts to data/sparc_ngc2403.csv without lossy re-rounding.
"""
from __future__ import annotations

import hashlib
import os
import urllib.request

PINNED_COMMIT = "84b581a5a197975ee7b21314a82e843d1e748a07"
UPSTREAM_URL = f"https://raw.githubusercontent.com/carsondowns-cte/Rotmod_LTG/{PINNED_COMMIT}/NGC2403_rotmod.dat"
EXPECTED_RAW_SHA256 = "9be193eccc5c363e74d04270290d831738f41ec9225a3b2c95353fd3812170b8"


def download_sparc_data() -> None:
    os.makedirs("data/raw", exist_ok=True)
    raw_path = os.path.join("data", "raw", "NGC2403_rotmod.dat")
    target_path = os.path.join("data", "sparc_ngc2403.csv")

    print(f"Downloading pinned SPARC NGC 2403 data from {UPSTREAM_URL}...")
    req = urllib.request.Request(UPSTREAM_URL, headers={"User-Agent": "galaxy-rotation-reproducibility/1.1"})
    with urllib.request.urlopen(req, timeout=15) as response:
        raw_bytes = response.read()

    raw_sha = hashlib.sha256(raw_bytes).hexdigest()
    if raw_sha != EXPECTED_RAW_SHA256:
        raise ValueError(f"Upstream raw SHA-256 mismatch: expected {EXPECTED_RAW_SHA256}, got {raw_sha}")

    with open(raw_path, "wb") as rf:
        rf.write(raw_bytes)

    content = raw_bytes.decode("utf-8")
    output_lines = ["radius_kpc,velocity_kms,error_kms,v_gas,v_disk,v_bulge"]
    records_count = 0
    last_radius = -1.0

    for line_idx, raw_line in enumerate(content.splitlines()):
        line = raw_line.strip()
        if not line or line.startswith("#"):
            continue
        parts = line.split()
        if len(parts) < 6:
            continue
        radius = float(parts[0])
        vobs = float(parts[1])
        errv = float(parts[2])
        float(parts[3])
        float(parts[4])
        float(parts[5])
        if radius <= 0 or vobs <= 0 or errv <= 0:
            raise ValueError(f"Non-positive value at line {line_idx}: {line}")
        if radius <= last_radius:
            raise ValueError(f"Radius not strictly increasing at line {line_idx}: {radius} <= {last_radius}")
        last_radius = radius
        records_count += 1
        # Preserve exact upstream numeric representation without lossy re-rounding
        output_lines.append(",".join(parts[:6]))

    if records_count != 73:
        raise ValueError(f"Expected 73 data points, parsed {records_count}")

    with open(target_path, "w", encoding="utf-8") as f:
        f.write("\n".join(output_lines) + "\n")

    print(f"Saved raw ({raw_sha[:12]}...) and CSV ({records_count} rows) cleanly.")


if __name__ == "__main__":
    download_sparc_data()
