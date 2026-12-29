"""Download raw counts and sample tables of mouse spaceflight datasets from NASA OSDR.

EXPLORATORY analysis (not part of Experiment A or Experiment B).

Purpose: provide the data needed to test whether the signal that translates
from mouse to human (mitochondrial, PC3/PC4/PC6) reappears in other mouse
tissues flown in space (see multitissue_spaceflight.py, reference_sensitivity.py
and subspace_capture.py). The human muscle-on-chip datasets OSD-684 and OSD-937
used by human_muscle_chip.py are downloaded by passing them as arguments.

Inputs:
    NASA OSDR file API (https://osdr.nasa.gov/osdr/data/osd/files/<n>); network required.

Outputs:
    RAW_DIR / "osdr_multitissue" / "<OSD-xxx>_counts.csv"
    RAW_DIR / "osdr_multitissue" / "<OSD-xxx>_samples.csv"
    RAW_DIR / "osdr_multitissue" / "manifest.json"
Files that already exist are not downloaded again.

How to run:
    python scripts/exploratory/download_osdr_multitissue.py [OSD-xxx ...]
Without arguments the PANEL below is downloaded.
"""

from __future__ import annotations

import json
import sys
import time
import urllib.request

from transcomp_r.utils.paths import RAW_DIR

OUT = RAW_DIR / "osdr_multitissue"
API = "https://osdr.nasa.gov/osdr/data/osd/files/{n}"
BASE = "https://osdr.nasa.gov"
USER_AGENT = {"User-Agent": "Mozilla/5.0 (research script)"}

# (accession, tissue, mission) -- only datasets with a clear Flight vs Ground Control design
PANEL = [
    ("OSD-103", "quadriceps", "RR-1"), ("OSD-104", "soleus", "RR-1"),
    ("OSD-105", "tibialis anterior", "RR-1"), ("OSD-101", "gastrocnemius", "RR-1"),
    ("OSD-99", "EDL muscle", "RR-1"), ("OSD-98", "adrenal", "RR-1"),
    ("OSD-100", "eye", "RR-1"), ("OSD-102", "kidney", "RR-1"), ("OSD-48", "liver", "RR-1"),
    ("OSD-173", "liver", "STS-135"), ("OSD-270", "heart", "RR-3"), ("OSD-599", "heart", "RR-?"),
    ("OSD-240", "dorsal skin", "RR-5"), ("OSD-241", "femoral skin", "RR-5"),
    ("OSD-244", "thymus", "RR-6"), ("OSD-245", "liver", "RR-6"), ("OSD-248", "lung", "RR-6"),
    ("OSD-247", "colon", "RR-6"), ("OSD-243", "dorsal skin", "RR-6"), ("OSD-246", "spleen", "RR-6"),
    ("OSD-420", "spleen", "RR-9"), ("OSD-421", "thymus", "RR-9"),
    ("OSD-463", "liver", "RR-23"), ("OSD-464", "lung", "RR-23"), ("OSD-506", "spleen", "RR-23"),
    ("OSD-512", "adrenal", "RR-23"), ("OSD-513", "kidney", "RR-23"), ("OSD-515", "thymus", "RR-23"),
    ("OSD-525", "cerebellum", "RR-23"), ("OSD-576", "tibialis anterior", "RR-23"),
    ("OSD-770", "soleus", "RR-23"), ("OSD-397", "retina", "RR-?"), ("OSD-255", "retina", "RR-9"),
    ("OSD-352", "brain", "RR-?"), ("OSD-419", "gastrocnemius", "RR-1"), ("OSD-326", "quadriceps", "?"),
    ("OSD-665", "EDL muscle", "?"), ("OSD-666", "quadriceps", "?"), ("OSD-162", "eye", "RR-3"),
    ("OSD-163", "kidney", "RR-3"), ("OSD-137", "liver", "RR-3"), ("OSD-161", "adrenal", "RR-3"),
]


def get(url: str) -> bytes:
    """HTTP GET with up to three attempts."""
    for attempt in range(3):
        try:
            request = urllib.request.Request(url, headers=USER_AGENT)
            with urllib.request.urlopen(request, timeout=120) as response:
                return response.read()
        except Exception:  # noqa: BLE001
            if attempt == 2:
                raise
            time.sleep(3)
    raise RuntimeError(f"could not download {url}")


def pick(files: list[dict]) -> dict[str, dict | None]:
    """Choose the unnormalised-counts file and the sample table of one study."""
    names = {f["file_name"]: f for f in files}
    counts = None
    for pattern in ("RSEM_Unnormalized_Counts_GLbulkRNAseq.csv", "STAR_Unnormalized_Counts_GLbulkRNAseq.csv",
                    "Unnormalized_Counts.csv", "Unnormalized_Counts_GLbulkRNAseq.csv"):
        for name, f in names.items():
            if name.endswith(pattern) and "rRNArm" not in name:
                counts = f
                break
        if counts:
            break
    samples = None
    for pattern in ("SampleTable_GLbulkRNAseq.csv", "runsheet.csv", "SampleTable.csv"):
        for name, f in names.items():
            if name.endswith(pattern):
                samples = f
                break
        if samples:
            break
    return {"counts": counts, "samples": samples}


def main() -> None:
    accessions = sys.argv[1:] or [a for a, _, _ in PANEL]
    OUT.mkdir(parents=True, exist_ok=True)
    manifest = {}
    for acc in accessions:
        number = acc.split("-")[1]
        try:
            listing = json.loads(get(API.format(n=number)))
            study = list(listing["studies"].values())[0]
            selected = pick(study["study_files"])
            row = {"accession": acc}
            for kind, f in selected.items():
                if f is None:
                    row[kind] = None
                    continue
                dest = OUT / f"{acc}_{kind}.csv"
                if not dest.exists():
                    dest.write_bytes(get(BASE + f["remote_url"]))
                row[kind] = f["file_name"]
            manifest[acc] = row
            print(f"{acc}: counts={row['counts']} samples={row['samples']}")
        except Exception as e:  # noqa: BLE001
            manifest[acc] = {"accession": acc, "error": str(e)[:120]}
            print(f"{acc}: ERROR {e}")
    (OUT / "manifest.json").write_text(json.dumps(manifest, indent=1))


if __name__ == "__main__":
    main()
