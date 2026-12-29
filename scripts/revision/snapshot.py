"""SHA-256 manifest of every file under results/, configs/, docs/ and scripts/ (excluding revision outputs).

Run before and after the revision analyses; the two manifests must agree on every original file.
Usage: python scripts/revision/snapshot.py OUTFILE
"""
import hashlib, sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
rows = []
for top in ("results", "configs", "docs", "scripts", "src"):
    for p in sorted((ROOT / top).rglob("*")):
        rel = p.relative_to(ROOT).as_posix()
        if not p.is_file() or "__pycache__" in rel or rel.startswith(("results/revision", "docs/revision_2026-11", "scripts/revision")):
            continue
        rows.append(f"{hashlib.sha256(p.read_bytes()).hexdigest()}  {rel}")
Path(sys.argv[1]).write_text("\n".join(rows) + "\n", encoding="utf-8")
print(len(rows), "files")
