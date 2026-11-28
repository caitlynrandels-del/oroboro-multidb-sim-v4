#!/usr/bin/env python3
"""Shareable zip: /workspace/oroboro-multidb-sponge-results-v4.zip (<25 MB, no file >90 MB). Excludes raw downloads >5 MB and raw sweep gz >3 MB and per-batch
parts_*/batch_*.csv.gz checkpoints
(listed in ZIP_MANIFEST.txt with sizes; they stay on the box)."""
import os, zipfile
B = os.path.abspath(os.path.join(os.path.dirname(__file__), "..")); OUT = "/workspace/oroboro-multidb-sponge-results-v4.zip"
inc, exc, parts_exc = [], [], []
for root, dirs, files in os.walk(B):
    dirs[:] = [d for d in dirs if d not in ("__pycache__", "superseded_unstable_big")]
    for f in files:
        p = os.path.join(root, f); rel = os.path.relpath(p, B); sz = os.path.getsize(p)
        if rel.startswith("data/sweep/parts_") and f.endswith(".csv.gz"):
            parts_exc.append(sz); continue  # per-batch raw checkpoints (stay on the box)
        big_raw = (rel.startswith("data/raw") and sz > 5e6) or (rel.startswith("data/sweep/raw_") and sz > 3e6) or sz > 20e6
        (exc if big_raw or f.startswith(".staged_") else inc).append((rel, sz))
man = "Included files: %d\nExcluded (kept on the box at /workspace/oroboro-multidb-sim-v4/, too large for the share zip):\n" % len(inc) + \
      "\n".join(f"  {r}  {s/1e6:.1f} MB" for r, s in exc) + \
      f"\n  data/sweep/parts_*/batch_*.csv.gz  ({len(parts_exc)} per-batch raw run checkpoints, {sum(parts_exc)/1e6:.1f} MB total)"
with zipfile.ZipFile(OUT, "w", zipfile.ZIP_DEFLATED, compresslevel=9) as z:
    for r, _ in inc: z.write(os.path.join(B, r), "oroboro-multidb-sim-v4/" + r)
    z.writestr("oroboro-multidb-sim-v4/ZIP_MANIFEST.txt", man)
print(OUT, round(os.path.getsize(OUT) / 1e6, 2), "MB;", len(inc), "files; excluded", len(exc))
