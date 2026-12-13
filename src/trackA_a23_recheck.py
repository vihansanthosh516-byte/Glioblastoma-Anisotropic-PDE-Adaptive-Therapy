"""Recheck A23 metadata without requesting molecular files."""
import json
from pathlib import Path
import tempfile

import trackA_cdkn2a_metadata as inventory

root = Path(__file__).resolve().parents[1]
locked = json.loads(inventory.OUT.read_text())
with tempfile.TemporaryDirectory() as tmp:
    inventory.OUT = Path(tmp)/"fresh.json"
    inventory.main()
    live = json.loads(inventory.OUT.read_text())
assert live == locked and live["overlapping_cases_excluded"] == 0
live["matches_lock"] = True
(root/"output/trackA_a23_recheck.json").write_text(json.dumps(live, indent=2)+"\n")
