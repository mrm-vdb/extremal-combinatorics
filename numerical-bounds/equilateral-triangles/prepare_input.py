"""Derive the spectral fields from the pinned external patch."""
import hashlib,json
from pathlib import Path
p=Path("patch.json").read_bytes()
assert hashlib.sha256(p).hexdigest()=="caa3137ddd9a5d7940be9f828fdb0b29e16ab4eb1a2de1c48b49550ccaf2ecaa"
source={k:v for k,v in json.loads(p).items() if k not in ("delta","extra_transfers")}
Path("source_patch.json").write_text(json.dumps(source),encoding="ascii")
