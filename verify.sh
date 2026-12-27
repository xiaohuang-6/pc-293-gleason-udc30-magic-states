#!/usr/bin/env bash
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

if [[ "${1:-}" == "--tamper" ]]; then
  shift
  exec python3 "$SCRIPT_DIR/verify_tamper.py" "$@"
fi

python3 "$SCRIPT_DIR/verify_all.py" "$@"

if [[ -f "$SCRIPT_DIR/manifest.json" && " $* " != *" --write-cert "* ]]; then
  python3 - "$SCRIPT_DIR" <<'PY'
import hashlib, json, sys
from pathlib import Path

root = Path(sys.argv[1])
manifest = json.loads((root / "manifest.json").read_text())
for rel, meta in sorted(manifest["files"].items()):
    p = root / rel
    if not p.is_file():
        raise SystemExit(f"MANIFEST MISSING: {rel}")
    raw = p.read_bytes()
    digest = hashlib.sha256(raw).hexdigest()
    if len(raw) != meta["bytes"] or digest != meta["sha256"]:
        raise SystemExit(f"MANIFEST MISMATCH: {rel}")
print(f"MANIFEST VERIFIED: {len(manifest['files'])} files OK")
PY
fi
