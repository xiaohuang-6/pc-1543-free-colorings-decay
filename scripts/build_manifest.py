"""Generate deterministic SHA-256 manifest.json of deliverable repository files."""
from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from guard import enforce_no_optimize

enforce_no_optimize()


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> None:
    repo = Path(__file__).resolve().parent.parent
    mode = sys.argv[1] if len(sys.argv) > 1 else "build"
    manifest_path = repo / "manifest.json"

    def collect() -> dict[str, str]:
        entries: dict[str, str] = {}
        for p in sorted(repo.rglob("*")):
            if not p.is_file():
                continue
            rel = p.relative_to(repo).as_posix()
            if rel.startswith(".git/") or rel == "manifest.json":
                continue
            if rel.endswith(".pyc") or "__pycache__" in p.parts:
                continue
            # Exclude transient compiled binary if left behind
            if rel == "cpp/verify_pc1543":
                continue
            entries[rel] = sha256_file(p)
        return entries

    entries = collect()
    if mode == "verify":
        stored = json.loads(manifest_path.read_text())
        assert stored["files"] == entries, "manifest.json SHA-256 mismatch!"
        print(f"MANIFEST PASS: {len(entries)} files verified.")
    else:
        payload = {
            "schema": "pc-manifest/1",
            "problem": "PC-1543",
            "file_count": len(entries),
            "files": entries,
        }
        manifest_path.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
        print(f"MANIFEST BUILT: {len(entries)} files recorded.")


if __name__ == "__main__":
    main()
