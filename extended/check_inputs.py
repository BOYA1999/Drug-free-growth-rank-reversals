"""Check frozen input files with the Python standard library. No network access."""
import hashlib
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent


# These support optional imports or the historical input inventory.
AUXILIARY = {'data/'+key+'.csv' for key in (
    'cell_sources','ena','k_file','L248_all','Y_reference','Y_targets',
    'targets','count_inventory','measurements')}

def main():
    expected = json.loads((ROOT / "expected.json").read_text(encoding="utf-8"))["data"]
    if "--all" not in sys.argv[1:]:
        expected={k:v for k,v in expected.items() if k not in AUXILIARY}
    if "--tables" not in sys.argv[1:]:
        expected["structure/coordinates.json"] = "25b5daa93b9b730b4a5ec61eaf0ed6ea67be3719053e1cb7223b2dbd2fab2ca6"
    errors = 0
    for filename, digest in expected.items():
        path = ROOT / filename
        if not path.is_file():
            print("Missing", filename)
            errors += 1
        elif hashlib.sha256(path.read_bytes()).hexdigest() != digest:
            print("Checksum mismatch", filename)
            errors += 1
    if errors:
        raise SystemExit(f"{errors} of {len(expected)} inputs missing or changed. See INPUTS.md.")
    print(f"Verified all {len(expected)} requested input files.")


if __name__ == "__main__":
    main()
