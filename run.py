"""Run all regional analyses and regenerate the four main figures."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
PE = "62ed383f91c2d4b684f9c210ed667aedf4635d745f5f940f4df5f36aa0dc4552"
ASC = "e66bd9703650e65ec8b1aa973c3b4842cba0bdd8df9d54c9b1a258596f883995"
SOKIRNIY = "116f5de5b4c899eab075c0294fb34329e722db29a84f3b6c55b74974c1ccb5ff"


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verify(path, expected):
    if not path.is_file() or digest(path) != expected:
        raise ValueError(f"Missing file or unexpected contents: {path}")


def verify_package():
    for line in (ROOT / "SHA256SUMS.txt").read_text(encoding="utf-8").splitlines():
        sha, name = line.split("  ", 1)
        verify(ROOT / name, sha)
    print("Package integrity verified.", flush=True)


def convert_asc(path, out):
    """Map external normalized growth to each uniquely matched pair of count replicates."""
    import pandas as pd
    growth = pd.read_excel(path, sheet_name="Mutant Growth Rate")
    growth.columns = ["variant", "base_freq", "fold", "growth", "norm", "ref", "alt", "pos", "region"]
    growth["row"] = growth.index + 2
    counts = pd.read_excel(path, sheet_name="DMS Counts & Detials")
    counts["variant"] = counts.Variant.str.extract(r"^[^A-Z]*([A-Z][0-9]+[A-Z])[^A-Z]*$")[0]
    counts["countrow"] = counts.index + 2
    growth["count_rows"] = growth.variant.map(counts.variant.value_counts()).fillna(0).astype(int)
    unique = counts.variant.notna() & ~counts.variant.duplicated(keep=False)
    fields = ["variant", "countrow", "D0_1_count", "D0_2_count", "Asc_1_count",
              "Asc_2_count", "Asc_1_Fold_Change", "Asc_2_Fold_Change"]
    full = growth.merge(counts.loc[unique, fields], how="left", on="variant", validate="one_to_one")
    if len(full) != 2154 or not full.variant.is_unique:
        raise ValueError("Unexpected external growth panel")
    full.to_csv(out, index=False, lineterminator="\n", float_format="%.15g")
    verify(out, SOKIRNIY)


def execute(name, *args):
    env = dict(os.environ, PYTHONIOENCODING="utf-8", OPENBLAS_NUM_THREADS="1",
               MKL_NUM_THREADS="1", OMP_NUM_THREADS="1", MPLBACKEND="Agg")
    print("Running", name, flush=True)
    subprocess.run([sys.executable, "-B", str(ROOT / name), *map(str, args)], check=True, env=env)


COORDINATES = {
    "2hyy.cif": "4845da16db0c39e36f8531657c955dff7e92b78be02fa55c4d50eed4425de018",
    "8ssn.cif": "f783514f914ef61144f075b8d5fd2b9b127b0464c5d3f5e68643fa3e26a89537"
}


def check_coordinates(directory):
    for stem, frozen in COORDINATES.items():
        path = directory / stem
        if not path.is_file():
            raise FileNotFoundError(f"Supply {path} for rendering or use --tables-only")
        if digest(path) != frozen:
            print(f"Coordinate file differs from the reference copy: {path}. "
                  "Check the entry revision and chain identifiers before interpreting the drawing.",
                  file=sys.stderr, flush=True)


def render(results, out, coords, tiff):
    assets = out / "assets"
    figures = out / "figures"
    execute("ligands.py", "--out", assets / "ligands")
    execute("structure3d.py", "--coords", coords, "--out", assets / "structure")
    execute("figures.py", "--results", results, "--assets", assets,
            "--out", figures, *(["--tiff"] if tiff else []))
    stems = [f"Figure{j}" for j in range(1, 5)] + ["Graphical_Abstract"]
    for stem in stems:
        for ext in (["pdf", "png", "tif"] if tiff else ["pdf", "png"]):
            f = figures / f"{stem}.{ext}"
            if not f.is_file() or not f.stat().st_size:
                raise ValueError(f"Missing or empty figure {f.name}")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--verify", action="store_true", help="Verify package integrity only")
    for name in ["inputs", "pe", "asc", "out"]:
        p.add_argument("--" + name, type=Path)
    p.add_argument("--tables-only", action="store_true", help="Skip figure generation")
    p.add_argument("--tiff", action="store_true", help="Also render 600 dpi TIFFs")
    p.add_argument("--strict", action="store_true", help="Require identical result CSVs after LF normalization")
    p.add_argument("--coords", type=Path, default=Path("sources/coords"),
                   help="Directory containing 2hyy.cif and 8ssn.cif for rendering")
    a = p.parse_args()
    verify_package()
    if a.verify:
        return
    if not __debug__ or os.environ.get("PYTHONOPTIMIZE"):
        p.error("Run without optimized mode so all checks remain enabled.")
    if not all((a.inputs, a.pe, a.asc, a.out)):
        p.error("--inputs, --pe, --asc and --out are required")
    if a.tables_only and a.tiff:
        p.error("--tiff requires figure generation")
    if not a.tables_only:
        check_coordinates(a.coords)
    verify(a.pe, PE)
    verify(a.asc, ASC)
    manifest = json.loads((ROOT / "reference_hashes.json").read_text(encoding="utf-8"))
    for name, sha in manifest["inputs"].items():
        verify(a.inputs / name, sha)
    a.out.mkdir(parents=True, exist_ok=False)
    inputs = a.out / "inputs"
    inputs.mkdir()
    for name in manifest["inputs"]:
        shutil.copyfile(a.inputs / name, inputs / name)
    convert_asc(a.asc, inputs / "Sokirniy26.csv")
    results = a.out / "results"
    common = ["--inputs", inputs, "--out", results]
    execute("phenotype.py", *common)
    execute("context.py", *common, "--workbook", a.pe)
    execute("model.py", *common)
    execute("assays.py", *common)
    found = {f.name: hashlib.sha256(f.read_bytes().replace(b"\r\n", b"\n")).hexdigest()
             for f in sorted(results.glob("*.csv"))}
    reference = manifest["results"]
    if set(found) != set(reference):
        raise ValueError("Unexpected result set: " + str(set(found) ^ set(reference)))
    changed = [name for name in found if found[name] != reference[name]]
    (a.out / "checks.json").write_text(json.dumps({"results": found, "changed": changed},
                                                 indent=2), encoding="utf-8")
    print(f"Matched {len(found)-len(changed)} of {len(found)} result files by SHA-256.")
    if changed:
        print("Check numerical precision and dependencies for", changed, flush=True)
        if a.strict:
            raise ValueError("Result hashes differ")
    if not a.tables_only:
        render(results, a.out, a.coords, a.tiff)
    print("Finished", a.out, flush=True)


if __name__ == "__main__":
    main()
