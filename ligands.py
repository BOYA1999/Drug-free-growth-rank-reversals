"""Draw neutral ABL inhibitor structures for publication, with independent identity checks.

Run: python ligands.py --out ligands
Dependencies: rdkit (with CoordGen and InChI), numpy, cairosvg, pymupdf.
Each row below uses the OpenEye OEToolkits SMILES (isomeric for AY7),
formula and Standard InChIKey in the RCSB PDB Chemical Component Dictionary.
Source URLs are https://www.rcsb.org/ligand/{CCD}. The PDB entries in the last
column are examples from the study containing the indicated component. No
bound conformations or solution protonation states are implied by these drawings.
"""
import argparse
import csv
import math
from pathlib import Path

import cairosvg
import numpy as np
import pymupdf as fitz
from rdkit import Chem
from rdkit.Chem import rdCoordGen, rdDepictor, rdMolDescriptors
from rdkit.Chem.Draw import rdMolDraw2D

# Name, CCD code, neutral SMILES, expected InChIKey, expected formula, example PDB.
LIGANDS = [
    ("Imatinib", "STI",
     "Cc1ccc(cc1Nc2nccc(n2)c3cccnc3)NC(=O)c4ccc(cc4)CN5CCN(CC5)C",
     "KTUFNOKKBVMGRW-UHFFFAOYSA-N", "C29H31N7O", "2HYY"),
    ("Nilotinib", "NIL",
     "Cc1ccc(cc1Nc2nccc(n2)c3cccnc3)C(=O)Nc4cc(cc(c4)n5cc(nc5)C)C(F)(F)F",
     "HHZIURLSWUIHRB-UHFFFAOYSA-N", "C28H22F3N7O", "3CS9"),
    ("Bosutinib", "DB8",
     "CN1CCN(CC1)CCCOc2cc3c(cc2OC)c(c(cn3)C#N)Nc4cc(c(cc4Cl)Cl)OC",
     "UBPYILGKFZZVDX-UHFFFAOYSA-N", "C26H29Cl2N5O3", "3UE4"),
    ("Ponatinib", "0LI",
     "Cc1ccc(cc1C#Cc2cnc3n2nccc3)C(=O)Nc4ccc(c(c4)C(F)(F)F)CN5CCN(CC5)C",
     "PHXJVRSECIGDHY-UHFFFAOYSA-N", "C29H27F3N6O", "3OXZ"),
    ("Asciminib", "AY7",
     "c1cc(ccc1NC(=O)c2cc(c(nc2)N3CC[C@H](C3)O)c4ccn[nH]4)OC(F)(F)Cl",
     "VOVZXURTCKPRDQ-CQSZACIVSA-N", "C20H18ClF2N5O3", "8SSN"),
]

# Select conformations to align the common pyridinyl-pyrimidinyl scaffold and
# leave the terminal N-methylpiperazines at the right of the panel.
# CoordGen, counterclockwise rotation (deg), signs for x and y
LAYOUT = {
    "Imatinib":  (True,    0, -1,  1),
    "Nilotinib": (True,  -60, -1, -1),
    "Bosutinib": (False,  -8, -1,  1),
    "Ponatinib": (True,    0,  1,  1),
    "Asciminib": (False,   0,  1,  1),
}

COLORS = {6: "182634", 7: "2355AF", 8: "C63336", 9: "007869", 17: "007869"}


def validated_molecule(name, smiles, key, formula):
    m = Chem.MolFromSmiles(smiles)
    if (m is None or len(Chem.GetMolFrags(m)) != 1 or Chem.GetFormalCharge(m) != 0
            or Chem.MolToInchiKey(m) != key
            or rdMolDescriptors.CalcMolFormula(m) != formula):
        raise ValueError(f"Parent structure mismatch for {name}")
    centers = Chem.FindMolChiralCenters(m, includeUnassigned=True)
    expected = ["R"] if name == "Asciminib" else []
    if [label for _, label in centers] != expected:
        raise ValueError(f"Unexpected stereochemistry for {name}: {centers}")
    return m


def orient(m, name):
    coordgen, angle, sx, sy = LAYOUT[name]
    if coordgen:
        rdCoordGen.AddCoords(m)
    else:
        rdDepictor.Compute2DCoords(m, forceRDKit=True)
    theta = math.radians(angle)
    c, s = math.cos(theta), math.sin(theta)
    conf = m.GetConformer()
    xy = conf.GetPositions()[:, :2] @ np.array([[c, s], [-s, c]]) * [sx, sy]
    lengths = [np.linalg.norm(xy[b.GetBeginAtomIdx()] - xy[b.GetEndAtomIdx()])
               for b in m.GetBonds()]
    xy *= 1.5 / np.median(lengths)
    # Standard planar cross for CF3 instead of CoordGen's crowded 60-degree
    # branch. The three fluorines are equivalent; no stereocenter changes.
    for ring_c, cf3, f1, f2, f3 in m.GetSubstructMatches(
            Chem.MolFromSmarts("[c]-[C](-[F])(-[F])-[F]")):
        v = xy[cf3] - xy[ring_c]
        perp = np.array([-v[1], v[0]])
        xy[[f1, f2, f3]] = xy[cf3] + [perp, v, -perp]
    for i, (x, y) in enumerate(xy):
        conf.SetAtomPosition(i, (x, y, 0.0))
    # A 2D MOL block encodes chirality through the drawn wedge or dash.
    redrawn = Chem.MolFromMolBlock(Chem.MolToMolBlock(m))
    if Chem.MolToInchiKey(redrawn) != Chem.MolToInchiKey(m):
        raise ValueError(f"Round-trip stereochemistry mismatch for {name}")


def render(m):
    width, height = 1600, 850
    d = rdMolDraw2D.MolDraw2DSVG(width, height)
    o = d.drawOptions()
    o.clearBackground = False
    o.updateAtomPalette({k: tuple(v / 255 for v in bytes.fromhex(h))
                         for k, h in COLORS.items()})
    o.padding = 0.055
    o.bondLineWidth = 7.0
    o.multipleBondOffset = 0.16
    o.fixedFontSize = 70
    o.additionalAtomLabelPadding = 0.04
    d.DrawMolecule(m)
    d.FinishDrawing()
    svg = d.GetDrawingText()
    # Measure vector paths in points, then convert to the source SVG units.
    # A small clear border protects line caps, glyphs and stereobonds.
    with fitz.open(stream=cairosvg.svg2pdf(bytestring=svg.encode()), filetype="pdf") as doc:
        page = doc[0]
        paths = page.get_drawings()
        box = fitz.Rect()
        for path in paths:
            box |= path["rect"] + (-0.1, -0.1, 0.1, 0.1)
        scale = width / page.rect.width
        left, top, right, bottom = (box * fitz.Matrix(scale, scale)).irect
    border = 15
    x, y = left - border, top - border
    w, h = right - left + border * 2, bottom - top + border * 2
    old = f"width='{width}px' height='{height}px' viewBox='0 0 {width} {height}'"
    new = f"width='{w}px' height='{h}px' viewBox='{x} {y} {w} {h}'"
    if old not in svg or x < 0 or y < 0 or x + w > width or y + h > height:
        raise ValueError("Check SVG header and drawing bounds")
    return svg.replace(old, new).encode("ascii"), w / h


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("ligands"))
    out = parser.parse_args().out
    out.mkdir(parents=True, exist_ok=True)
    with (out / "ligand_sources.csv").open("w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(["drug", "CCD", "SMILES", "InChIKey", "formula",
                         "example_PDB", "source", "CIP", "width_over_height"])
        for row in LIGANDS:
            name, ccd, smiles, key, formula, pdb = row
            m = validated_molecule(name, smiles, key, formula)
            orient(m, name)
            svg, ratio = render(m)
            (out / f"{name}.svg").write_bytes(svg)
            cairosvg.svg2pdf(bytestring=svg, write_to=str(out / f"{name}.pdf"))
            cairosvg.svg2png(bytestring=svg, write_to=str(out / f"{name}.png"),
                             output_width=1050, background_color="white")
            centers = ",".join(x for _, x in Chem.FindMolChiralCenters(m))
            writer.writerow([*row, f"https://www.rcsb.org/ligand/{ccd}",
                             centers, f"{ratio:.4f}"])
            print(f"{name:<12} {ccd} {key}  {ratio:.2f}:1")


if __name__ == "__main__":
    main()
