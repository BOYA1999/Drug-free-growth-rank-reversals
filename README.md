# ABL1 enrichment ranks and resistance classifications

This code reconstructs the primary regional cohort from public sources, computes the four analysis modules and draws the four main figures and graphical abstract. It contains no input observations, manuscript files, result tables or artwork. The package manifest covers code, instructions and file checksums. Run all commands from the folder containing this README.

## Reproduce the main analysis

Use Python 3.12 and the pinned packages in requirements.txt. Keep a clean publication directory and run in a separate private copy. The first command verifies package files using the standard library alone. For graphics, use RDKit with CoordGen and InChI support, and make the native Cairo library available to CairoSVG. The drawing scripts run locally without any network requests.

```sh
python run.py --verify
python extended/reproduce.py --verify
python rebuild.py --wide --anchors --links
```

The last command prints source URLs without downloading files. The two preceding commands verify only the code distribution. Follow [rebuild_notes.md](rebuild_notes.md) for the frozen input locations. Put the Jung, Inam and Yenerall workbooks in `sources/`, the K562 CSVs in `sources/counts/` and the 18 paired KCL22 archives in `sources/fastq/`. Also place [Sokirniy et al., Supplementary Table 3](https://pmc-oa-opendata.s3.amazonaws.com/PMC13422289.1/13073_2026_1679_MOESM3_ESM.xlsx) in `sources/asc.xlsx` ([article](https://doi.org/10.1186/s13073-026-01679-x)). The last workbook is an additional input for `run.py` and is outside the manifest printed by `rebuild.py`. Use the file as downloaded. Workbooks re-saved by spreadsheet applications can fail checksum verification.

For the main figures, place the uncompressed PDBx/mmCIF coordinates from [2HYY](https://files.rcsb.org/download/2HYY.cif) and [8SSN](https://files.rcsb.org/download/8SSN.cif) in `sources/coords/`. Use the lowercase filenames `2hyy.cif` and `8ssn.cif`. Both coordinates are additional drawing inputs outside the rebuild manifest. They are unnecessary for `--tables-only`.

```sh
python rebuild.py --wide --anchors --out rebuilt
python run.py --inputs rebuilt --pe sources/pe.xlsx --asc sources/asc.xlsx --coords sources/coords --out replay
```

Use a new directory for each output. Both commands work offline once the sources and dependencies are available. Optional `--fetch` on the rebuild command can retrieve missing Jung, Inam and Yenerall workbooks and K562 count files. The ENA archives and the asciminib workbook must be provided separately. The public URLs and frozen source versions may change. Network retrieval was not used in the local verification.

Use `--wide` for the complete nine-column external comparison table. The default cohort-only rebuild and the abbreviated external table are insufficient for the checks in the full runner. If independently verified `C_blocks.csv` is already available, the rebuild command also accepts `--blocks PATH`. This shortcut omits recounting KCL22.

## Results and checks

The runner verifies the digests of the six required reconstructed inputs and the two workbooks. It copies those six inputs into `replay/inputs/` and creates `Sokirniy26.csv` there. It reads normalized growth from the worksheet “Mutant Growth Rate” and links replicate counts from “DMS Counts & Detials” only when the protein substitution maps to a unique count row. Missing or ambiguous count matches retain their normalized-growth measurements. The source workbooks and the supplied input directory remain unchanged.

| Program | Analysis | Output groups in replay/results |
|---|---|---|
| phenotype.py | Rank correlations, within-position label reassignments, order reversals, published imatinib classifications and count-label sensitivity | primary, balanced_null, class_matrix, class_summary, reversals, thresholds, phenotypes and related files |
| context.py | Five-inhibitor calls, replicate-based checks, public asciminib comparison, drug-free and treated growth, paired uncertainty | five_class, drug_conflicts, drug_confirmation, asciminib_*, growth_*, reference_pairs, paired_uncertainty and related files |
| model.py | Hold out one position at a time to compare initial counts, growth and combined predictors | model_* files. See [model_notes.md](model_notes.md). |
| assays.py | Matched protein and nucleotide scores, editing-system contrasts and external imatinib comparisons | assay_* files. See [assays_notes.md](assays_notes.md). |
| figures.py | Four main figures and graphical abstract | PDF and PNG files in replay/figures |

Use `--tables-only` on `run.py` to omit plotting or `--tiff` to add 600 dpi TIFFs. The graphics commands below also work with a saved results directory. For each result CSV, `replay/checks.json` records a SHA-256 digest after normalizing CRLF line endings to LF. This preserves all field values and ignores operating-system differences in record terminators. Input and code hashes use the original bytes. The program reports any differences from `reference_hashes.json`. Add `--strict` to fail on any such difference. Changes in numerical libraries or machine precision can affect the last digits of regenerated tables. Check those differences before interpreting results. Fonts and rendering libraries can alter image bytes.

The measured endpoints and the source authors’ classifications answer different questions. Pairs can reuse substitutions, overlapping panels reuse data, and leave-position-out predictions still refer to the same experiments. The analysis does not identify clinical resistance or causal effects.

## Regenerating only the figures

The ordinary runner prepares the drawings in `replay/assets/ligands/` and `replay/assets/structure/` before composing the four figures and graphical abstract. To reuse completed tables, run the following commands in order. These commands do not repeat the study analysis or require the source workbooks. Use fresh output directories.

```sh
python ligands.py --out draw_assets/ligands
python structure3d.py --coords sources/coords --out draw_assets/structure
python figures.py --results replay/results --assets draw_assets --out redraw --tiff
```

The two-dimensional ligand drawings represent neutral compounds. The input identifiers and reference formulae in `ligands.py` come from the [PDB Chemical Component Dictionary](https://www.wwpdb.org/data/ccd). The script checks chemical identities and writes a source table alongside the drawings. The graphics do not establish protonation states or bound conformations.

The structural views use the deposited coordinates for chain A of [2HYY](https://doi.org/10.2210/pdb2HYY/pdb) and [8SSN](https://doi.org/10.2210/pdb8SSN/pdb). In 2HYY, STI is imatinib. In 8SSN, AY7 is asciminib and SKI is a separate co-ligand. The 8SSN author residue numbers exceed the ABL1 numbering used here by 19. The interval 275–303 denotes the matched analysis region. Residue 275 is unresolved in 2HYY chain A, and its Lys285 is resolved only through the beta carbon. Interpret distances as separations between resolved heavy atoms. No missing side chains were imputed. These structural views show the reference residues and do not measure binding energies or simulate amino acid replacements.

The hashes below identify the original coordinate files. The complete runner warns on a different revision. The `--strict` switch applies to the numerical result tables. Plot bytes can depend on library versions and font availability.

| File | SHA-256 |
|---|---|
| 2hyy.cif | `4845da16db0c39e36f8531657c955dff7e92b78be02fa55c4d50eed4425de018` |
| 8ssn.cif | `f783514f914ef61144f075b8d5fd2b9b127b0464c5d3f5e68643fa3e26a89537` |

## Independent checks

Run the following command after the primary run. Use the same interpreter, workbook and unmodified CSVs. Choose a new private output directory.

```sh
python checks/prepare.py --run replay --pe sources/pe.xlsx --out ../rank-work
```

The preparation step needs pandas and openpyxl. It regenerates two rank tables, indicator flags for overlapping ranges, the phenotype table and the five-drug label pairs. It checks the five byte fingerprints and calls four independent standard-library scripts. The tables and check outputs are excluded from this repository. For manual runs set the environment variable `ABL_CHECK_DIR` to the generated rank-work directory. The four scripts read there and write to its `rank_results/` subdirectory.

| Script in checks | Purpose |
|---|---|
| check_ranks.py | Rank correlations, position deletions and reversed pairs |
| range_check.py | Restricted ranges and adjacent-position deletions |
| check_phenotypes.py | Cross-check repetitions, stable pairs, top lists and published calls |
| check_pairing.py | Relabel within positions and compare exact bounds |

## Supplementary analysis

The supplementary workflow needs 22 processed tables. The main analysis alone cannot supply all of them. See [extended/README.md](extended/README.md) for the additional public sources, two tables requiring independent transcription and the private working directory. The preparation script verifies files before use. An optional contact-distance calculation requires Gemmi and the structure files listed there.

## Scope and attribution

Files here are analysis and drawing source, public reference identifiers, setup notes and checksums. The scripts encode assay definitions, selected substitutions, study-specific panel sizes and acquisition settings. The checksums are one-way fingerprints for integrity and reproducibility checks. They contain no table rows. No observed assay tables, manuscript files, generated figures, analysis outputs, access keys or third-party software packages are distributed.

The two upstream copyright and MIT texts in [extended](extended/) apply to the indicated source repositories. Their terms do not constitute a project-wide licence. No licence is assigned here to separately authored code. See [source notes](extended/SOURCES.md) before using external materials. The chemical descriptors in ligands.py identify public PDB Chemical Component Dictionary records STI, NIL, DB8, 0LI and AY7. See the [PDB archive usage policy](https://www.rcsb.org/pages/policies) and [CCD archive](https://files.wwpdb.org/pub/pdb/refdata/chem_comp/).

For byte-level verification preserve line endings when checking out the code and external files. The numerical and figure runs were checked locally with previously obtained sources. Live downloads and other dependency combinations were not tested. Use a private copy for execution and keep all newly created data, plots and logs outside any directory intended for publication.
