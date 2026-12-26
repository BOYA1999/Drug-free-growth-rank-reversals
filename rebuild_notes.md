# Rebuilding the regional cohort from public measurements

The stand-alone program `rebuild.py` reconstructs the growth reference, assay overlap, published categories and count-based endpoints. Its raw-input route uses no project tables. It checks frozen workbook SHA-256 digests, Git blob IDs, read order and two output digests for the KCL22 counts. The source manifest is embedded in the script.

## Quick start

Use a fresh output directory for each run. The program stops if that directory already exists. The tested environment used CPython 3.12.0, NumPy 1.26.4, pandas 2.3.3 and openpyxl 3.1.5. The external imatinib comparison additionally used Biopython 1.87. No special hardware is needed. Run the commands from the directory containing the script.

```sh
# Use the environment specified by requirements.txt.
python rebuild.py --wide --anchors --links
```

The command prints expected filenames and public URLs. Keep original archive order and file names. The command below enables optional remote retrieval. Leave off --fetch for a fully local run.

```sh
python rebuild.py --wide --anchors --fetch --out rebuilt
```

The optional `--fetch` switch downloads missing workbooks and K562 CSV files only. Existing source files are checked and left intact. If the publisher blocks automated access, obtain the workbooks via the articles and use the filenames below. To run offline, omit `--fetch` and supply all source files locally. An updated workbook, a modified table, or a FASTQ export that changes headers or record order can fail verification. Keep the frozen digests in place and check the source edition.

## Inputs and options

| Input | Local path | Origin and use |
|---|---|---|
| Jung workbook | `sources/pe.xlsx` | [Jung et al.](https://doi.org/10.1038/s41551-025-01531-4), supplementary workbook MOESM4. S5 gives functional scores. S6, S7, S10, S13, S16 and S17 give regional assay data. S8 checks the K562 imatinib scores. |
| Inam workbook | `sources/vudr_oa.xlsx` | [Inam et al., preprint](https://doi.org/10.1101/2025.10.31.685392), PMC12637430.1, media-1.xlsx. Tables S2 to S5 provide the four growth measurements. |
| K562 counts | `sources/counts/` | [Jung repository](https://github.com/Goosang-Yu/CML_VUS/tree/3e922462dcbbbb234644bc83e1a49093a5f4a637/SupplementaryCode4/data/read_counts). The primary cohort uses 15 exon 5 files. Enabling both extended options uses 62 files in total. |
| KCL22 | `sources/fastq/` | [PRJNA1048659](https://www.ebi.ac.uk/ena/browser/view/PRJNA1048659). Supply both mates of SRR29257748 through SRR29257754 plus SRR29257756 and SRR29257757. The names follow `SRR29257748_1.fastq.gz` and `SRR29257748_2.fastq.gz`. |
| External imatinib data | `sources/S5.xlsx` | [Yenerall et al.](https://doi.org/10.1158/0008-5472.CAN-21-1153), Supplementary Table 5. Required with `--wide` or `--yenerall`. |

Use `--source` to change the root, or override individual paths with `--pe`, `--vudr_oa`, `--S5`, `--counts` and `--fastq`. The default is two read-counting workers. Set `--workers 1` to reduce memory use. The raw route reads the first 2,000,000 complete pairs of each archive. A local gzip prefix named `SRR…_1.block` or `SRR…_2.block` can also be used if it contains at least that many complete records in the same order. Only these prefixes are verified. The rest of the archives is outside this analysis.

For the primary 167 substitutions alone, remove `--wide` and `--anchors`. For a repeat analysis using an existing, verified count table, specify `--blocks` instead of providing FASTQs. This skips raw read counting and the generation of `C_inventory.csv`.

```sh
python rebuild.py --links
python rebuild.py --out primary
python rebuild.py --blocks primary/C_blocks.csv --out recheck
```

Option `--anchors` adds exon 4 labels for residues 248 and 253. Option `--yenerall` produces the external ratio table including `y_adj` without requiring the additional exons. Option `--wide` includes `--yenerall` and reconstructs the complete nine-column external table using K562 counts from exons 4 through 9.

## Reconstructed measurements

1. Join missense substitutions in S7 to vehicle growth in Inam S5. S5 labels the control as DMSO even where column names end in .il3. Retain a complete panel for 300, 600 and 1,200 nM. Use its median vehicle growth as the cutoff. The higher stratum includes equality. Exposed measurements determine completeness only.
2. Match S7 and S17 by full protein substitution at residues 275 through 303. Retain complete matches. The cohort table identifies the group, untreated mean, separate replicates, published classifications in column F and scores in columns C through E.
3. Compare the fixed exon 5 count labels with archived sequences, checking read names, lengths and overlapping mates. Keep read-2-only counts for comparison. Analyze eight consecutive blocks per run. The unedited control is separate from the drug and vehicle contrasts.
4. Sum label counts by substitution before adding 0.5 per condition. Center each replicate log2 ratio on its synonymous median. `KIU` and `CIU` average the two imatinib-to-vehicle ratios in K562 and KCL22. Suffix 1 or 2 identifies the corresponding replicate. A and P identify asciminib and ponatinib. `KU1`, `KU2`, `CU1` and `CU2` are pooled vehicle counts. `K0` sums the K562 day-0 labels from replicate 1. The two K562 exon 5 day-0 files are identical and are counted once.
5. The separate day-0 contrasts use positive counts, with synonymous centering by exon and replicate. The Yenerall analysis maps published fusion positions by subtracting 901 and checks the native amino acids at all 322 Jung positions. For each measured substitution, subtract the median synonymous log2 ratio at other positions for its directed nucleotide-change class. Aggregate by the median within each protein substitution. The external assay changes induction and drug exposure together.

The script writes `cohort.csv`, `growth_reference.csv`, `Inam.csv`, `PE_function.csv`, `Jung_region.csv`, `K_counts.csv` and `C_blocks.csv`. Additional outputs are `C_inventory.csv` for the raw route, `imatinib_match.csv` for the external comparison and `K_anchors.csv` for the individual substitutions. The script preserves the significant-digit conventions of the source projections for comparison with the archived calculations.

## Verification and scope

File fingerprints below refer to the original export format. Preserve line endings for byte checks. The verified-block shortcut skips KCL22 recounting and does not produce C_inventory.csv.

| File | SHA-256 |
|---|---|
| cohort.csv | `4d5a4af5667861fb84d94c5b897e6a331a0fd6a2480df99c6f604b88d4108d98` |
| growth_reference.csv | `2f65c217e56f1ec16cfccb3ea69417835dd669aa68ed0961e8c6e1482069040f` |
| Jung_region.csv | `e92c42477982cf3fbab3fc0327857272079e1b0e4e93b77a7fcb80f90cf0db08` |
| imatinib_match.csv with --wide | `3f31f2509342c7776b8beae6c300a71ceba2b30b501e2eafa3cabfb82f5213c4` |

The workflow starts from the published workbook measurements and the deposited K562 counts. It does not rebuild the original authors’ K562 preprocessing, other research teams’ asciminib measurements, single-mutant panels or structural coordinates. Public availability and permission to redistribute the underlying files are separate matters. Retain the original notices and citations. No source workbooks, read archives or source sequences are embedded in this script.
