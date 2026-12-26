# Input provenance

These source notes identify both the computation inputs and the optional provenance inventory. See README.md for the required subset and preparation commands. All doses below are in nM.

## Basal growth and single-variant measurements

[Inam et al., bioRxiv, 2025](https://doi.org/10.1101/2025.10.31.685392) provided the [Ba/F3 workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC12637430.1/media-1.xlsx). `Inam.csv` retains the source table, row, dose, growth estimates and replicates. Tables S2, S3 and S4 correspond to imatinib at 1,200, 300 and 600. The DMSO baseline uses the observed net growth from S5, following the table heading and study description despite IL3 labels in some columns. `cell_sources.csv` records the SHA-256 hashes of this workbook and the Jung workbook.

`f3.csv` derives from `IC50HeatMap_verification_Elvin.csv` in the [same group's Figure 3F repository](https://github.com/pritchardlabatpsu/abl_dms/tree/fc5fc2632865391608103bb87150016a830d7ccf/Figures/Figure_3F/inputs), Git blob `4f1651c27bf9bdc7c9cad95a34d317004f341c95`. The two sources belong to the same study.

[Lucini et al., Journal of Hematology & Oncology, 2026](https://doi.org/10.1186/s13045-026-01835-1) provided [Table 1a](https://pmc-oa-opendata.s3.amazonaws.com/PMC13700276.1/PMC13700276.1.pdf) and [Supplementary Table 3a](https://pmc-oa-opendata.s3.amazonaws.com/PMC13700276.1/13045_2026_1835_MOESM1_ESM.docx). `Lucini26_table1a.csv` records integer values from page 3. `Lucini26_s3.csv` retains decimals, standard deviations and censoring information. Analyses use wild type and 32 single substitutions. The main table's imatinib limits above 10,000 for Y253H, T315I and L248R are treated as right-censored. `Redaelli_II.csv` contains the separate Ba/F3 measurements from Table II of [Redaelli et al., American Journal of Hematology, 2012](https://doi.org/10.1002/ajh.23338).

## K562 and KCL22

[Jung et al., Nature Biomedical Engineering](https://doi.org/10.1038/s41551-025-01531-4) provided the [supplementary workbook](https://static-content.springer.com/esm/art%3A10.1038%2Fs41551-025-01531-4/MediaObjects/41551_2025_1531_MOESM4_ESM.xlsx).

| Input | Contents |
|---|---|
| PE_function.csv | Functional measurements and domain annotations from S5 |
| K562.csv | K562 drug scores and functional annotations from S7, S8 and the matched function table |
| measurements.csv | Replicates and reported scores from S7 and S17 for 168 common missense substitutions |
| Jung_region.csv | Nucleotide and protein measurements from S6, S7, S16 and S17, an additional assay from S10 and concentration series from S13 |

The regional tables retain source rows and shared label keys. The regional match requires both cell lines and basal growth at the same substitution.

[Extended Data Fig. 7a](https://www.nature.com/articles/s41551-025-01531-4/figures/13) and [example 2.1.14](https://patents.google.com/patent/KR20260079201A/en) inform the nominal K562 screen doses of imatinib 100, asciminib 5, ponatinib 0.2, nilotinib 2.5 and bosutinib 2.5. The count filenames omit doses. The example supplies annotations only. The KCL22 archive independently labels the three relevant conditions Dose100, Dose5 and Dose0.2. The extra dose series in S13 is analyzed separately.

The [frozen Jung repository](https://github.com/Goosang-Yu/CML_VUS/tree/3e922462dcbbbb234644bc83e1a49093a5f4a637/SupplementaryCode4/data/read_counts) supplies the K562 counts. `human_counts.csv` combines corresponding labels across 48 exon 4–9 files listed in `count_inventory.csv`. The 30 exon 4 and 5 files in `k_file.csv` provide the exon 5 counts in `K_counts.csv`, exon 4 target labels at residues 248 and 253 in `K_anchors.csv`, and sample totals in `K_total.csv`. Both inventories retain Git blob identifiers.

[BioProject PRJNA1048659](https://www.ebi.ac.uk/ena/browser/view/PRJNA1048659) supplies the KCL22 counts. `ena.csv` lists the mates and full-archive identifiers for 11 runs. The analysis uses SRR29257748 as the unedited control, suffixes 49–50 as vehicle, 51–52 as asciminib, 53–54 as imatinib and 56–57 as ponatinib. Runs ending 58–59 are excluded.

`C_blocks.csv` contains counts for 496 fixed labels from the first 2,000,000 complete pairs in each of the nine runs, split into eight consecutive blocks of 250,000. Strict counting requires exact label matching and mate agreement across the overlap. Read 2 alone provides a sensitivity comparison. `C_inventory.csv` records block totals and cumulative SHA-256 digests of the decompressed prefixes. These fixed prefixes were read in archive order. Full-file MD5 entries identify the sources only. The results are conditional on these prefixes.

## Other human cell assays

[Sokirniy et al., Genome Medicine, 2026](https://doi.org/10.1186/s13073-026-01679-x) provided [Supplementary Table 3](https://pmc-oa-opendata.s3.amazonaws.com/PMC13422289.1/13073_2026_1679_MOESM3_ESM.xlsx). `Sokirniy26.csv` links normalized growth in the sheet “Mutant Growth Rate” to replicate fold changes in “DMS Counts & Detials” using the original sheet spelling. The assay uses K562 cells treated with asciminib at 125 for nine days.

The [Figshare data for Figure 5, version 1](https://doi.org/10.6084/m9.figshare.32130415.v1) provide four unmodified files, verified by deposited MD5.

| Deposited file ID | Local file |
|---|---|
| 64124233 | Figure5_plates.csv |
| 64124236 | Figure5_plate_order.csv |
| 64124239 | Figure5_doses.csv |
| 64124257 | Figure5_FRET.csv |

Plate and well identify each measurement. Triplicate means are divided by the corresponding zero-dose mean on the same plate. The reporter analysis uses 0, 10 and 1,000. Wild-type records at 100 have overlapping replicate labels. Reporter data provide context only and do not directly measure the focal substitutions.

[Yenerall et al., Cancer Research, 2021](https://doi.org/10.1158/0008-5472.CAN-21-1153) provided [Supplementary Table 5](https://pmc-oa-opendata.s3.amazonaws.com/PMC8448967.2/can-21-1153_table_s5_suppst5.xlsx). `imatinib_match.csv` aligns 1,477 protein substitutions with the basal-growth and K562 measurements. Subtracting 901 maps the fusion positions to ABL1. The unadjusted value `y` is the median ratio per protein substitution. To obtain `y_adj`, subtract the median log2 ratio of synonymous changes at other positions within each of the 12 directed nucleotide-change classes, then take the protein-level median. Induction and drug exposure change together. `Y_targets.csv` retains individual cells and controls. `Y_reference.csv` retains paired comparisons.

The table human_region_167.csv contains the regional Jung and Inam matches. L248_all.csv and targets.csv belong to the optional provenance inventory.

## Structural data

`contact_targets.csv` gives per-chain distances for imatinib in [2HYY](https://www.rcsb.org/structure/2HYY), [3PYY](https://www.rcsb.org/structure/3PYY), [6NPE](https://www.rcsb.org/structure/6NPE), [6NPU](https://www.rcsb.org/structure/6NPU), [6NPV](https://www.rcsb.org/structure/6NPV) and asciminib in [5MO4](https://www.rcsb.org/structure/5MO4) and [8SSN](https://www.rcsb.org/structure/8SSN). For each complete side-chain group, the closest ligand heavy-atom distance uses the two terminal carbons of Leu248 or the six ring carbons of Tyr253. The structure summary takes the median across complete chains. The frozen input also preserves context rows for 2G2I, 2GQG, 3CS9, 3UE4, 4XEY and 7N9G, plus other ligands in 5MO4 and 8SSN. Only rows marked as complete for the STI or AY7 ligand enter the reported summary. The allosteric STI entry in 7N9G is marked separately and excluded.

`structure/coordinates.json` contains selected chain A coordinates, ligand geometry, secondary structure annotations and source hashes from [2HYY](https://doi.org/10.2210/pdb2HYY/pdb) and [8SSN](https://doi.org/10.2210/pdb8SSN/pdb). Author residue 267 in 8SSN maps to Leu248. The rendering shows the ligand of interest in each deposited structure. The other bound inhibitor in 8SSN is omitted from view. The geometry represents native leucine.

## Optional retrieval

Use a separate copy of the package because these commands replace selected fixed tables. Install `requirements-optional.txt` in that copy. Compare regenerated files with [INPUTS.md](INPUTS.md). Create `data/` if absent. The Jung workbook importer reads its expected file digest from `data/cell_sources.csv`. K562 extraction reads `data/k_file.csv` for the 30 filenames and Git blobs. The KCL22 importer also requires `data/ena.csv` and the K562 reference count file from the preceding step. These metadata files must already be present. The remaining fixed tables, including the cross-study matches, are not built by these commands. No network request is needed for the main workflow.

| Command | Prerequisites and output |
|---|---|
| `python src/inputs.py path/to/pe.xlsx` | Read the Jung workbook with the recorded hash to rebuild Jung_region.csv. |
| `python src/inputs.py --fetch` | Fetch the 30 repository files into work/cache, verify Git blobs and regenerate K_counts.csv, K_anchors.csv and K_total.csv. |
| `python src/ena_counts.py` | First run the preceding command. Place the 18 original paired archives in work/fastq with names such as SRR29257748_1.fastq.gz and SRR29257748_2.fastq.gz. Rebuild C_blocks.csv and C_inventory.csv. |
| `python src/supp.py path/to/supp.docx` | Use the Lucini supplement to regenerate Lucini26_s3.csv. |
| `python structure/extract.py path/to/directory` | Supply 2hyy.cif and 8ssn.cif in that directory to rebuild the geometry from mmCIF files. |

## Source-specific rights

The Inam preprint and Lucini article carry [CC BY-NC-ND 4.0](https://creativecommons.org/licenses/by-nc-nd/4.0/) notices. The Sokirniy article carries a [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) notice. The source tables have been selected, aligned and transformed as described above. Separate repository terms for the two Git sources are reproduced in `abl_dms-LICENSE.txt` and `CML_VUS-LICENSE.txt`. The [PDB archive](https://www.rcsb.org/pages/policies) releases deposited data under CC0.

Article licences may differ from the terms for supplementary files. The Jung publisher statement, Yenerall archive notice and Redaelli source do not establish a general redistribution permission for this collection. No licence value was identified in the version 1 Figshare metadata used here. Confirm the applicable permissions for each third-party contribution before any public release, particularly the four unmodified Figshare files.

