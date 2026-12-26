# Cross-assay analyses for the regional ABL1 cohort

## Methods

We compared all five inhibitors using the published amino acid substitution scores for K562-PE4K and KCL22-PE4K (Jung et al., Supplementary Tables 7 and 17). Holding the same 167 substitutions and their Ba/F3 growth assignments fixed, we calculated the difference in Spearman correlations between the higher and lower growth strata (Δρ). We repeated the comparison at positions represented in both strata, giving every position total weight one per stratum in both the midranks and the correlations. At positions with at least two substitutions per stratum, we also scored agreement in the order of every within-stratum pair as 1 for agreement, 0 for reversal and 0.5 for a tie in either assay. We averaged these scores first within positions and then across positions.

To compare a change of cell line with a change of editing system, we matched individual nucleotide labels across K562-PE4K, KCL22-PE4K and K562-PEmax (Jung et al., Supplementary Tables 6, 16 and 10). We retained labels scored in all three systems for all five inhibitors. For each system and drug, we averaged the retained label scores within each amino acid substitution before ranking. We compared Δρ for the two PE4K lines with Δρ for the two K562 systems. This comparison shares the K562-PE4K measurements.

We separately compared the imatinib-to-vehicle log₂ enrichment of the same 167 substitutions in each PE4K line with a K562 lentiviral screen (Yenerall et al., Supplementary Table 5). In that screen, induction and imatinib exposure changed together. We centered each log₂ ratio on the median for synonymous variants at other positions in the same directed nucleotide-change class and used the median centered value per amino acid substitution. This endpoint differs from drug enrichment relative to vehicle.

For each paired contrast, we deleted the same position from both estimates and recalculated ranks and correlations before taking the difference. For within-position agreement, each deletion removed one position's contribution to both means. For G positions, the jackknife standard error was the square root of (G − 1)/G times the sum of squared deviations of the deletion estimates from their mean. Intervals use the 97.5th percentile of the t distribution with G − 1 degrees of freedom. All comparisons were exploratory. The intervals are pointwise and assume independence across positions.

Pair codes identify K562-PE4K (K), KCL22-PE4K (C), K562-PEmax (M) and Yenerall (Y).

## Reproduction and field definitions

Run `python assays.py --inputs INPUT_DIR --out OUTPUT_DIR` with NumPy, pandas and SciPy. The script checks the supplied growth labels against the fixed reference median and uses the following input columns.

| File | Required fields | Origin |
|---|---|---|
| cohort.csv | variant, pos, high, raw0, KIU, CIU | Regional growth and reconstructed log₂ imatinib-to-vehicle ratios |
| Jung_region.csv | sheet, cell, key, variant, kind, agent, score | [Jung et al.](https://doi.org/10.1038/s41551-025-01531-4), tables specified above. The integer key identifies the same source SNV across sheets. |
| imatinib_match.csv | variant, raw0, y_adj | [Yenerall et al.](https://doi.org/10.1158/0008-5472.CAN-21-1153), adjusted values prepared from Supplementary Table 5 |

The script starts from processed inputs. Reconstructing the raw sequence counts, label keys and adjusted Yenerall values requires the upstream preparation described in rebuild_notes.md.

- `assay_estimates.csv` has 51 rows. The analysis field selects published protein scores (`published`), common nucleotide labels (`editing`) or reconstructed ratios and the external endpoint (`lentiviral`). The mode field selects ordinary Spearman correlation (`pooled`), position-weighted Spearman correlation (`balanced`) or mean within-position pair agreement (`within`). The latter is a fraction between zero and one. Pair codes follow the definitions above.
- `n`, `sites`, `nlow` and `nhigh` count substitutions, positions and substitutions in each growth stratum. The `labels` field counts common nucleotide keys in the editing analysis. The `low` and `high` fields report stratum estimates. The `gap` field is high minus low. The `se`, `ci_low` and `ci_high` fields apply to the gap. The `loo_min`, `loo_max`, `pos_min` and `pos_max` fields identify the extreme deletion estimates and omitted positions.
- `assay_contrasts.csv` has 66 rows. Each row subtracts the estimate indexed by `minus_drug` and `minus_pair` from the estimate indexed by `drug` and `pair`. The `low` and `high` fields are paired differences within each stratum. The `gap` field is the difference between the two gaps. Intervals use corresponding paired deletions.
- `assay_omissions.csv` has 1,103 rows. The `omit` field identifies the excluded position, followed by the recalculated lower and higher estimates and their difference.
- `assay_within.csv` has 45 rows. Each row reports one position and drug, both pair counts, tie counts and agreement fractions and their difference.

The check on the reference inputs independently recomputed all 51 estimates using ordinary Spearman correlations on observations repeated in inverse proportion to the number of substitutions per position, or direct enumeration of within-position pairs. It also verified the 66 contrasts and their intervals against the paired deletion records within an absolute tolerance of 10⁻¹⁰.
