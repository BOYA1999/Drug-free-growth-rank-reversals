# Input specifications

The --all input check covers all of these files. Normal replay checks the subset described in README.md. The CSV headers are listed in order. Record counts exclude the header. These specifications and checksums identify the fixed inputs without distributing any observations. File names and capitalization are significant. See [SOURCES.md](SOURCES.md) for the original sources and the subset covered by the optional extractors.

## data/C_blocks.csv

Records | Columns
--- | ---
35,712 | 7

Column order

`id` `condition` `block` `row` `variant` `strict` `read2`

SHA-256 `ad85a901005d7b1c216df5b66b386dded8d88b1ae394d9ee710d661de2e2ae1b`

## data/C_inventory.csv

Records | Columns
--- | ---
72 | 10

Column order

`id` `condition` `block` `pairs` `agree` `WT` `strict` `read2` the two cumulative mate hash columns (prefix_R followed by mate number, in order)

SHA-256 `121f904b2072127e7e927c31cb764125eaaaf1184e27534b26a2d3fe446748b6`

## data/Figure5_FRET.csv

Records | Columns
--- | ---
123 | 6

Column order

`Cell` `Drug` `Conc` `Rep` `FRET` `Count`

SHA-256 `c3da408c56481dee84e3910799b55c568de79ea1298e2a89cbd348acc2658363`

## data/Figure5_doses.csv

Records | Columns
--- | ---
60 | 3

Column order

`Well` `Drug` `Conc`

SHA-256 `ac113cdc3ab133030eb537871f00c18460cff7c2bb87de91e04ce97fba87d312`

## data/Figure5_plate_order.csv

Records | Columns
--- | ---
15 | 2

Column order

`PlateNumber` `Cell`

SHA-256 `4b6f16341a5c4bd4ba7cc84f9ada9d9f8264e2f181ab001e4c271eda6b7093ae`

## data/Figure5_plates.csv

Records | Columns
--- | ---
900 | 3

Column order

`PlateNumber` `Well` `Signal`

SHA-256 `4b6266cead30a410517987c44ebe02ec8a3955a2384ad4cc9046be2bd99e7224`

## data/Inam.csv

Records | Columns
--- | ---
19,719 | 15

Column order

`variant` `pos` `type` `intended` `raw` `value` `rep1` `rep2` `table` `row` `rawrep1` `rawrep2` `coding` `start_count` `dose`

SHA-256 `83054f7c4cd730856bd455e6dff01d6fe875dce1f1951795eed61e4df37b0bfa`

## data/Jung_region.csv

Records | Columns
--- | ---
7,890 | 12

Column order

`sheet` `row` `cell` `key` `variant` `kind` `agent` `day` `dose` `r1` `r2` `score`

SHA-256 `e92c42477982cf3fbab3fc0327857272079e1b0e4e93b77a7fcb80f90cf0db08`

## data/K562.csv

Records | Columns
--- | ---
1,848 | 9

Column order

`variant` `pos` `Asciminib` `Imatinib` `Nilotinib` `Ponatinib` `Bosutinib` `function` `domain`

SHA-256 `856abf45176ea567deaccd124988452af0c636a83e769e302991594f2c4f7b00`

## data/K_anchors.csv

Records | Columns
--- | ---
30 | 16

Column order

`variant` `Asciminib1` `Bosutinib1` `DMSO1` `Imatinib1` `Nilotinib1` `Ponatinib1` `day01` `Asciminib2` `Bosutinib2` `DMSO2` `Imatinib2` `Nilotinib2` `Ponatinib2` `day02` `unedit`

SHA-256 `bb201c4309c0ed16e0f3190ce8598b0b74cb45e345c53e63d04132edd148941c`

## data/K_counts.csv

Records | Columns
--- | ---
496 | 17

Column order

`variant` `Asciminib1` `Bosutinib1` `DMSO1` `Imatinib1` `Nilotinib1` `Ponatinib1` `day01` `Asciminib2` `Bosutinib2` `DMSO2` `Imatinib2` `Nilotinib2` `Ponatinib2` `day02` `unedit` `kind`

SHA-256 `4c332dab4acaa7f0cb52668c4e9ee46666a7c19b063ded1db9f77c42c06540d8`

## data/K_total.csv

Records | Columns
--- | ---
30 | 4

Column order

`exon` `condition` `total` `synpe`

SHA-256 `8c4abefb8807bad9c2f9c2354e6d813330b094f6b6344f454e28255cae070651`

## data/Lucini26_s3.csv

Records | Columns
--- | ---
231 | 7

Column order

`variant` `drug` `estimate_or_limit` `right_censored` `sd` `row` `grid_column`

SHA-256 `b83a92f386ed6e894fe7e8cc8706e5b5b1f701f66b0771f55a64d19946b93208`

## data/Lucini26_table1a.csv

Records | Columns
--- | ---
33 | 8

Column order

`variant` `Imatinib` `Nilotinib` `Dasatinib` `Bosutinib` `Ponatinib` `Asciminib` `Vamotinib`

SHA-256 `acbfb373de60fd89a4a2c0af8dc613e57c7e0f97b4868605f01fa7ec7a20adcc`

## data/PE_function.csv

Records | Columns
--- | ---
2,244 | 7

Column order

`position` `variant` `rep1` `rep2` `function` `kind` `domain`

SHA-256 `28e388e420cff446ccbd43ee7684ad7fdf83de90f11d73246c82948eb47f1834`

## data/imatinib_match.csv

Records | Columns
--- | ---
1,477 | 9

Column order

`variant` `pos` `raw0` `I` `U` `drug` `Imatinib` `y` `y_adj`

SHA-256 `3f31f2509342c7776b8beae6c300a71ceba2b30b501e2eafa3cabfb82f5213c4`

## data/L248_all.csv

Records | Columns
--- | ---
18 | 35

Column order

`variant` `base_freq` `fold` `growth` `norm` `ref` `alt` `pos` `region` `row` `count_rows` `countrow` `D0_1_count` `D0_2_count` `Asc_1_count` `Asc_2_count` `Asc_1_Fold_Change` `Asc_2_Fold_Change` `raw0` `raw300` `raw600` `raw1200` `type0` `function` `Imatinib` `Asciminib` `drug_effect` `branch` `norm_rank` `raw0_rank` `raw1200_rank` `drug_effect_rank` `base_freq_rank` `Asc_1_Fold_Change_rank` `Asc_2_Fold_Change_rank`

SHA-256 `4b69e11822afbb4b42f1b5c3d34e90c736d91170fe1ae3fddb11ccdfa9f4148e`

## data/Y_reference.csv

Records | Columns
--- | ---
3 | 10

Column order

`left` `right` `x_n` `y_n` `log2_raw` `background` `log2_adj` `ctrl_low` `ctrl_high` `frac_atleast_abs`

SHA-256 `a117d53acb1d46df1950ad27ced3776708743756e7fb81a460ff140943698cdd`

## data/Y_targets.csv

Records | Columns
--- | ---
11 | 10

Column order

`variant` `source_row` `source_col` `ratio` `controls` `ctrl_median` `ctrl_p025` `ctrl_p975` `percentile` `adjusted_log2`

SHA-256 `607f918d396bc99fdbf1cf671c71b3e62cae54aad4da7229a4b5e9c07251baa6`

## data/contact_targets.csv

Records | Columns
--- | ---
72 | 9

Column order

`pdb` `chain` `ligand` `pos` `aa` `full` `group_distance` `closest_observed` `ca_distance`

SHA-256 `c6561cd15d88f4a4e3d3154dde2eec72dd052401ad496ce4a11c88cf23830a33`

## data/human_region_167.csv

Records | Columns
--- | ---
167 | 14

Column order

`variant` `pos` `raw0` `high` `U` `I` `drug` `specific` `rep1_K562` `rep1_KCL22` `rep2_K562` `rep2_KCL22` `score_K562` `score_KCL22`

SHA-256 `350436e634bb4196f9c016799fb25c5462499c630eead6ee69c31f6ab86924f5`

## data/targets.csv

Records | Columns
--- | ---
33 | 8

Column order

`left` `right` `metric` `a` `b` `difference` `difference1` `difference2`

SHA-256 `828688709aa97e21dbad9ac17cbd053ab7a9fa99bff7b113cdf714728d9a01b4`

## data/Redaelli_II.csv

Records | Columns
--- | ---
28 | 7

Column order

`variant` `Imatinib` `Bosutinib` `Dasatinib` `Nilotinib` `Ponatinib` `DCC2036`

SHA-256 `2bb4f20c96d26a77abb86005bafb032718404c0f68479282993335a311100261`

## data/Sokirniy26.csv

Records | Columns
--- | ---
2,154 | 18

Column order

`variant` `base_freq` `fold` `growth` `norm` `ref` `alt` `pos` `region` `row` `count_rows` `countrow` `D0_1_count` `D0_2_count` `Asc_1_count` `Asc_2_count` `Asc_1_Fold_Change` `Asc_2_Fold_Change`

SHA-256 `116f5de5b4c899eab075c0294fb34329e722db29a84f3b6c55b74974c1ccb5ff`

## data/cell_sources.csv

Records | Columns
--- | ---
2 | 3

Column order

`file` `doi` `sha256`

SHA-256 `4d5a669d27b6f2ce445ead7c7b74a4e13f9b1f2fc3f331abe8a58695b6903586`

## data/count_inventory.csv

Records | Columns
--- | ---
48 | 6

Column order

`exon` `rep` `condition` `file` `blob` `size`

SHA-256 `1f9c21a36c8ad6dfaffe837bf193362a7f86166db2c91dcd8ab5429773a2f5cf`

## data/ena.csv

Records | Columns
--- | ---
22 | 8

Column order

`id` `name` `sample` `pairs` `mate` `file` `size` `md5`

SHA-256 `ba138fa639cfb8a476bbdb2d1edf99dec22df08cd35b66dd9e47a9c769269f79`

## data/f3.csv

Records | Columns
--- | ---
84 | 11

Column order

`species` `replicate` `39` `78` `156` `312` `625` `1250` `2500` `5000` `10000`

SHA-256 `8b18daeeccaedd5c4025cbdcf5f3949448568bfcbd7b1600216301ebee9dccca`

## data/human_counts.csv

Records | Columns
--- | ---
5,160 | 10

Column order

`variant` `exon` `day0_1` `DMSO_1` `Imatinib_1` `Asciminib_1` `day0_2` `DMSO_2` `Imatinib_2` `Asciminib_2`

SHA-256 `43372cfe8f722d291dcb09311adc0369f732acf4763946e554d27c6948510d32`

## data/k_file.csv

Records | Columns
--- | ---
30 | 2

Column order

`file` `sha`

SHA-256 `c45266c045d38d803bb755b6cd7218619257b97e33ab162590b30fe361d36bab`

## data/measurements.csv

Records | Columns
--- | ---
1,680 | 9

Column order

`sheet` `cell` `row` `variant` `pos` `drug` `rep1` `rep2` `score`

SHA-256 `a1c816dd1168f4813bfb026d0f6ce10b04eb6e3a141bbe252641bda9bd6b5925`

## structure/coordinates.json

A JSON array with coordinate records for chains A of 2HYY and 8SSN. Rebuild the subset with `structure/extract.py` and the two matching mmCIF files.

SHA-256 `25b5daa93b9b730b4a5ec61eaf0ed6ea67be3719053e1cb7223b2dbd2fab2ca6`
