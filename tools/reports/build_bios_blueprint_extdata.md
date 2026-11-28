# BIOS whole blood and BLUEPRINT purified-cell eQTMs folded into the measured layer

Run 2026-11-28 20:06. Add file: `tools/out/measured_eqtms_add_bios_blueprint.csv.gz` (67,124 rows, 34,888 CpGs, 11,517 genes).

| tissue | before | after | multi_cohort | two_groups_agree_before | two_groups_agree_after |
|---|---|---|---|---|---|
| blood | 46790 | 90023 | 24001 | 7159 | 20503 |
| nasal_epithelium | 11045 | 11045 | 4107 | 0 | 0 |
| solid_tissue | 76958 | 76958 | 9875 | 6891 | 6891 |

`two_groups_agree`: pairs seen in two or more donor groups with every cohort agreeing.

| source | tissue | pairs | already_measured_in_tissue | same_sign | opposite | new_to_tissue |
|---|---|---|---|---|---|---|
| bios_li2021 | blood | 24,305 | 7,083 | 6,809 | 274 | 17,222 |
| blueprint_chen2016 | blood | 42,819 | 13,097 | 12,695 | 402 | 29,722 |

- pairs dropped as cohort ties: blood 545
- existing pairs whose sign changed: blood 77
- sources after: bios_li2021 17,111; blueprint_chen2016 26,556; delahaye2018_placenta 2,075; eqtm_atlas 63,129; helix_dryad_2022 21,596; kennedy2018_gtp 1,532; kreitmaier2026_msk 12,386; liu2022_kidney 25,215; packaged_v1 2,874; voisin2016_adipose 239; wang2021_S2 5,313

