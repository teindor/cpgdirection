# CAAPA and URECA nasal-epithelium eQTMs folded into the measured layer

Run 2026-12-02 11:16. Add file: `tools/out/measured_eqtms_add_nasal_geo2026.csv.gz` (100,440 rows, 74,883 CpGs, 14,357 genes).

| tissue | before | after | multi_cohort | two_groups_agree_before | two_groups_agree_after |
|---|---|---|---|---|---|
| blood | 90023 | 90023 | 24001 | 20503 | 20503 |
| nasal_epithelium | 11045 | 99664 | 12431 | 0 | 9914 |
| solid_tissue | 76958 | 76958 | 9875 | 6891 | 6891 |

`two_groups_agree`: pairs seen in two or more donor groups with every cohort agreeing.

| source | tissue | pairs | already_measured_in_tissue | same_sign | opposite | new_to_tissue |
|---|---|---|---|---|---|---|
| caapa_nasal_geo | nasal_epithelium | 66,883 | 2,686 | 2,544 | 142 | 64,197 |
| ureca_nasal_geo | nasal_epithelium | 33,557 | 1,790 | 1,693 | 97 | 31,767 |

- pairs dropped as cohort ties: nasal_epithelium 206
- existing pairs whose sign changed: nasal_epithelium 23
- sources after: bios_li2021 17,111; blueprint_chen2016 26,556; caapa_nasal_geo 64,094; delahaye2018_placenta 2,075; eqtm_atlas 63,026; helix_dryad_2022 21,596; kennedy2018_gtp 1,532; kreitmaier2026_msk 12,386; liu2022_kidney 25,215; packaged_v1 2,874; ureca_nasal_geo 24,628; voisin2016_adipose 239; wang2021_S2 5,313

