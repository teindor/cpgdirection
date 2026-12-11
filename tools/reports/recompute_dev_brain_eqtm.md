# Lead 18b: developmental cortex eQTMs with age removed

Run 2026-11-04 11:45. Paired donors 216 (fetal 3; 1-25 y 80; >25 y 119). Model: expr ~ meth + ns(age, df=4) [+ fetal] + sex + race; HEEBO probes averaged per gene.

| set | filter | pairs | adj_vs_unadj_same_data | attenuation_median | wang_dev_unadj | wang_ageing | rosmap_aged | measured_blood |
|---|---|---|---|---|---|---|---|---|
| fetal_to_25 | all | 14010 | 0.696 [0.689, 0.704] (n=14,010) | 0.40 | 0.643 [0.635, 0.651] (n=13,908) | 0.967 [0.937, 0.983] (n=245) | 0.753 [0.721, 0.782] (n=752) | 0.592 [0.562, 0.621] (n=1,051) |
| fetal_to_25 | nominal_p05 |  2517 | 0.921 [0.910, 0.931] (n=2,517) | 0.78 | 0.846 [0.831, 0.860] (n=2,449) | 1.000 [0.981, 1.000] (n=202) | 0.939 [0.908, 0.960] (n=344) | 0.701 [0.646, 0.750] (n=294) |
| fetal_to_25 | fdr05 |   778 | 0.982 [0.970, 0.989] (n=778) | 0.93 | 0.938 [0.918, 0.953] (n=728) | 1.000 [0.979, 1.000] (n=180) | 0.972 [0.943, 0.986] (n=248) | 0.812 [0.742, 0.867] (n=149) |
| postnatal_1_25 | all | 14010 | 0.796 [0.789, 0.803] (n=14,010) | 0.93 | 0.592 [0.584, 0.600] (n=13,908) | 0.927 [0.887, 0.953] (n=245) | 0.743 [0.711, 0.773] (n=752) | 0.548 [0.518, 0.578] (n=1,051) |
| postnatal_1_25 | nominal_p05 |  1606 | 0.986 [0.979, 0.991] (n=1,606) | 1.09 | 0.758 [0.736, 0.779] (n=1,567) | 0.988 [0.956, 0.997] (n=160) | 0.928 [0.891, 0.953] (n=277) | 0.745 [0.681, 0.800] (n=204) |
| postnatal_1_25 | fdr05 |   187 | 0.995 [0.970, 0.999] (n=187) | 1.02 | 0.938 [0.892, 0.965] (n=176) | 1.000 [0.964, 1.000] (n=103) | 0.975 [0.928, 0.991] (n=118) | 0.950 [0.863, 0.983] (n=60) |
| adult_over_25 | all | 14010 | 0.881 [0.875, 0.886] (n=14,010) | 1.03 | 0.504 [0.496, 0.513] (n=13,908) | 0.963 [0.932, 0.981] (n=245) | 0.730 [0.697, 0.761] (n=752) | 0.599 [0.569, 0.629] (n=1,051) |
| adult_over_25 | nominal_p05 |  1775 | 0.998 [0.994, 0.999] (n=1,775) | 1.08 | 0.607 [0.584, 0.630] (n=1,703) | 1.000 [0.981, 1.000] (n=203) | 0.935 [0.899, 0.958] (n=276) | 0.702 [0.638, 0.759] (n=215) |
| adult_over_25 | fdr05 |   299 | 1.000 [0.987, 1.000] (n=299) | 1.04 | 0.863 [0.816, 0.900] (n=256) | 1.000 [0.976, 1.000] (n=156) | 0.980 [0.943, 0.993] (n=150) | 0.878 [0.785, 0.935] (n=74) |

## Decision rule

- If postnatal 1-25 y age-adjusted signs (FDR < 0.05) agree with ROSMAP aged cortex at >= 0.85, the 0.73 figure was age confounding:
  the adult brain directions transport to youth and the developmental caveat can be softened to fetal/infant only.
- If agreement stays near 0.73 after adjustment, the developmental difference is real biology: keep the caveat and consider a
  separate developmental measured rung built from these age-adjusted pairs (cohort Jaffe_DLPFC_dev_ageadj).
- If few pairs survive adjustment, report the developmental layer as unvalidated and do not ship it.

