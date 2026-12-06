# Coupling scores for blood, rebuilt on the December ladder

Built 2026-12-06 14:16 UTC from the blood calls of the released tree for the 450K probes. R version 4.3.3 (2024-02-29), ranger 0.16.0, data.table 1.14.10. Threads 2.

## Input

- pair table: 1,897,539 rows, 1,897,539 distinct pairs, 1,270,391 usable, 1,270,391 called (a sign and an accuracy)
- measured table: 266,645 rows; blood pairs measured outside HELIX: 75,268; pairs measured outside blood: 167,734
- HELIX scan: 6,636,908 tested pairs, 29,511 significant
- ladder pairs tested by HELIX: 1,251,026 of 1,897,539; significant 27,482 (0.0220)

## Model: is the pair detected in HELIX (n = 823), genes held out in five folds

|   | pairs | significant | AUC |
|---|---|---|---|
| all ladder pairs tested by HELIX | 1,251,026 | 27,482 | 0.896 |
| pairs not measured in another cohort | 1,148,719 | 14,703 | 0.843 |
| no genetic evidence and not measured elsewhere | 797,981 | 5,400 | 0.795 |

Calibration of the held-out score (storey: share of non-null pairs, 1 - 2 x share of HELIX p above .5):

| bin | pairs | predicted | observed | nominal_p05 | storey |
|---|---|---|---|---|---|
| (0.001,0.003] | 10,155 | 0.0028 | 0.0015 | 0.082 | 0.121 |
| (0.003,0.01] | 909,206 | 0.0051 | 0.0040 | 0.083 | 0.144 |
| (0.01,0.03] | 161,667 | 0.0173 | 0.0156 | 0.142 | 0.238 |
| (0.03,0.1] | 117,437 | 0.0525 | 0.0541 | 0.237 | 0.364 |
| (0.1,0.3] | 36,143 | 0.1692 | 0.1736 | 0.462 | 0.612 |
| (0.3,1] | 16,418 | 0.4777 | 0.5300 | 0.771 | 0.853 |

Variable importance (share of the total): meas_blood_other 0.403; lsmr 0.203; ldist 0.063; smr_replication 0.057; smr_rung 0.051; meas_nonblood 0.044; n_instruments 0.030; n_pairs_cpg 0.028

## The table

- usable pairs: 1,270,391; scored: 1,270,391 (0 dropped for a feature level the model never saw); called pairs scored: 1,270,391 of 1,270,391
- score from the held-out fold (pair tested by HELIX): 781,365; from the full model (never tested by HELIX): 489,026
- coupled share, isotonic in the score: 0.116 to 0.807
- pairs with a score of .10 or more: 122,670; of .30 or more: 28,561

By evidence class (usable pairs):

| ev | pairs | median_accuracy | median_score | mean_coupled_share | share_score_ge_.10 |
|---|---|---|---|---|---|
| smr_replicated | 95,848 | 0.88 | 0.0746 | 0.458 | 0.371 |
| measured | 142,361 | 0.94 | 0.0545 | 0.411 | 0.386 |
| smr_high | 13,045 | 0.88 | 0.0387 | 0.371 | 0.181 |
| smr_weak | 43,661 | 0.72 | 0.0191 | 0.266 | 0.065 |
| smr_moderate | 498,549 | 0.82 | 0.0130 | 0.234 | 0.026 |
| catalogue_single | 204,677 | 0.62 | 0.0051 | 0.187 | 0.062 |
| onco_consensus | 34,816 | 0.72 | 0.0058 | 0.186 | 0.013 |
| catalogue_consensus | 54,715 | 0.65 | 0.0050 | 0.172 | 0.017 |
| distance_only | 182,719 | 0.63 | 0.0036 | 0.140 | 0.002 |

By answering source (called pairs):

| rung | pairs | median_score | mean_coupled_share |
|---|---|---|---|
| measured_blood_replicated | 20,396 | 0.4191 | 0.743 |
| measured_blood_single | 57,757 | 0.1058 | 0.488 |
| smr_acc_95 | 70,937 | 0.0908 | 0.477 |
| smr_acc_90 | 121,699 | 0.0257 | 0.300 |
| smr_acc_80 | 186,413 | 0.0154 | 0.249 |
| measured_solid_replicated | 1,716 | 0.0097 | 0.249 |
| measured_solid_single | 24,370 | 0.0073 | 0.243 |
| measured_nasal_single | 35,781 | 0.0071 | 0.234 |
| smr_acc_55 | 45,883 | 0.0118 | 0.222 |
| smr_acc_65 | 226,171 | 0.0114 | 0.221 |
| measured_nasal_replicated | 2,341 | 0.0069 | 0.218 |
| catalogue_single_blood_A | 204,677 | 0.0051 | 0.187 |
| onco_consensus | 34,816 | 0.0058 | 0.186 |
| catalogue_consensus_A | 54,715 | 0.0050 | 0.172 |
| distance_only_b4 | 19,901 | 0.0039 | 0.154 |
| distance_only_b3 | 28,703 | 0.0038 | 0.150 |
| distance_only_b2 | 45,507 | 0.0037 | 0.140 |
| distance_only_b1 | 88,608 | 0.0035 | 0.134 |

HELIX detection by genetic rung (pairs tested by HELIX; detected: HELIX p < .05):

| smr_rung | pairs | detected_p05 | significant | storey |
|---|---|---|---|---|
| replicated | 70,440 | 0.400 | 0.1546 | 0.542 |
| high | 5,847 | 0.291 | 0.0947 | 0.403 |
| weak | 23,096 | 0.197 | 0.0433 | 0.294 |
| reported | 35,515 | 0.186 | 0.0337 | 0.301 |
| moderate | 254,200 | 0.157 | 0.0231 | 0.256 |

Written: coupling_scores_blood.csv.gz, 1,270,391 rows (cpg_id, target_gene, coupling_score, coupled_share). Minutes: 7.9.
