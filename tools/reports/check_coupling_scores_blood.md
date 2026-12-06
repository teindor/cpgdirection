# Checks of the rebuilt coupling table (2026-12-06)

## Ladder pairs tested by HELIX (n = 823 children): detection and coupled share by evidence class

All ladder pairs HELIX tested: 1,251,026. Detected: HELIX p < .05. Coupled share: Storey estimate, 1 - 2 x share of p above .5.

| ev | pairs | detected_p05 | significant | coupled_share | sign_agree_when_significant |
|---|---|---|---|---|---|
| smr_replicated | 60,563 | 0.333 | 0.0701 | 0.489 | 0.969 |
| measured | 94,144 | 0.358 | 0.2278 | 0.433 | 0.996 |
| smr_high | 5,137 | 0.226 | 0.0284 | 0.343 | 0.925 |
| smr_weak | 17,959 | 0.163 | 0.0138 | 0.256 | 0.839 |
| smr_moderate | 234,845 | 0.137 | 0.0050 | 0.235 | 0.922 |
| no_evidence | 35,567 | 0.084 | 0.0003 | 0.183 |  |
| onco_consensus | 28,978 | 0.103 | 0.0013 | 0.181 | 0.703 |
| tissue_conflict | 22,498 | 0.083 | 0.0000 | 0.154 |  |
| catalogue_single | 168,106 | 0.084 | 0.0000 | 0.145 |  |
| catalogue_consensus | 47,642 | 0.083 | 0.0000 | 0.141 |  |
| distance_tissue_conflict | 357,943 | 0.078 | 0.0005 | 0.140 |  |
| distance_uninformative | 53,653 | 0.075 | 0.0000 | 0.125 |  |
| distance_only | 123,991 | 0.070 | 0.0000 | 0.113 | 0.000 |

By genetic rung (pairs with a genetic record):

| smr_rung | pairs | detected_p05 | coupled_share |
|---|---|---|---|
| replicated | 70,440 | 0.400 | 0.542 |
| high | 5,847 | 0.291 | 0.403 |
| reported | 35,515 | 0.186 | 0.301 |
| weak | 23,096 | 0.197 | 0.294 |
| moderate | 254,200 | 0.157 | 0.256 |

By answering source (called pairs):

| rung | pairs | detected_p05 | coupled_share |
|---|---|---|---|
| measured_blood_replicated | 14,682 | 0.861 | 0.913 |
| measured_blood_single | 33,832 | 0.498 | 0.602 |
| smr_acc_95 | 40,793 | 0.410 | 0.559 |
| smr_acc_90 | 64,280 | 0.191 | 0.320 |
| smr_acc_80 | 92,769 | 0.146 | 0.253 |
| smr_acc_65 | 103,777 | 0.115 | 0.203 |
| smr_acc_55 | 16,885 | 0.116 | 0.194 |
| onco_consensus | 28,978 | 0.103 | 0.181 |
| measured_nasal_replicated | 1,786 | 0.105 | 0.180 |
| measured_solid_replicated | 1,344 | 0.115 | 0.173 |
| measured_nasal_single | 25,338 | 0.090 | 0.153 |
| measured_solid_single | 17,162 | 0.089 | 0.148 |
| catalogue_single_blood_A | 168,106 | 0.084 | 0.145 |
| catalogue_consensus_A | 47,642 | 0.083 | 0.141 |
| distance_only_b4 | 14,333 | 0.076 | 0.137 |
| distance_only_b2 | 29,011 | 0.069 | 0.123 |
| distance_only_b3 | 19,646 | 0.071 | 0.112 |
| distance_only_b1 | 61,001 | 0.068 | 0.103 |

## The held-out score

- AUC, genes held out, all ladder pairs HELIX tested: 0.896 (1,251,026 pairs, 27,482 significant)
| bin | pairs | predicted | observed | coupled_share |
|---|---|---|---|---|
| [0,0.03] | 1,081,028 | 0.007 | 0.006 | 0.158 |
| (0.03,0.1] | 117,437 | 0.052 | 0.054 | 0.364 |
| (0.1,0.3] | 36,143 | 0.169 | 0.174 | 0.612 |
| (0.3,1] | 16,418 | 0.478 | 0.530 | 0.853 |

## New table against the table of 29 Nov

- rows: new 1,270,391, old 1,386,312; in both 1,244,345; new only 26,046; old only 141,967
- rank correlation of the score on shared pairs: 0.968; of the coupled share: 0.967
- median absolute change of the score on shared pairs: 0.00136; share of shared pairs that stay on the same side of .10: 0.987
- pairs at .10 or more: new 122,673, old 115,637; at .30 or more: new 28,561, old 27,921
- called pairs of the December ladder: 1,270,391; with a score in the new table: 1,270,391; in the old table: 1,244,345
