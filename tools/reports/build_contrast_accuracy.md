# Contrast accuracy for blood pairs (tools/build_contrast_accuracy.R)

Built 2026-12-06. Called blood pairs: 1,270,391. Co-significant pair-by-contrast rows over 15 contrasts: 1,710,845.

Net figures remove the contrast's own share of positive and negative pairs (0.5 = no information in the sign).

## Held-out calibration

Each contrast predicted from the six contrasts that share neither of its cell types.

| pb | pair_contrasts | predicted | observed_net | observed_raw |
|---|---|---|---|---|
| (0,0.47] | 100955 | 0.458 | 0.476 | 0.468 |
| (0.47,0.49] | 337761 | 0.479 | 0.485 | 0.464 |
| (0.49,0.51] | 421617 | 0.501 | 0.507 | 0.522 |
| (0.51,0.53] | 369866 | 0.518 | 0.514 | 0.509 |
| (0.53,0.56] | 200628 | 0.544 | 0.534 | 0.507 |
| (0.56,0.6] | 139411 | 0.579 | 0.568 | 0.531 |
| (0.6,0.65] | 98385 | 0.622 | 0.607 | 0.567 |
| (0.65,1] | 42222 | 0.683 | 0.638 | 0.584 |

## By rung and ladder sign (co-significant pairs, all contrasts)

| rung | sign | pair_contrasts | observed_raw | observed_net | predicted_held_out |
|---|---|---|---|---|---|
| catalogue_consensus | -1 | 55185 | 0.477 | 0.529 | 0.533 |
| catalogue_consensus | 1 | 4618 | 0.529 | 0.482 | 0.487 |
| catalogue_single | -1 | 169468 | 0.457 | 0.508 | 0.509 |
| catalogue_single | 1 | 41929 | 0.583 | 0.532 | 0.534 |
| distance_only | -1 | 84438 | 0.505 | 0.555 | 0.562 |
| measured_blood_replicated | -1 | 39034 | 0.568 | 0.613 | 0.620 |
| measured_blood_replicated | 1 | 13668 | 0.655 | 0.607 | 0.615 |
| measured_blood_single | -1 | 75173 | 0.567 | 0.614 | 0.616 |
| measured_blood_single | 1 | 43337 | 0.610 | 0.561 | 0.564 |
| measured_nasal | -1 | 34482 | 0.499 | 0.548 | 0.548 |
| measured_nasal | 1 | 29409 | 0.569 | 0.519 | 0.518 |
| measured_solid | -1 | 14989 | 0.503 | 0.552 | 0.554 |
| measured_solid | 1 | 8514 | 0.537 | 0.486 | 0.486 |
| onco_consensus | -1 | 31571 | 0.553 | 0.598 | 0.600 |
| onco_consensus | 1 | 24663 | 0.543 | 0.501 | 0.503 |
| smr_acc_55 | -1 | 5714 | 0.404 | 0.458 | 0.458 |
| smr_acc_55 | 1 | 57704 | 0.553 | 0.501 | 0.501 |
| smr_acc_65 | -1 | 112755 | 0.439 | 0.491 | 0.491 |
| smr_acc_65 | 1 | 227062 | 0.557 | 0.505 | 0.503 |
| smr_acc_80 | -1 | 198481 | 0.445 | 0.497 | 0.498 |
| smr_acc_80 | 1 | 98788 | 0.552 | 0.500 | 0.497 |
| smr_acc_90 | -1 | 142500 | 0.455 | 0.506 | 0.509 |
| smr_acc_90 | 1 | 61651 | 0.546 | 0.494 | 0.494 |
| smr_acc_95 | -1 | 95194 | 0.469 | 0.520 | 0.524 |
| smr_acc_95 | 1 | 40518 | 0.533 | 0.483 | 0.482 |

## What the table holds, by rung and ladder sign

| rung | sign | pairs | package_lower | contrast | share_at_or_below_half | at_55 | at_60 |
|---|---|---|---|---|---|---|---|
| catalogue_consensus | -1 | 50644 | 0.654 | 0.540 | 0.152 | 14321 | 3721 |
| catalogue_consensus | 1 | 4071 | 0.654 | 0.476 | 1.000 | 0 | 0 |
| catalogue_single | -1 | 159266 | 0.624 | 0.516 | 0.168 | 21023 | 1181 |
| catalogue_single | 1 | 45411 | 0.624 | 0.528 | 0.092 | 2 | 0 |
| distance_only | -1 | 182719 | 0.618 | 0.561 | 0.027 | 126917 | 12397 |
| measured_blood_replicated | -1 | 13308 | 0.983 | 0.605 | 0.034 | 11380 | 6860 |
| measured_blood_replicated | 1 | 7088 | 0.983 | 0.605 | 0.020 | 6454 | 4389 |
| measured_blood_single | -1 | 32160 | 0.938 | 0.613 | 0.003 | 30094 | 19397 |
| measured_blood_single | 1 | 25597 | 0.938 | 0.552 | 0.135 | 12633 | 2641 |
| measured_nasal | -1 | 21465 | 0.673 | 0.557 | 0.034 | 11990 | 3330 |
| measured_nasal | 1 | 16657 | 0.674 | 0.513 | 0.288 | 0 | 0 |
| measured_solid | -1 | 15166 | 0.666 | 0.559 | 0.091 | 8697 | 2701 |
| measured_solid | 1 | 10920 | 0.666 | 0.474 | 0.761 | 0 | 0 |
| onco_consensus | -1 | 18611 | 0.725 | 0.611 | 0.000 | 16916 | 10804 |
| onco_consensus | 1 | 16205 | 0.725 | 0.498 | 0.373 | 0 | 0 |
| smr_acc_55 | -1 | 3343 | 0.631 | 0.465 | 0.893 | 9 | 0 |
| smr_acc_55 | 1 | 42540 | 0.631 | 0.493 | 0.544 | 3 | 0 |
| smr_acc_65 | -1 | 76529 | 0.719 | 0.498 | 0.443 | 1981 | 62 |
| smr_acc_65 | 1 | 149642 | 0.719 | 0.496 | 0.433 | 5 | 0 |
| smr_acc_80 | -1 | 124832 | 0.820 | 0.504 | 0.368 | 7715 | 348 |
| smr_acc_80 | 1 | 61581 | 0.820 | 0.491 | 0.531 | 0 | 0 |
| smr_acc_90 | -1 | 85364 | 0.881 | 0.512 | 0.353 | 7988 | 416 |
| smr_acc_90 | 1 | 36335 | 0.881 | 0.487 | 0.503 | 5 | 0 |
| smr_acc_95 | -1 | 48638 | 0.946 | 0.523 | 0.328 | 10757 | 1556 |
| smr_acc_95 | 1 | 22299 | 0.946 | 0.477 | 0.967 | 0 | 0 |

## Coefficients

Log-odds that the ladder sign is right at a neutral base rate; one set for negative and one for positive calls.

| term | negative | positive |
|---|---|---|
| (Intercept) | 0.119 | -0.009 |
| bpsagree1 | -0.157 | 0.191 |
| bpsagree2 | -0.422 | 0.021 |
| bpsdisagree | -0.631 | -0.069 |
| dbd1 | 0.265 | -0.359 |
| dbd2 | 0.208 | -0.091 |
| dbd3 | 0.356 | -0.148 |
| dbd4 | 0.106 | 0.011 |
| dbdNA | 0.159 | -0.153 |
| meas:near | 0.073 | -0.103 |
| ntn2 | -0.023 | -0.032 |
| ntn3 | -0.102 | -0.007 |
| ntn4 | -0.223 | 0.045 |
| sbs2 | -0.003 | 0.008 |
| sbs2:meas | -0.026 | -0.022 |
| sbs3 | 0.066 | -0.004 |
| sbs3:meas | -0.026 | -0.196 |
| sbs4 | 0.201 | -0.031 |
| sbs4:meas | -0.152 | -0.183 |
| trcatalogue_consensus | 0.068 | -0.081 |
| trcatalogue_single | 0.009 | 0.132 |
| trdistance_only | -0.038 | NA |
| trmeasured_blood_replicated | 0.443 | 0.598 |
| trmeasured_blood_single | 0.415 | 0.328 |
| trmeasured_nasal | 0.118 | 0.127 |
| trmeasured_solid | 0.085 | -0.001 |
| tronco_consensus | 0.268 | 0.018 |
| trsmr_acc_55 | -0.147 | 0.015 |
| trsmr_acc_65 | -0.009 | 0.025 |
| trsmr_acc_90 | 0.024 | -0.026 |
| trsmr_acc_95 | 0.033 | -0.069 |

