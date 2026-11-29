# Contrast accuracy for blood pairs (tools/build_contrast_accuracy.R)

Built 2026-11-28. Called blood pairs: 1,386,312. Co-significant pair-by-contrast rows over 15 contrasts: 1,823,220.

Net figures remove the contrast's own share of positive and negative pairs (0.5 = no information in the sign).

## Held-out calibration

Each contrast predicted from the six contrasts that share neither of its cell types.

| pb | pair_contrasts | predicted | observed_net | observed_raw |
|---|---|---|---|---|
| (0,0.47] | 107078 | 0.459 | 0.479 | 0.469 |
| (0.47,0.49] | 365573 | 0.478 | 0.484 | 0.462 |
| (0.49,0.51] | 443217 | 0.502 | 0.507 | 0.517 |
| (0.51,0.53] | 430462 | 0.518 | 0.513 | 0.508 |
| (0.53,0.56] | 204169 | 0.543 | 0.533 | 0.492 |
| (0.56,0.6] | 134839 | 0.579 | 0.567 | 0.530 |
| (0.6,0.65] | 95667 | 0.622 | 0.605 | 0.565 |
| (0.65,1] | 42215 | 0.683 | 0.640 | 0.588 |

## By rung and ladder sign (co-significant pairs, all contrasts)

| rung | sign | pair_contrasts | observed_raw | observed_net | predicted_held_out |
|---|---|---|---|---|---|
| catalogue_consensus | -1 | 61227 | 0.472 | 0.523 | 0.528 |
| catalogue_consensus | 1 | 5459 | 0.537 | 0.492 | 0.496 |
| catalogue_single | -1 | 257404 | 0.455 | 0.506 | 0.507 |
| catalogue_single | 1 | 71165 | 0.565 | 0.516 | 0.517 |
| distance_only | -1 | 137527 | 0.492 | 0.543 | 0.548 |
| measured_blood_replicated | -1 | 39083 | 0.568 | 0.613 | 0.620 |
| measured_blood_replicated | 1 | 13693 | 0.655 | 0.607 | 0.616 |
| measured_blood_single | -1 | 75250 | 0.567 | 0.613 | 0.616 |
| measured_blood_single | 1 | 43375 | 0.610 | 0.562 | 0.565 |
| measured_nasal_single | -1 | 11583 | 0.492 | 0.537 | 0.537 |
| measured_nasal_single | 1 | 13110 | 0.553 | 0.509 | 0.508 |
| measured_solid | -1 | 17628 | 0.503 | 0.552 | 0.554 |
| measured_solid | 1 | 10222 | 0.536 | 0.486 | 0.486 |
| onco_consensus | -1 | 29545 | 0.555 | 0.599 | 0.602 |
| onco_consensus | 1 | 22776 | 0.544 | 0.503 | 0.505 |
| smr_acc_55 | -1 | 4764 | 0.407 | 0.460 | 0.459 |
| smr_acc_55 | 1 | 50414 | 0.552 | 0.502 | 0.501 |
| smr_acc_65 | -1 | 108102 | 0.438 | 0.489 | 0.489 |
| smr_acc_65 | 1 | 215549 | 0.559 | 0.507 | 0.505 |
| smr_acc_80 | -1 | 197246 | 0.444 | 0.496 | 0.497 |
| smr_acc_80 | 1 | 98075 | 0.552 | 0.500 | 0.498 |
| smr_acc_90 | -1 | 142524 | 0.455 | 0.506 | 0.508 |
| smr_acc_90 | 1 | 61612 | 0.546 | 0.495 | 0.495 |
| smr_acc_95 | -1 | 95313 | 0.470 | 0.519 | 0.524 |
| smr_acc_95 | 1 | 40574 | 0.533 | 0.484 | 0.483 |

## What the table holds, by rung and ladder sign

| rung | sign | pairs | package_lower | contrast | share_at_or_below_half | at_55 | at_60 |
|---|---|---|---|---|---|---|---|
| catalogue_consensus | -1 | 49635 | 0.713 | 0.531 | 0.173 | 10180 | 2559 |
| catalogue_consensus | 1 | 4458 | 0.714 | 0.486 | 1.000 | 0 | 0 |
| catalogue_single | -1 | 230128 | 0.660 | 0.513 | 0.247 | 16334 | 1505 |
| catalogue_single | 1 | 66488 | 0.658 | 0.512 | 0.120 | 3 | 0 |
| distance_only | -1 | 249687 | 0.672 | 0.552 | 0.071 | 134244 | 12544 |
| measured_blood_replicated | -1 | 13308 | 0.980 | 0.605 | 0.034 | 11388 | 6835 |
| measured_blood_replicated | 1 | 7088 | 0.980 | 0.605 | 0.020 | 6446 | 4415 |
| measured_blood_single | -1 | 32160 | 0.946 | 0.613 | 0.003 | 30114 | 19835 |
| measured_blood_single | 1 | 25597 | 0.946 | 0.552 | 0.204 | 12133 | 2684 |
| measured_nasal_single | -1 | 4382 | 0.872 | 0.551 | 0.150 | 2113 | 584 |
| measured_nasal_single | 1 | 3115 | 0.872 | 0.505 | 0.235 | 1 | 0 |
| measured_solid | -1 | 16576 | 0.815 | 0.558 | 0.091 | 8069 | 2730 |
| measured_solid | 1 | 12033 | 0.815 | 0.478 | 0.637 | 0 | 0 |
| onco_consensus | -1 | 17971 | 0.816 | 0.612 | 0.000 | 16428 | 10522 |
| onco_consensus | 1 | 15683 | 0.816 | 0.500 | 0.372 | 0 | 0 |
| smr_acc_55 | -1 | 2963 | 0.579 | 0.468 | 0.889 | 1 | 0 |
| smr_acc_55 | 1 | 38461 | 0.579 | 0.492 | 0.488 | 0 | 0 |
| smr_acc_65 | -1 | 74399 | 0.712 | 0.497 | 0.443 | 1708 | 48 |
| smr_acc_65 | 1 | 143900 | 0.712 | 0.498 | 0.438 | 2 | 0 |
| smr_acc_80 | -1 | 124434 | 0.834 | 0.503 | 0.421 | 6901 | 347 |
| smr_acc_80 | 1 | 61354 | 0.834 | 0.491 | 0.541 | 0 | 0 |
| smr_acc_90 | -1 | 85266 | 0.895 | 0.512 | 0.379 | 11204 | 432 |
| smr_acc_90 | 1 | 36289 | 0.895 | 0.487 | 0.501 | 7 | 0 |
| smr_acc_95 | -1 | 48638 | 0.958 | 0.523 | 0.251 | 10991 | 1569 |
| smr_acc_95 | 1 | 22299 | 0.958 | 0.478 | 0.967 | 0 | 0 |

## Coefficients

Log-odds that the ladder sign is right at a neutral base rate; one set for negative and one for positive calls.

| term | negative | positive |
|---|---|---|
| (Intercept) | 0.116 | 0.013 |
| bpsagree1 | -0.163 | 0.188 |
| bpsagree2 | -0.430 | 0.015 |
| bpsdisagree | -0.636 | -0.113 |
| dbd1 | 0.264 | -0.358 |
| dbd2 | 0.200 | -0.086 |
| dbd3 | 0.343 | -0.149 |
| dbd4 | 0.089 | 0.008 |
| dbdNA | 0.163 | -0.158 |
| meas:near | 0.068 | -0.137 |
| ntn2 | -0.015 | -0.055 |
| ntn3 | -0.098 | -0.024 |
| ntn4 | -0.225 | 0.027 |
| sbs2 | -0.008 | -0.001 |
| sbs2:meas | 0.022 | -0.010 |
| sbs3 | 0.071 | 0.000 |
| sbs3:meas | 0.022 | -0.231 |
| sbs4 | 0.189 | -0.001 |
| sbs4:meas | -0.081 | -0.222 |
| trcatalogue_consensus | 0.062 | -0.051 |
| trcatalogue_single | 0.007 | 0.061 |
| trdistance_only | -0.030 | NA |
| trmeasured_blood_replicated | 0.398 | 0.621 |
| trmeasured_blood_single | 0.377 | 0.342 |
| trmeasured_nasal_single | 0.106 | 0.063 |
| trmeasured_solid | 0.080 | 0.004 |
| tronco_consensus | 0.276 | 0.021 |
| trsmr_acc_55 | -0.129 | 0.013 |
| trsmr_acc_65 | -0.011 | 0.030 |
| trsmr_acc_90 | 0.027 | -0.023 |
| trsmr_acc_95 | 0.040 | -0.072 |

