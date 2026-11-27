# Contrast accuracy for blood pairs (tools/build_contrast_accuracy.R)

Built 2026-11-27. Called blood pairs: 1,366,781. Co-significant pair-by-contrast rows over 15 contrasts: 1,793,225.

Net figures remove the contrast's own share of positive and negative pairs (0.5 = no information in the sign).

## Held-out calibration

Each contrast predicted from the six contrasts that share neither of its cell types.

| pb | pair_contrasts | predicted | observed_net | observed_raw |
|---|---|---|---|---|
| (0,0.47] | 102883 | 0.455 | 0.473 | 0.466 |
| (0.47,0.49] | 374513 | 0.479 | 0.484 | 0.462 |
| (0.49,0.51] | 436571 | 0.501 | 0.506 | 0.517 |
| (0.51,0.53] | 446600 | 0.518 | 0.514 | 0.506 |
| (0.53,0.56] | 194993 | 0.543 | 0.535 | 0.492 |
| (0.56,0.6] | 114183 | 0.579 | 0.561 | 0.521 |
| (0.6,0.65] | 79705 | 0.621 | 0.600 | 0.562 |
| (0.65,1] | 43777 | 0.695 | 0.659 | 0.608 |

## By rung and ladder sign (co-significant pairs, all contrasts)

| rung | sign | pair_contrasts | observed_raw | observed_net | predicted_held_out |
|---|---|---|---|---|---|
| catalogue_consensus | -1 | 63940 | 0.471 | 0.522 | 0.526 |
| catalogue_consensus | 1 | 5765 | 0.540 | 0.495 | 0.499 |
| catalogue_single | -1 | 264240 | 0.457 | 0.507 | 0.508 |
| catalogue_single | 1 | 72627 | 0.565 | 0.517 | 0.517 |
| distance_only | -1 | 141819 | 0.494 | 0.544 | 0.550 |
| measured_blood_replicated | -1 | 14039 | 0.604 | 0.649 | 0.658 |
| measured_blood_replicated | 1 | 4767 | 0.614 | 0.566 | 0.569 |
| measured_blood_single | -1 | 41006 | 0.607 | 0.653 | 0.656 |
| measured_blood_single | 1 | 23223 | 0.629 | 0.581 | 0.585 |
| measured_nasal_single | -1 | 13387 | 0.516 | 0.560 | 0.560 |
| measured_nasal_single | 1 | 14385 | 0.572 | 0.528 | 0.528 |
| measured_solid | -1 | 19355 | 0.509 | 0.557 | 0.559 |
| measured_solid | 1 | 10946 | 0.537 | 0.488 | 0.488 |
| onco_consensus | -1 | 32337 | 0.554 | 0.598 | 0.601 |
| onco_consensus | 1 | 23616 | 0.544 | 0.503 | 0.505 |
| smr_acc_55 | -1 | 4822 | 0.408 | 0.460 | 0.459 |
| smr_acc_55 | 1 | 50852 | 0.552 | 0.501 | 0.501 |
| smr_acc_65 | -1 | 109556 | 0.438 | 0.489 | 0.489 |
| smr_acc_65 | 1 | 218315 | 0.559 | 0.507 | 0.505 |
| smr_acc_80 | -1 | 201911 | 0.446 | 0.497 | 0.499 |
| smr_acc_80 | 1 | 101177 | 0.552 | 0.500 | 0.498 |
| smr_acc_90 | -1 | 148946 | 0.456 | 0.506 | 0.509 |
| smr_acc_90 | 1 | 63882 | 0.546 | 0.496 | 0.496 |
| smr_acc_95 | -1 | 104054 | 0.473 | 0.523 | 0.527 |
| smr_acc_95 | 1 | 44258 | 0.541 | 0.492 | 0.492 |

## What the table holds, by rung and ladder sign

| rung | sign | pairs | package_lower | contrast | share_at_or_below_half | at_55 | at_60 |
|---|---|---|---|---|---|---|---|
| catalogue_consensus | -1 | 50452 | 0.713 | 0.529 | 0.172 | 10456 | 2661 |
| catalogue_consensus | 1 | 4550 | 0.714 | 0.487 | 0.991 | 26 | 19 |
| catalogue_single | -1 | 232348 | 0.660 | 0.514 | 0.229 | 17695 | 1563 |
| catalogue_single | 1 | 67129 | 0.658 | 0.512 | 0.121 | 221 | 167 |
| distance_only | -1 | 251482 | 0.672 | 0.553 | 0.072 | 136832 | 12825 |
| measured_blood_replicated | -1 | 4732 | 0.983 | 0.643 | 0.003 | 4562 | 3828 |
| measured_blood_replicated | 1 | 2384 | 0.983 | 0.555 | 0.254 | 1179 | 707 |
| measured_blood_single | -1 | 15834 | 0.950 | 0.649 | 0.007 | 15608 | 12668 |
| measured_blood_single | 1 | 13497 | 0.950 | 0.575 | 0.196 | 9546 | 5468 |
| measured_nasal_single | -1 | 4737 | 0.872 | 0.568 | 0.007 | 2763 | 1263 |
| measured_nasal_single | 1 | 3341 | 0.872 | 0.522 | 0.201 | 139 | 109 |
| measured_solid | -1 | 17283 | 0.816 | 0.559 | 0.063 | 8710 | 2723 |
| measured_solid | 1 | 12491 | 0.815 | 0.478 | 0.716 | 177 | 99 |
| onco_consensus | -1 | 18664 | 0.816 | 0.610 | 0.003 | 17045 | 10997 |
| onco_consensus | 1 | 16018 | 0.816 | 0.500 | 0.372 | 85 | 63 |
| smr_acc_55 | -1 | 2998 | 0.579 | 0.468 | 0.881 | 2 | 0 |
| smr_acc_55 | 1 | 38725 | 0.579 | 0.492 | 0.557 | 104 | 59 |
| smr_acc_65 | -1 | 75021 | 0.712 | 0.497 | 0.437 | 1826 | 55 |
| smr_acc_65 | 1 | 145324 | 0.712 | 0.498 | 0.437 | 595 | 336 |
| smr_acc_80 | -1 | 126405 | 0.834 | 0.505 | 0.417 | 8474 | 482 |
| smr_acc_80 | 1 | 62848 | 0.834 | 0.492 | 0.535 | 750 | 392 |
| smr_acc_90 | -1 | 87810 | 0.895 | 0.512 | 0.392 | 10216 | 782 |
| smr_acc_90 | 1 | 37463 | 0.895 | 0.488 | 0.498 | 663 | 309 |
| smr_acc_95 | -1 | 51528 | 0.958 | 0.524 | 0.320 | 11625 | 2224 |
| smr_acc_95 | 1 | 23717 | 0.958 | 0.484 | 0.896 | 1963 | 578 |

## Coefficients

Log-odds that the ladder sign is right at a neutral base rate; one set for negative and one for positive calls.

| term | negative | positive |
|---|---|---|
| (Intercept) | 0.111 | 0.009 |
| bpsagree1 | 0.109 | 0.440 |
| bpsagree2 | -0.298 | 0.279 |
| bpsdisagree | -0.556 | -0.139 |
| dbd1 | 0.260 | -0.373 |
| dbd2 | 0.194 | -0.102 |
| dbd3 | 0.340 | -0.187 |
| dbd4 | 0.082 | 0.004 |
| dbdNA | 0.163 | -0.157 |
| meas:near | 0.049 | -0.162 |
| ntn2 | -0.015 | -0.053 |
| ntn3 | -0.092 | -0.021 |
| ntn4 | -0.218 | 0.031 |
| sbs2 | 0.021 | -0.004 |
| sbs2:meas | 0.028 | -0.022 |
| sbs3 | 0.073 | 0.002 |
| sbs3:meas | 0.230 | -0.030 |
| sbs4 | 0.165 | -0.022 |
| sbs4:meas | 0.124 | -0.319 |
| trcatalogue_consensus | 0.054 | -0.044 |
| trcatalogue_single | 0.010 | 0.063 |
| trdistance_only | -0.019 | NA |
| trmeasured_blood_replicated | 0.243 | 0.451 |
| trmeasured_blood_single | 0.336 | 0.440 |
| trmeasured_nasal_single | 0.150 | 0.116 |
| trmeasured_solid | 0.072 | 0.002 |
| tronco_consensus | 0.265 | 0.025 |
| trsmr_acc_55 | -0.137 | 0.011 |
| trsmr_acc_65 | -0.014 | 0.030 |
| trsmr_acc_90 | 0.015 | -0.024 |
| trsmr_acc_95 | 0.016 | -0.071 |

