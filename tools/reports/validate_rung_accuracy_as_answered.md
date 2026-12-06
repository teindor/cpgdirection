# The ladder as it answers: each source scored on the pairs it would be the answer for

Run 2026-12-06 14:45. Folds that score distance only; each yardstick pair once, in its first fold; measured sources formed without the fold's donors. `all pairs it calls`: the figure of tools/reports/validate_rung_accuracy.md, restricted to these folds. `as answered, current order`: the order the package takes from that table. `stepwise order`: at each step the source with the highest lower bound on the pairs still unanswered (30 or more) answers them; it stops when none has a lower bound above 0.5 there. With --write-r the stepwise order and its figures are written to CPGD_LADDER_STEPS in R/rung_accuracy_table.R.

## blood (adult): MESA + BLUEPRINT

Yardstick pairs: 48,376. Unanswered under the current order: 9,516 (plus 242 abstaining as catalogue conflicts); under the stepwise order: 12,643 (plus 208).

| source | all pairs it calls: n | agree | current rank | figure carried (lower) | as answered: n | agree | 95% CI | stepwise step | n | agree | lower |
|---|---|---|---|---|---|---|---|---|---|---|---|
| measured_blood_replicated | 6,783 | 0.986 | 1 | 0.984 (0.980) | 6,783 | 0.986 | [0.983, 0.988] | 1 | 6,783 | 0.986 | 0.983 |
| smr_acc_95 | 11,549 | 0.961 | 2 | 0.961 (0.958) | 7,969 | 0.951 | [0.946, 0.955] | 2 | 7,969 | 0.951 | 0.946 |
| measured_blood_single | 10,413 | 0.950 | 3 | 0.950 (0.946) | 6,940 | 0.944 | [0.938, 0.949] | 3 | 6,940 | 0.944 | 0.938 |
| measured_solid_replicated | 1,641 | 0.937 | 4 | 0.937 (0.924) | 198 | 0.808 | [0.748, 0.857] | 6 | 102 | 0.843 | 0.760 |
| smr_acc_90 | 4,424 | 0.904 | 5 | 0.904 (0.895) | 2,618 | 0.892 | [0.880, 0.904] | 4 | 2,673 | 0.893 | 0.881 |
| measured_nasal_replicated | 1,509 | 0.884 | 6 | 0.884 (0.867) | 158 | 0.722 | [0.647, 0.786] | 12 | 56 | 0.786 | 0.662 |
| smr_acc_80 | 3,719 | 0.846 | 7 | 0.846 (0.834) | 2,384 | 0.838 | [0.822, 0.852] | 5 | 2,449 | 0.835 | 0.820 |
| onco_consensus | 3,336 | 0.829 | 8 | 0.829 (0.816) | 752 | 0.750 | [0.718, 0.780] | 7 | 786 | 0.756 | 0.724 |
| measured_solid_single | 4,158 | 0.819 | 9 | 0.819 (0.807) | 567 | 0.711 | [0.672, 0.747] | 10 | 435 | 0.703 | 0.659 |
| measured_nasal_single | 3,823 | 0.805 | 10 | 0.805 (0.792) | 707 | 0.696 | [0.661, 0.729] | 9 | 710 | 0.708 | 0.674 |
| distance_only_b1 | 4,893 | 0.771 | 11 | 0.773 (0.761) | 1,049 | 0.652 | [0.623, 0.680] | 13 | 930 | 0.681 | 0.650 |
| catalogue_single_nasal_B | 253 | 0.771 | 12 | 0.771 (0.715) | 21 | 0.619 | [0.409, 0.792] |  |  |  |  |
| catalogue_consensus_A | 2,145 | 0.733 | 13 | 0.733 (0.714) | 507 | 0.694 | [0.653, 0.733] | 11 | 502 | 0.695 | 0.654 |
| smr_acc_65 | 2,368 | 0.730 | 14 | 0.730 (0.711) | 1,248 | 0.755 | [0.730, 0.778] | 8 | 1,579 | 0.741 | 0.719 |
| distance_only_b2 | 3,717 | 0.722 | 15 | 0.722 (0.708) | 593 | 0.646 | [0.607, 0.683] | 16 | 531 | 0.669 | 0.627 |
| catalogue_single_blood_A | 5,005 | 0.704 | 16 | 0.704 (0.691) | 1,191 | 0.652 | [0.624, 0.678] | 15 | 1,181 | 0.652 | 0.624 |
| catalogue_consensus_B | 149 | 0.725 | 17 | 0.725 (0.648) | 6 | 0.500 | [0.188, 0.812] |  |  |  |  |
| distance_only_b3 | 3,805 | 0.630 | 18 | 0.628 (0.613) | 837 | 0.597 | [0.564, 0.630] | 17 | 819 | 0.604 | 0.570 |
| catalogue_single_nasal_A | 3,698 | 0.611 | 19 | 0.611 (0.596) | 645 | 0.474 | [0.436, 0.513] |  |  |  |  |
| smr_acc_55 | 607 | 0.618 | 20 | 0.618 (0.579) | 176 | 0.699 | [0.627, 0.762] | 14 | 308 | 0.685 | 0.631 |
| catalogue_single_solid_A | 1,689 | 0.596 | 21 | 0.596 (0.572) | 296 | 0.537 | [0.480, 0.593] |  |  |  |  |
| catalogue_single_blood_B | 40 | 0.725 | 22 | 0.725 (0.572) |  |  |  |  |  |  |  |
| distance_only_b5 | 9,154 | 0.568 | 23 | 0.568 (0.558) | 2,276 | 0.550 | [0.530, 0.570] |  |  |  |  |
| distance_only_b4 | 3,067 | 0.576 | 24 | 0.575 (0.558) | 697 | 0.549 | [0.512, 0.586] | 18 | 772 | 0.554 | 0.519 |

## nasal_epithelium (any): CAAPA nasal + URECA nasal

Yardstick pairs: 91,864. Unanswered under the current order: 39,801 (plus 446 abstaining as catalogue conflicts); under the stepwise order: 41,239 (plus 446).

| source | all pairs it calls: n | agree | current rank | figure carried (lower) | as answered: n | agree | 95% CI | stepwise step | n | agree | lower |
|---|---|---|---|---|---|---|---|---|---|---|---|
| measured_nasal_replicated | 1,357 | 1.000 | 1 | 0.996 (0.991) | 1,357 | 1.000 | [0.997, 1.000] | 1 | 1,357 | 1.000 | 0.997 |
| measured_nasal_single | 8,796 | 0.973 | 2 | 0.973 (0.969) | 8,796 | 0.973 | [0.969, 0.976] | 2 | 8,796 | 0.973 | 0.969 |
| measured_solid_replicated | 2,204 | 0.955 | 3 | 0.955 (0.945) | 1,061 | 0.934 | [0.917, 0.947] | 3 | 1,061 | 0.934 | 0.917 |
| measured_blood_replicated | 3,790 | 0.903 | 4 | 0.905 (0.895) | 2,063 | 0.866 | [0.850, 0.880] | 4 | 2,063 | 0.866 | 0.850 |
| onco_consensus | 3,654 | 0.877 | 5 | 0.882 (0.871) | 2,093 | 0.850 | [0.835, 0.865] | 5 | 2,093 | 0.850 | 0.835 |
| measured_solid_single | 6,084 | 0.828 | 6 | 0.828 (0.819) | 3,505 | 0.793 | [0.779, 0.806] | 6 | 3,505 | 0.793 | 0.779 |
| distance_only_b1 | 4,646 | 0.822 | 7 | 0.822 (0.811) | 2,280 | 0.754 | [0.736, 0.771] | 7 | 2,280 | 0.754 | 0.736 |
| smr_acc_95 | 3,754 | 0.804 | 8 | 0.804 (0.791) | 1,044 | 0.678 | [0.649, 0.706] | 14 | 525 | 0.667 | 0.625 |
| catalogue_consensus_B | 202 | 0.842 | 9 | 0.842 (0.785) | 66 | 0.833 | [0.726, 0.904] | 8 | 68 | 0.838 | 0.733 |
| catalogue_single_nasal_B | 353 | 0.805 | 10 | 0.805 (0.760) | 137 | 0.788 | [0.713, 0.848] | 9 | 142 | 0.796 | 0.722 |
| distance_only_b2 | 4,327 | 0.769 | 11 | 0.769 (0.756) | 2,210 | 0.723 | [0.704, 0.741] | 10 | 2,299 | 0.727 | 0.708 |
| measured_blood_single | 4,183 | 0.760 | 12 | 0.766 (0.753) | 1,615 | 0.710 | [0.687, 0.731] | 12 | 1,726 | 0.702 | 0.680 |
| catalogue_consensus_A | 4,045 | 0.752 | 13 | 0.751 (0.738) | 1,931 | 0.672 | [0.651, 0.693] | 15 | 1,469 | 0.634 | 0.609 |
| distance_only_b3 | 5,546 | 0.717 | 14 | 0.717 (0.705) | 2,526 | 0.698 | [0.680, 0.716] | 11 | 3,074 | 0.704 | 0.687 |
| catalogue_single_nasal_A | 8,704 | 0.697 | 15 | 0.698 (0.688) | 5,005 | 0.629 | [0.615, 0.642] | 16 | 4,621 | 0.617 | 0.603 |
| catalogue_single_blood_B | 69 | 0.797 | 16 | 0.797 (0.688) | 9 | 0.778 | [0.453, 0.937] |  |  |  |  |
| smr_acc_90 | 2,246 | 0.693 | 17 | 0.689 (0.669) | 691 | 0.603 | [0.567, 0.639] | 18 | 506 | 0.605 | 0.562 |
| distance_only_b4 | 4,758 | 0.670 | 18 | 0.670 (0.656) | 2,131 | 0.656 | [0.636, 0.676] | 13 | 2,771 | 0.678 | 0.661 |
| catalogue_single_blood_A | 7,608 | 0.633 | 19 | 0.632 (0.621) | 4,227 | 0.569 | [0.554, 0.584] | 19 | 3,264 | 0.556 | 0.539 |
| smr_acc_80 | 2,243 | 0.622 | 20 | 0.621 (0.602) | 680 | 0.568 | [0.530, 0.604] | 20 | 543 | 0.578 | 0.536 |
| distance_only_b5 | 14,113 | 0.607 | 21 | 0.607 (0.599) | 6,758 | 0.593 | [0.581, 0.604] | 17 | 8,016 | 0.594 | 0.583 |
| catalogue_single_solid_A | 3,233 | 0.589 | 22 | 0.588 (0.571) | 1,432 | 0.494 | [0.468, 0.520] |  |  |  |  |
| smr_acc_55 | 503 | 0.425 |  |  |  |  |  |  |  |  |  |
| smr_acc_65 | 1,956 | 0.507 |  |  |  |  |  |  |  |  |  |

## solid_tissue (any): FUSION + GTEx solid + osteoarthritis joint tissues + kidney

Yardstick pairs: 75,312. Unanswered under the current order: 20,972 (plus 514 abstaining as catalogue conflicts); under the stepwise order: 21,859 (plus 514).

| source | all pairs it calls: n | agree | current rank | figure carried (lower) | as answered: n | agree | 95% CI | stepwise step | n | agree | lower |
|---|---|---|---|---|---|---|---|---|---|---|---|
| measured_solid_replicated | 1,699 | 0.972 | 1 | 0.941 (0.929) | 1,699 | 0.972 | [0.963, 0.979] | 1 | 1,699 | 0.972 | 0.963 |
| measured_nasal_replicated | 2,835 | 0.917 | 2 | 0.917 (0.906) | 2,254 | 0.901 | [0.888, 0.913] | 2 | 2,254 | 0.901 | 0.888 |
| measured_blood_replicated | 4,373 | 0.907 | 3 | 0.907 (0.898) | 3,174 | 0.889 | [0.878, 0.900] | 3 | 3,174 | 0.889 | 0.878 |
| onco_consensus | 4,762 | 0.895 | 4 | 0.895 (0.886) | 3,647 | 0.879 | [0.868, 0.889] | 4 | 3,647 | 0.879 | 0.868 |
| measured_solid_single | 5,953 | 0.880 | 5 | 0.880 (0.872) | 4,148 | 0.865 | [0.854, 0.875] | 5 | 4,148 | 0.865 | 0.854 |
| smr_acc_95 | 5,707 | 0.850 | 6 | 0.850 (0.841) | 2,425 | 0.796 | [0.779, 0.811] | 7 | 2,196 | 0.795 | 0.778 |
| measured_nasal_single | 5,977 | 0.827 | 7 | 0.827 (0.817) | 3,484 | 0.793 | [0.779, 0.806] | 6 | 3,713 | 0.794 | 0.780 |
| distance_only_b1 | 5,926 | 0.811 | 8 | 0.811 (0.801) | 2,842 | 0.777 | [0.761, 0.792] | 8 | 2,842 | 0.777 | 0.761 |
| catalogue_consensus_B | 241 | 0.851 | 9 | 0.851 (0.800) | 72 | 0.778 | [0.669, 0.858] |  |  |  |  |
| measured_blood_single | 4,680 | 0.807 | 10 | 0.809 (0.797) | 1,619 | 0.767 | [0.746, 0.787] | 9 | 1,621 | 0.767 | 0.746 |
| catalogue_consensus_A | 3,919 | 0.766 | 11 | 0.766 (0.753) | 2,013 | 0.746 | [0.727, 0.765] | 10 | 2,013 | 0.746 | 0.727 |
| distance_only_b2 | 5,525 | 0.761 | 12 | 0.762 (0.751) | 2,535 | 0.735 | [0.717, 0.751] | 11 | 2,578 | 0.734 | 0.717 |
| catalogue_single_nasal_B | 328 | 0.790 | 13 | 0.790 (0.742) | 66 | 0.758 | [0.642, 0.845] |  |  |  |  |
| smr_acc_90 | 2,743 | 0.741 | 14 | 0.741 (0.724) | 1,010 | 0.696 | [0.667, 0.724] | 12 | 1,012 | 0.697 | 0.668 |
| catalogue_single_blood_B | 66 | 0.803 | 15 | 0.803 (0.692) | 6 | 1.000 | [0.610, 1.000] |  |  |  |  |
| catalogue_single_nasal_A | 6,432 | 0.693 | 16 | 0.693 (0.681) | 3,003 | 0.650 | [0.632, 0.667] | 15 | 2,622 | 0.637 | 0.618 |
| catalogue_single_blood_A | 8,138 | 0.674 | 17 | 0.674 (0.663) | 4,415 | 0.650 | [0.636, 0.664] | 14 | 3,997 | 0.648 | 0.633 |
| distance_only_b3 | 7,108 | 0.672 | 18 | 0.673 (0.662) | 2,895 | 0.663 | [0.646, 0.680] | 13 | 3,763 | 0.677 | 0.662 |
| smr_acc_80 | 2,694 | 0.678 | 19 | 0.678 (0.660) | 736 | 0.630 | [0.595, 0.665] | 16 | 739 | 0.632 | 0.597 |
| catalogue_single_solid_A | 2,853 | 0.630 | 20 | 0.630 (0.612) | 1,340 | 0.556 | [0.529, 0.582] |  |  |  |  |
| distance_only_b5 | 15,290 | 0.601 | 21 | 0.602 (0.594) | 7,373 | 0.602 | [0.591, 0.613] | 17 | 7,724 | 0.605 | 0.594 |
| distance_only_b4 | 6,040 | 0.594 | 22 | 0.595 (0.582) | 2,607 | 0.582 | [0.562, 0.600] | 18 | 2,703 | 0.584 | 0.565 |
| smr_acc_65 | 1,915 | 0.572 | 23 | 0.572 (0.550) | 463 | 0.568 | [0.523, 0.612] | 19 | 494 | 0.575 | 0.531 |
| smr_acc_55 | 649 | 0.448 |  |  |  |  |  |  |  |  |  |

## blood (child): HELIX (non-catalogue pairs), in the adult order, above the first distance band

| adult step | source | as answered: n | agree | 95% CI | carried in child blood |
|---|---|---|---|---|---|
| 1 | measured_blood_replicated | 827 | 0.987 | [0.976, 0.993] | this figure |
| 2 | smr_acc_95 | 742 | 0.910 | [0.887, 0.928] | this figure |
| 3 | measured_blood_single | 977 | 0.934 | [0.917, 0.948] | this figure |
| 4 | smr_acc_90 | 352 | 0.923 | [0.891, 0.947] | this figure |
| 5 | smr_acc_80 | 258 | 0.872 | [0.826, 0.907] | this figure |
| 6 | measured_solid_replicated | 10 | 0.900 | [0.596, 0.982] | the adult figure (fewer than 100 pairs) |
| 7 | onco_consensus | 60 | 0.633 | [0.507, 0.744] | the adult figure (fewer than 100 pairs) |
| 8 | smr_acc_65 | 151 | 0.775 | [0.702, 0.834] | this figure |
| 9 | measured_nasal_single | 101 | 0.782 | [0.692, 0.852] | this figure |
| 10 | measured_solid_single | 42 | 0.833 | [0.694, 0.917] | the adult figure (fewer than 100 pairs) |
| 11 | catalogue_consensus_A | 1 | 1.000 | [0.207, 1.000] | the adult figure (fewer than 100 pairs) |
| 12 | measured_nasal_replicated | 11 | 0.727 | [0.434, 0.903] | the adult figure (fewer than 100 pairs) |

