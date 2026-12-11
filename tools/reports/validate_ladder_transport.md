# Ladder transport across tissue and age

Run 2026-11-04 10:39. Rungs scored only where n >= 200 for the order check.

## Agreement by source and reference (Wilson 95% CI)

| source | level | adult_blood | adult_cortex | child_blood | nasal | solid |
|---|---|---|---|---|---|---|
| blood_smr_rung | high | 0.927 [0.903, 0.945] (n=  589) | 0.739 [0.676, 0.792] (n=  218) | 0.970 [0.959, 0.978] (n=1,233) | 0.780 [0.723, 0.828] (n=  236) | 0.815 [0.775, 0.850] (n=  406) |
| blood_smr_rung | moderate | 0.803 [0.788, 0.817] (n=2,878) | 0.666 [0.643, 0.688] (n=1,693) | 0.895 [0.887, 0.902] (n=6,576) | 0.623 [0.600, 0.646] (n=1,692) | 0.698 [0.682, 0.714] (n=3,112) |
| blood_smr_rung | replicated | 0.914 [0.900, 0.926] (n=1,712) | 0.772 [0.745, 0.796] (n=1,055) | 0.970 [0.966, 0.974] (n=6,444) | 0.777 [0.746, 0.806] (n=  728) | 0.803 [0.785, 0.819] (n=2,016) |
| blood_smr_rung | reported | 0.616 [0.574, 0.657] (n=  521) | 0.533 [0.484, 0.581] (n=  396) | 0.668 [0.642, 0.693] (n=1,309) | 0.541 [0.490, 0.592] (n=  362) | 0.561 [0.522, 0.598] (n=  651) |
| blood_smr_rung | weak | 0.710 [0.649, 0.764] (n=  238) | 0.725 [0.626, 0.806] (n=   91) | 0.711 [0.668, 0.751] (n=  454) | 0.635 [0.539, 0.721] (n=  104) | 0.663 [0.589, 0.730] (n=  169) |
| brain_smr_tier | brain_T1 | 0.902 [0.880, 0.920] (n=  865) | 0.995 [0.990, 0.997] (n=1,521) | 0.877 [0.857, 0.895] (n=1,180) | 0.925 [0.896, 0.947] (n=  428) | 0.933 [0.920, 0.944] (n=1,755) |
| brain_smr_tier | brain_T2 | 0.725 [0.711, 0.739] (n=3,811) | 0.939 [0.930, 0.947] (n=2,904) | 0.709 [0.698, 0.721] (n=5,905) | 0.701 [0.676, 0.725] (n=1,375) | 0.789 [0.777, 0.800] (n=5,177) |
| brain_smr_tier | brain_T3 | - | - | - | - | - |
| measured_blood | measured_blood | - | 0.840 [0.822, 0.857] (n=1,654) | - | 0.911 [0.897, 0.923] (n=1,813) | 0.899 [0.889, 0.907] (n=4,149) |

## Does the blood SMR rung order hold in each reference? (monotone allows 0.02 slack)

| reference | rungs_scored | monotone |
|---|---|---|
| adult_blood | replicated > high > moderate > weak > reported | TRUE |
| adult_cortex | replicated > high > moderate > reported | TRUE |
| child_blood | replicated > high > moderate > weak > reported | TRUE |
| nasal | replicated > high > moderate > reported | TRUE |
| solid | replicated > high > moderate > reported | TRUE |

## Ruling 3: measured blood vs SMR moderate, by reference

| reference | moderate | n_mod | measured | n_meas | gap_measured_minus_moderate |
|---|---|---|---|---|---|
| adult_blood | 0.803 | 2878 | NA | NA | NA |
| adult_cortex | 0.666 | 1693 | 0.840 | 1654 | 0.174 |
| child_blood | 0.895 | 6576 | NA | NA | NA |
| nasal | 0.623 | 1692 | 0.911 | 1813 | 0.288 |
| solid | 0.698 | 3112 | 0.899 | 4149 | 0.201 |

Reading: ruling 3 (keep smr_moderate below catalogue_consensus / measured evidence) stands if the measured-minus-moderate gap
stays positive and widens away from blood. Full long table, including rung x replication x tier, in tools/out/ladder_transport.csv.

