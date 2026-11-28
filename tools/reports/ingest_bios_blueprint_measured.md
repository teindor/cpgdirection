# BIOS whole blood and BLUEPRINT purified cells prepared for the measured layer

Run 2026-11-28 20:06. Nothing in the package is changed. Window 250,000 bp; tss_dist = TSS - CpG. Add file: `tools/out/measured_eqtms_add_bios_blueprint.csv.gz` (67,124 rows).

| source | pairs | CpGs | genes | negative | within_10kb | median_abs_dist | vs_measured_blood | vs_any_measured | new_to_blood |
|---|---|---|---|---|---|---|---|---|---|
| bios_li2021 | 24,305 | 14,429 | 4,913 | 0.660 | 8,429 | 31,196 | 0.961 [0.957, 0.966] (n = 7,083) | 0.944 [0.939, 0.949] (n = 8,528) | 17,222 |
| blueprint_chen2016 | 42,819 | 26,860 | 9,989 | 0.600 | 13,135 | 35,826 | 0.969 [0.966, 0.972] (n = 13,097) | 0.946 [0.942, 0.949] (n = 15,180) | 29,722 |

- BIOS rows read: 39,002. Gene not in the gene table: 173. CpG and TSS on different chromosomes: 0. Beyond the window: 14,524. Second Ensembl gene of the same name for a CpG (weaker Z dropped): 0.
- BLUEPRINT: 53,369 cell-type rows, 43,086 pairs; 267 dropped as ties between cell types; held by one / two / three cell types: 34,712 /  6,198 /  1,909.
- BIOS against BLUEPRINT on shared pairs: 0.970 [0.966, 0.974] (n = 7,316). Their tss_dist differs by more than 1 kb on 2 of 7,316 shared pairs.
- BIOS tss_dist against the measured table's on shared blood pairs: within 1 kb on 4,786 of 7,083.

