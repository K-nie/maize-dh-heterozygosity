# Data and code: heterozygosity in tropical maize doubled haploid lines

This repository holds the genotypes, result tables and code for the study "Heterozygous doubled haploid lines of tropical maize show genomic signatures of crosses and DNA mixtures" by Benjamin Narh-Madey, Pearl Abu, Georgina Lala Ehemba, Theresa Ankamah-Yeboah, Patrick Ofori Appiah, Comfort Frimpomaa Kwakye, Benjamin Aboagye Danso, Andrew Amegashie, Precious Fiifi Archibald Mensah and Charles Nelimor.

The study asks why some doubled haploid (DH) lines of maize (*Zea mays* L.) carry two alleles at many loci. It uses 2,555 DH lines of CIMMYT, 150 DH lines of WACCI, 1,457 inbred lines of IITA and 304 African landrace plants, genotyped with one DArTag panel.

## Contents

```
input/        genotypes used by the scripts (see input/README.md)
figure_data/  tables read by the figure scripts
results/      result tables (see results/README.md)
code/         Python and R scripts
```

## Requirements

Python 3.10 with the packages in `requirements.txt`. R 4.4 or later with ape, ggtree, ggplot2, ggsignif, patchwork, circlize, ComplexHeatmap, karyoploteR, png, AlphaSimR, rrBLUP, sequoia, lme4, lmerTest, emmeans, pegas and hierfstat. Versions are listed in `r-packages.csv`. `ancestry_programs.py` also needs Java 11 or later, Beagle 5.5, FLARE 0.6.1 and fastmixture 1.3.0.

## Scripts

Run every script from the repository root, in this order.

| Command | Analysis | Main output in `results/` |
| --- | --- | --- |
| `python code/sensitivity.py input results` | Family test under 24 settings, homozygous lines as negative controls | sensitivity.csv, negative_controls.csv, non_family_share_by_heterozygosity.csv |
| `python code/robustness_checks.py input results` | Confidence interval, weighting, series test, simulated crosses | robustness_checks.csv |
| `python code/ancestry_programs.py input results work beagle.jar flare.jar` | Source families with fastmixture, source copies along chromosomes with Beagle and FLARE | cimmyt_lines_fastmixture.csv, simulated_crosses_fastmixture.csv, local_ancestry_by_line.csv |
| `python code/gene_pool_and_wacci.py input results` | Matching set of maize, WACCI lines, near-identical lines | gene_pool_cimmyt.csv, wacci_line_sources.csv, near_identical_lines.csv |
| `python code/heterozygosity_history.py input results` | Source lines, history of heterozygous lines, shared sources | exact_source_lines.csv, exact_source_split.csv, line_history.csv, shared_sources.csv |
| `Rscript code/parent_search.R input results` | Parent search with sequoia | parent_search.csv |
| `python code/cross_or_mixture.py input results` | Crosses and mixtures without family information, read counts, series and plates | family_free_calls.csv, family_free_summary.csv, read_count_test.csv, mixture_by_series.csv, programme_series_plate_tests.csv, wacci_intervals.csv |
| `python code/origin_evidence.py input results` | Origin of the second genome in lines without a testable family, evidence within single lines | second_genome_source.csv, second_genome_estimate.csv, line_evidence_summary.csv |
| `python code/formula_checks.py input results` | Gene diversity, error of the family test with both parents left out, check of the equations | diversity.csv |
| `Rscript code/group_tests.R input results` | Mixed models, ANOVA, AMOVA, FST | group_tests.csv |
| `python code/test_table.py results` | Correction for multiple testing | multiple_tests.csv |
| `Rscript code/selection_simulation.R 300 results/alphasimr_selection.csv` | Simulated selection | alphasimr_selection.csv |
| `Rscript code/selection_rates.R results/alphasimr_rates.csv` | Other shares of heterozygous lines and numbers selected | alphasimr_rates.csv |
| `Rscript code/selection_observed_causes.R 500 results/selection_observed_causes.csv` | Selection with the observed histories | selection_observed_causes.csv |
| `Rscript code/figures_1_and_S2.R results input/cimmyt_genotypes.csv figures` | Figures 1 and S2 | |
| `Rscript code/figures_2_3_4_7.R figure_data results figures` | Figures 2, 3, 4, 7 and S1 | selection_gain_summary.csv |
| `Rscript code/figure_5.R results figures` | Figure 5 | |
| `Rscript code/figure_6.R results figures` | Figure 6 | |
| `python code/workbook.py results tables.xlsx` | All result tables in one workbook | |

`code/rebuild_from_raw.py` repeats the main results from the public source files. It reads `cimmyt_genotypes.vcf`, `iita_hapmap.csv`, `landrace_genotypes.csv` and `wacci_genotypes.xlsx` from one data folder.

`heterozygosity_history.py` runs for about 15 minutes on one processor and `cross_or_mixture.py` for about five minutes. The selection simulations run for about 15 minutes each on two processors.

## Data sources

- CIMMYT DH lines: BioStudies S-BSST3496, https://doi.org/10.6019/S-BSST3496
- IITA inbred lines: https://doi.org/10.6084/m9.figshare.29966027.v1 (CC BY 4.0)
- African landraces: https://doi.org/10.5281/zenodo.24408357 (CC BY 4.0)
- WACCI DH lines: this repository

## Licence

Code: MIT licence (`LICENSE`). Data and result tables: Creative Commons Attribution 4.0 International. The genotypes of CIMMYT, IITA and the landraces keep the terms of their original records.

## Citation

Narh-Madey B, Abu P, Ehemba GL, Ankamah-Yeboah T, Ofori Appiah P, Kwakye CF, Danso BA, Amegashie A, Mensah PFA, Nelimor C. Data and code: heterozygosity in tropical maize doubled haploid lines. Version 1.1.0. Zenodo. 2026. https://doi.org/10.5281/zenodo.25670803

## Contact

Benjamin Narh-Madey, West Africa Centre for Crop Improvement, University of Ghana, and Laboratory of Genetics, University of Wisconsin–Madison (narhmadey@wisc.edu, ORCID 0000-0002-6422-2521).
