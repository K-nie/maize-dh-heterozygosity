# All tests in one table, with Holm and Benjamini-Hochberg correction
# Usage: python test_table.py <results folder>   (after group_tests.R, robustness_checks.py, heterozygosity_history.py, cross_or_mixture.py)
import sys, os
import numpy as np, pandas as pd
RES = sys.argv[1]; T = pd.read_csv(os.path.join(RES, "group_tests.csv"))
R = pd.read_csv(os.path.join(RES, "robustness_checks.csv")).set_index("check").value; M = pd.read_csv(os.path.join(RES, "mixture_by_programme.csv")).set_index("unit_kept_together").p
C = pd.read_csv(os.path.join(RES, "read_count_test.csv")).set_index("group").p; Q = pd.read_csv(os.path.join(RES, "programme_series_plate_tests.csv")).set_index("comparison").p; W = pd.read_csv(os.path.join(RES, "wacci_intervals.csv")).set_index("measure").p
T = pd.concat([T, pd.DataFrame([
    ("Origin differs among CIMMYT series", "permutation, chi-square statistic", R["Origin differs among series, permutation p"]),
    ("Own and source families share a series", "permutation", R["Permutation p"]),
    ("Source family is close in line number within a series", "permutation", R["Permutation p, closeness"]),
    ("Tested and untested lines differ in heterozygosity", "Mann-Whitney", R["Mann-Whitney p, tested against not tested"]),
    ("Share of unequal mixtures differs between CKDHL and CZDHL", "permutation, families kept together", M["own_family"]),
    ("Detection of non-family alleles depends on read counts more in mixtures than in crosses", "Mann-Whitney", C["mixture against cross, Mann-Whitney"]),
    ("Share of mixtures differs between CKDHL and CZDHL, family-free classification", "permutation, blocks of 100 line numbers", Q["mixtures, CK against CZ"]),
    ("Share of mixtures differs between series 14 to 15 and 16 to 19", "permutation, blocks of 100 line numbers", Q["mixtures, series 14 and 15 against 16 to 19"]),
    ("Share above 5% differs between CK15 and later CK series", "Fisher exact", Q["heterozygous, CK15 against CK16 to CK19"]),
    ("Share of mixtures differs between WACCI and CIMMYT", "Fisher exact", W["mixtures among resolved lines, WACCI against CIMMYT, Fisher exact test"]),
    ("Heterozygous WACCI lines occupy adjacent wells", "permutation within plates", Q["adjacent wells with heterozygous WACCI lines, permutation within plates"])], columns=T.columns)], ignore_index=True)
p = T.p.values; n = len(p); o = np.argsort(p); h = np.maximum.accumulate((n - np.arange(n)) * p[o]).clip(max=1); b = np.minimum.accumulate((p[o] * n / np.arange(1, n + 1))[::-1])[::-1].clip(max=1)
T["p_holm"] = np.nan; T["p_BH"] = np.nan; T.loc[o, "p_holm"] = h; T.loc[o, "p_BH"] = b
T.to_csv(os.path.join(RES, "multiple_tests.csv"), index=False); print(T.to_string(index=False))
