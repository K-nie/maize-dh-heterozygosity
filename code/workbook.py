# Collects the result tables in one Excel workbook
# Usage: python code/workbook.py results <output xlsx>
import sys, os
import pandas as pd
from openpyxl.styles import Font, Alignment
from openpyxl.utils import get_column_letter
RES, OUT = sys.argv[1:3]
T = [("near_identical_lines", "Table S1. Near-identical pairs of lines"), ("diversity", "Table S2. Gene diversity of the four sets"), ("pairwise_fst", "Table S2. Pairwise FST"), ("amova", "Table S2. AMOVA"), ("families", "Table S3. The 54 CIMMYT families"),
     ("cimmyt_line_sources", "Table S4. Origin and source family of the 421 heterozygous CIMMYT lines"), ("line_history", "Table S4. Features and history of 207 heterozygous CIMMYT lines"), ("negative_controls", "Table S5. Homozygous lines as negative controls"), ("robustness_checks", "Table S5. Confidence interval, weighting, limits and simulated crosses"), ("sensitivity", "Table S6. Results under 24 settings"),
     ("exact_source_split", "Table S7. Source lines tested on separate chromosomes"), ("exact_source_lines", "Best source line of each of the 144 lines with non-family alleles"), ("wacci_line_sources", "Table S8. Origin of additional alleles in WACCI lines"), ("line_history_simulations", "Table S9. Accuracy by simulated history"), ("history_calibration", "Table S9. Agreement among neighbours and accuracy"), ("allele_loss_simulations", "Table S9. Simulated loss of alleles"),
     ("mixture_by_programme", "Share of mixtures compared between programmes"), ("shared_sources", "Table S10. Sharing of non-family alleles"), ("local_ancestry_by_line", "Table S11. Source alleles along chromosomes"), ("family_free_calls", "Classification without family information, 421 CIMMYT, 23 WACCI and 255 IITA lines"), ("family_free_summary", "Table S12. Classification without family information"), ("family_free_accuracy", "Table S12. Accuracy in simulated lines"), ("read_count_test", "Table S13. Dependence of allele detection on read counts"), ("read_count_detection", "Table S13. Detection of source alleles by read count ratio"), ("read_count_by_line", "Dependence on read counts by line"), ("second_genome_source", "Table S12. Origin of the second genome"), ("second_genome_estimate", "Share of untested lines with non-family alleles"), ("second_genome_by_line", "Origin of the second genome by line"), ("line_evidence_summary", "Table S13. Evidence within single lines"), ("line_evidence", "Evidence within single lines, by line"), ("source_line_other_SNPs", "Table S7. Source lines at SNPs not used in the search"), ("mixture_by_series", "Table S14. Mixtures by series"), ("programme_series_plate_tests", "Table S14. Tests of programme, series and plate position"), ("wacci_intervals", "Table S14. Shares with confidence intervals"), ("selection_gain_summary", "Table S15. Simulated selection gain"), ("multiple_tests", "Table S16. Statistical tests with corrected probabilities"),
     ("gene_pool_cimmyt", "Matching set of the non-family alleles"), ("gene_pool_simulations", "Matching set of 600 simulated crosses"), ("cimmyt_lines_fastmixture", "Source family from supervised fastmixture"), ("simulated_crosses_fastmixture", "Supervised fastmixture on 480 simulated crosses"), ("parent_search", "Parent pairs from sequoia (CTRL are simulated crosses)"),
     ("non_family_share_by_heterozygosity", "Non-family alleles by heterozygosity class (Figure S2b)"), ("heterozygosity_all_lines", "Heterozygosity of all lines (Fig. 1a)")]
with pd.ExcelWriter(OUT, engine="openpyxl") as w:
    pd.DataFrame([(n[:31], t, len(pd.read_csv(os.path.join(RES, n + ".csv")))) for n, t in T], columns=["Sheet", "Content", "Rows"]).to_excel(w, sheet_name="Contents", index=False)
    for n, t in T:
        d = pd.read_csv(os.path.join(RES, n + ".csv")); d = d.rename(columns={"Unnamed: 0": "set" if n in ("diversity", "pairwise_fst") else "class"}); d.to_excel(w, sheet_name=n[:31], index=False)
    for s in w.book.worksheets:
        s.freeze_panes = "A2"
        for r in s.iter_rows():
            for c in r: c.font = Font(name="Arial", size=10, bold=c.row == 1); c.alignment = Alignment(vertical="top", wrap_text=c.row == 1)
        for i, c in enumerate(s.iter_cols(min_row=1, max_row=min(s.max_row, 200)), 1): s.column_dimensions[get_column_letter(i)].width = min(70, max(9, max(len(str(x.value or "")) for x in c[1:] or c) + 2, len(str(c[0].value)) * .75))
    w.book.properties.creator = w.book.properties.lastModifiedBy = "Benjamin Narh-Madey"
