# NCBI AMR Isolates Analysis

A beginner-friendly Python (pandas) analysis of bacterial isolate metadata
downloaded from the NCBI Pathogen Detection database.

## Files

- `analysis.py` — the analysis script (top-to-bottom, beginner-level, commented)
- `isolates.csv` — the raw dataset (1,315 Salmonella isolates with AMR genotypes)
- `requirements.txt` — packages needed to run the script
- `top_amr_genes.png` — plot: top 10 COMPLETE AMR genes
- `isolates_per_year.png` — plot: isolates per year
- `tetA_by_year.png` — plot: tet(A) prevalence per year

## What the script does

1. Loads the CSV into a pandas DataFrame
2. Prints the first 5 rows, dataset shape, and column info
3. Counts isolates per year (from the `Create date` column)
4. Counts isolates per location (top 10)
5. Counts the most common **COMPLETE** AMR genes (top 10)
   — splits the `AMR genotypes` column so each gene is counted individually
6. Filters to clinical isolates (note: this dataset has **none** —
   all isolates are `environmental/other`)
7. Uses `groupby` to compare COMPLETE AMR gene counts between
   clinical vs non-clinical, plus a bonus comparison across isolation sources
8. Splits each isolate's `AMR genotypes` into a list of COMPLETE genes
   (`gene_list`) and counts them (`n_genes`)
9. Creates and saves three plots (PNG, dpi=150):
   - top 10 COMPLETE AMR genes
   - isolates per year
   - percentage of isolates carrying `tet(A)` per year
10. Runs a chi-square test comparing `tet(A)` prevalence between
    2025 and 2026 (2024 has too few isolates to include)

## Plots

![Top 10 COMPLETE AMR genes](top_amr_genes.png)

![Isolates per year](isolates_per_year.png)

![tet(A) prevalence per year](tetA_by_year.png)

## How to run

```bash
pip install -r requirements.txt
python analysis.py
```

## Sample results

- Top COMPLETE AMR genes: `mdsA` (1313), `mdsB` (1294), `tet(A)` (268), ...
- Years present: 2024 (31), 2025 (843), 2026 (441)
- All isolates are from Texas, USA (`USA:TX`)
- Average COMPLETE genes per isolate: ~3.4
- Chi-square test (tet(A), 2025 vs 2026): p = 0.046 → **significant** (p < 0.05)

## Notes

- The dataset contains no clinical isolates — the clinical filter correctly
  returns 0 and the script explains this in its output.
- Only AMR genes marked `=COMPLETE` are counted (PARTIAL / POINT / etc. are ignored).
