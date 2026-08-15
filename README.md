# Texas Salmonella AMR Surveillance Analysis

Exploratory analysis of antimicrobial resistance (AMR) gene patterns in 1,315
Salmonella isolates from Texas, using public data from NCBI Pathogen Detection.

## Why this project

I work in a CAP/CLIA clinical microbiology lab, where I identify pathogens
and antimicrobial resistance using PCR and Sanger sequencing. I built this
project to learn the computational side of the data I help generate — taking
real NCBI surveillance data for Salmonella from raw download to statistical
findings.

## Files

- `analysis.py` — the analysis script (top-to-bottom, beginner-level, commented)
- `isolates.csv` — the raw dataset (1,315 Salmonella isolates with AMR genotypes)
- `requirements.txt` — packages needed to run the script
- `gene_chi2_comparison.py` — bonus: chi-square test (2025 vs 2026) for several AMR genes
- `gene_chi2_all.py` — bonus: chi-square test for ALL COMPLETE AMR genes with Bonferroni correction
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

## Key findings

- Top COMPLETE AMR genes: `mdsA` (1313), `mdsB` (1294), `tet(A)` (268),
  `aph(3'')-Ib` (169), `aph(6)-Id` (161), `sul1` (138), `floR` (138),
  `aadA1` (129), `sul2` (96), `tet(B)` (82)
- Years present: 2024 (31), 2025 (843), 2026 (441)
- All isolates are from Texas, USA (`USA:TX`)
- Average COMPLETE genes per isolate: ~3.4
- Chi-square test (tet(A), 2025 vs 2026): 19.1% → 24.0% (p = 0.046,
  nominally significant — see the note on multiple testing below)

## Why tet(A)?

- **Biologically relevant:** `tet(A)` is a tetracycline resistance gene
  (a tetracycline efflux pump). Tetracyclines are widely used antibiotics
  in food-animal production, so changes in `tet(A)` prevalence over time
  are a meaningful surveillance question.
- **Statistically testable:** `tet(A)` is present in ~19% of 2025 isolates
  and ~24% of 2026 isolates — common enough to count, rare enough to change.
- **Genes like `mdsA` were skipped on purpose:** `mdsA` is carried by
  ~100% of isolates in every year, so there is no variation for a
  chi-square test to detect. A gene with no variation produces no
  informative answer, regardless of sample size.

## Plots

![Top 10 COMPLETE AMR genes](top_amr_genes.png)

![Isolates per year](isolates_per_year.png)

![tet(A) prevalence per year](tetA_by_year.png)

## How to run

```bash
pip install -r requirements.txt
python analysis.py
```

## Bonus: chi-square comparisons

### Focused (8 genes)

Runs the 2025-vs-2026 chi-square test for eight hand-picked AMR genes:

```bash
python gene_chi2_comparison.py
```

### All genes (with Bonferroni correction)

Runs the same test for **all 75** COMPLETE AMR genes and applies the
Bonferroni correction (0.05 / 75 = 0.000667):

```bash
python gene_chi2_all.py
```

Result: **no gene is significant after Bonferroni correction.** Five genes
are nominally significant at p < 0.05 (`tet(A)`, `sul1`, `aadA1`,
`aac(3)-IVa`, `aph(4)-Ia`).

## Notes

- The dataset contains no clinical isolates — the clinical filter correctly
  returns 0 and the script explains this in its output.
- Only AMR genes marked `=COMPLETE` are counted (PARTIAL / POINT / etc. are ignored).
- **Multiple testing:** chi-square p-values are not corrected for multiple
  comparisons by default. Across all 75 genes, the Bonferroni threshold is
  0.05/75 = 0.000667 and **no gene survives**; five are nominally significant
  (`tet(A)`, `sul1`, `aadA1`, `aac(3)-IVa`, `aph(4)-Ia`). A focused set of
  8 genes (threshold 0.00625) leaves `aadA1` significant.
  Reproduce with `gene_chi2_all.py` / `gene_chi2_comparison.py`.
