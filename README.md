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
- `gene_chi2_comparison.py` — bonus: chi-square test (2025 vs 2026) for the top 10 AMR genes with Bonferroni correction
- `top_amr_genes.png` — plot: top 10 COMPLETE AMR genes
- `isolates_per_year.png` — plot: isolates per year
- `amr_genes_by_year.png` — plot: tet(A), sul1, aadA1 prevalence per year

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
   - percentage of isolates carrying `tet(A)`, `sul1`, `aadA1` per year
10. Runs chi-square tests comparing `tet(A)`, `sul1`, and `aadA1`
    prevalence between 2025 and 2026 (2024 has too few isolates to include)

## Key findings

- Top COMPLETE AMR genes: `mdsA` (1313), `mdsB` (1294), `tet(A)` (268),
  `aph(3'')-Ib` (169), `aph(6)-Id` (161), `sul1` (138), `floR` (138),
  `aadA1` (129), `sul2` (96), `tet(B)` (82)
- Years present: 2024 (31), 2025 (843), 2026 (441)
- All isolates are from Texas, USA (`USA:TX`)
- Average COMPLETE genes per isolate: ~3.4
- Chi-square test (2025 vs 2026, top 10 genes): `tet(A)` (19.1% → 24.0%),
  `sul1` (9.4% → 13.2%) and `aadA1` (8.3% → 13.4%) were nominally
  significant (p < 0.05), but **none survive** the Bonferroni correction
  (0.05/10 = 0.005)

## Why tet(A), sul1, and aadA1?

- **Three clinically relevant resistance classes:** `tet(A)` → tetracyclines,
  `sul1` → sulfonamides, `aadA1` → aminoglycosides (streptomycin/spectinomycin) —
  all antibiotics widely used in food-animal production.
- **Statistically testable:** each is common enough to count but rare enough
  to change (e.g. `tet(A)` rose ~19% → 24% from 2025 to 2026).
- **Ubiquitous genes like `mdsA` were skipped on purpose:** `mdsA` is carried
  by ~100% of isolates every year, so there is no variation for a chi-square
  test to detect — no variation means no informative answer.
- `tet(A)` was the pre-specified primary hypothesis; `sul1` and `aadA1` were
  added because the top-10 comparison showed they were the other two
  nominally-significant genes.

## Plots

![Top 10 COMPLETE AMR genes](top_amr_genes.png)

![Isolates per year](isolates_per_year.png)

![AMR gene prevalence per year](amr_genes_by_year.png)

## How to run

```bash
pip install -r requirements.txt
python analysis.py
```

## Bonus: chi-square comparison (top 10 genes, Bonferroni-corrected)

Runs the 2025-vs-2026 chi-square test for the **top 10 most common
COMPLETE AMR genes** and applies the Bonferroni correction
(0.05 / 10 = 0.005):

```bash
python gene_chi2_comparison.py
```

Result: **no gene is significant after Bonferroni correction.** Three genes
are nominally significant at p < 0.05 (`tet(A)`, `sul1`, `aadA1`); `aadA1`
(p = 0.0055) just misses the 0.005 threshold.

## Notes

- The dataset contains no clinical isolates — the clinical filter correctly
  returns 0 and the script explains this in its output.
- Only AMR genes marked `=COMPLETE` are counted (PARTIAL / POINT / etc. are ignored).
- **Multiple testing:** chi-square p-values are not corrected for multiple
  comparisons by default. For the top 10 genes, the Bonferroni threshold is
  0.05/10 = 0.005, and **no gene survives**; three are nominally significant
  (`tet(A)`, `sul1`, `aadA1`), with `aadA1` (p = 0.0055) narrowly missing the
  corrected threshold. Reproduce with `gene_chi2_comparison.py`.
