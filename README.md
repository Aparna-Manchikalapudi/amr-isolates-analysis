# NCBI AMR Isolates Analysis

A beginner-friendly Python (pandas) analysis of bacterial isolate metadata
downloaded from the NCBI Pathogen Detection database.

## Files

- `analysis.py` — the analysis script (top-to-bottom, beginner-level, commented)
- `isolates.csv` — the raw dataset (1,315 Salmonella isolates with AMR genotypes)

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

## How to run

```bash
pip install pandas
python analysis.py
```

## Sample results

- Top COMPLETE AMR genes: `mdsA` (1313), `mdsB` (1294), `tet(A)` (268), ...
- Years present: 2024 (31), 2025 (843), 2026 (441)
- All isolates are from Texas, USA (`USA:TX`)

## Notes

- The dataset contains no clinical isolates — the clinical filter correctly
  returns 0 and the script explains this in its output.
- Only AMR genes marked `=COMPLETE` are counted (PARTIAL / POINT / etc. are ignored).
