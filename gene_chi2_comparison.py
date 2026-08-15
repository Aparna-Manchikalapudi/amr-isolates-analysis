# ============================================================
# gene_chi2_comparison.py
# Chi-square test (2025 vs 2026) for several COMPLETE AMR genes.
# Beginner-friendly, same style and logic as analysis.py.
# ============================================================

import pandas as pd
from scipy.stats import chi2_contingency

# Load the data (same file and encoding as analysis.py)
df = pd.read_csv("isolates.csv", encoding="utf-8-sig")

# Make a "year" column from the "Create date" column
df["year"] = pd.to_datetime(df["Create date"], errors="coerce").dt.year

# Parse COMPLETE genes into a list per isolate (same logic as analysis.py)
gene_lists = []
for cell in df["AMR genotypes"]:
    keep = []
    for gene in cell.split(","):
        gene = gene.strip()
        if gene.endswith("=COMPLETE"):
            keep.append(gene.split("=")[0])
    gene_lists.append(keep)
df["gene_list"] = gene_lists

# Only compare 2025 vs 2026 (2024 has very few isolates)
sub = df[df["year"].isin([2025, 2026])]

# The genes we want to compare
genes = ["mdsA", "mdsB", "tet(A)", "floR", "sul1", "aadA1", "sul2", "tet(B)"]

print("=" * 70)
print("CHI-SQUARE TEST - AMR gene prevalence: 2025 vs 2026")
print("=" * 70)
print(f"{'gene':<10}{'2025 %':>8}{'2026 %':>8}{'chi2':>7}{'p-value':>11}  significant?")
print("-" * 58)

for g in genes:
    # True/False: does this isolate carry the gene?
    has_gene = sub["gene_list"].apply(lambda lst: g in lst)

    y25 = sub["year"] == 2025
    y26 = sub["year"] == 2026

    # Prevalence in each year as a percentage
    pct25 = has_gene[y25].mean() * 100
    pct26 = has_gene[y26].mean() * 100

    # 2x2 table: rows = year, columns = has_gene
    table = pd.crosstab(sub["year"], has_gene)
    chi2, p, dof, expected = chi2_contingency(table)

    sig = "YES" if p < 0.05 else "no"
    print(f"{g:<10}{pct25:>7.1f}%{pct26:>7.1f}%{chi2:>7.2f}{p:>11.4f}  {sig}")

print()
print("Note: 'significant' here means p < 0.05 (uncorrected for multiple testing).")
print("With 8 genes, the Bonferroni threshold is 0.05 / 8 = 0.00625.")
