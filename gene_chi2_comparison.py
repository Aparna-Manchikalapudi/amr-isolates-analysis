# ============================================================
# gene_chi2_comparison.py
# Chi-square test (2025 vs 2026) for the TOP 10 COMPLETE AMR
# genes, with Bonferroni correction for multiple testing.
# Beginner-friendly, same style and logic as analysis.py.
# ============================================================

import pandas as pd
from scipy.stats import chi2_contingency
from collections import Counter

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

# The top 10 most common COMPLETE genes across ALL isolates
counts = Counter(g for lst in df["gene_list"] for g in lst)
top_genes = [g for g, n in counts.most_common(10)]

n_tests = len(top_genes)
bonf = 0.05 / n_tests

print("=" * 70)
print("TOP 10 AMR GENES - CHI-SQUARE TEST (2025 vs 2026)")
print("=" * 70)
print("Genes tested (top 10 most common COMPLETE genes):")
print(top_genes)
print("Bonferroni threshold (0.05 / 10):", round(bonf, 4))
print()

# Only compare 2025 vs 2026 (2024 has very few isolates)
sub = df[df["year"].isin([2025, 2026])]

rows = []
for g in top_genes:
    # True/False: does this isolate carry the gene?
    has_gene = sub["gene_list"].apply(lambda lst: g in lst)

    # Prevalence in each year as a percentage
    pct25 = has_gene[sub["year"] == 2025].mean() * 100
    pct26 = has_gene[sub["year"] == 2026].mean() * 100

    # 2x2 table: rows = year, columns = has_gene
    table = pd.crosstab(sub["year"], has_gene)
    chi2, p, dof, expected = chi2_contingency(table)

    rows.append([g, counts[g], round(pct25, 1), round(pct26, 1), round(chi2, 2), round(p, 4)])

res = pd.DataFrame(rows, columns=["gene", "n", "2025%", "2026%", "chi2", "p"])

# Label significance: BONF = survives Bonferroni, nominal = p < 0.05 only
res["sig"] = ""
res.loc[res["p"] < 0.05, "sig"] = "nominal"
res.loc[res["p"] < bonf, "sig"] = "BONF"

print(res.to_string(index=False))
print()
print("SUMMARY")
print("------")
print("Significant at p < 0.05 (uncorrected):", int((res["p"] < 0.05).sum()))
print("Significant after Bonferroni (0.05/10 = 0.005):", int((res["p"] < bonf).sum()))
print("Bonferroni-significant genes:", res.loc[res["p"] < bonf, "gene"].tolist())
print("Nominally significant only:", res.loc[(res["p"] < 0.05) & (res["p"] >= bonf), "gene"].tolist())

