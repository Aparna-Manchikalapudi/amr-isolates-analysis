# ============================================================
# gene_chi2_all.py
# Chi-square test (2025 vs 2026) for ALL COMPLETE AMR genes,
# with Bonferroni correction for multiple testing.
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

# Only compare 2025 vs 2026 (2024 has very few isolates)
sub = df[df["year"].isin([2025, 2026])]

# Every distinct COMPLETE gene in those two years, most common first
counts = Counter(g for lst in sub["gene_list"] for g in lst)
genes = [g for g, n in counts.most_common()]

n_tests = len(genes)
bonf_threshold = 0.05 / n_tests

print("=" * 70)
print("CHI-SQUARE TEST FOR ALL COMPLETE AMR GENES: 2025 vs 2026")
print("=" * 70)
print("Number of distinct genes tested:", n_tests)
print("Bonferroni threshold (0.05 / n_tests):", round(bonf_threshold, 6))
print()

rows = []
for g in genes:
    has_gene = sub["gene_list"].apply(lambda lst: g in lst)
    pct25 = has_gene[sub["year"] == 2025].mean() * 100
    pct26 = has_gene[sub["year"] == 2026].mean() * 100
    table = pd.crosstab(sub["year"], has_gene)
    chi2, p, dof, expected = chi2_contingency(table)
    # True if any expected cell count is < 5 (chi-square approximation not reliable)
    low_counts = bool((expected < 5).any())
    rows.append([g, counts[g], round(pct25, 1), round(pct26, 1), round(chi2, 2), round(p, 4), low_counts])

res = pd.DataFrame(rows, columns=["gene", "n", "2025%", "2026%", "chi2", "p", "low_counts"])

# Label significance: BONF = survives Bonferroni, nominal = p<0.05 only
res["sig"] = ""
res.loc[res["p"] < 0.05, "sig"] = "nominal"
res.loc[res["p"] < bonf_threshold, "sig"] = "BONF"

print("All genes (sorted by how common they are):")
print()
print(res[["gene", "n", "2025%", "2026%", "chi2", "p", "low_counts", "sig"]].to_string(index=False))
print()
print("SUMMARY")
print("------")
print("Significant at p < 0.05 (uncorrected):", int((res["p"] < 0.05).sum()))
print("Significant after Bonferroni correction:", int((res["p"] < bonf_threshold).sum()))
print("Bonferroni-significant genes:", res.loc[res["p"] < bonf_threshold, "gene"].tolist())
print()
print("Nominally significant only (p < 0.05 but not Bonferroni):")
print(res.loc[(res["p"] < 0.05) & (res["p"] >= bonf_threshold), "gene"].tolist())
print()
print("Genes with 'low_counts' have expected cell counts < 5, so their")
print("chi-square p-values are not reliable (usually rare genes).")
