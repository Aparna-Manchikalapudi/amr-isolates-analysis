# ============================================================
# analysis.py
# Beginner-level analysis of NCBI Pathogen Detection isolates
# ============================================================

# Step 1: Load the CSV file into a pandas DataFrame.
# "utf-8-sig" safely handles the byte-order mark at the start of the file.
import pandas as pd

df = pd.read_csv("isolates.csv", encoding="utf-8-sig")

# ------------------------------------------------------------
# Step 2: Show the first 5 rows, the dataset shape, and column info
# ------------------------------------------------------------
print("=" * 70)
print("FIRST 5 ROWS")
print("=" * 70)
print(df.head())
print()

print("=" * 70)
print("DATASET SHAPE (rows, columns)")
print("=" * 70)
print(df.shape)
print()

print("=" * 70)
print("COLUMN INFO")
print("=" * 70)
print(df.info())
print()

# ------------------------------------------------------------
# Step 3: Count isolates per year.
# There is no separate "collection date" or "year" column in this file.
# The only date column is "Create date" (e.g. "2024-10-08T17:59:57Z"),
# so we convert it to a datetime and pull the year out of it.
# ------------------------------------------------------------
print("=" * 70)
print("ISOLATES PER YEAR (from 'Create date')")
print("=" * 70)
df["year"] = pd.to_datetime(df["Create date"], errors="coerce").dt.year
print(df["year"].value_counts().sort_index())
print()

# ------------------------------------------------------------
# Step 4: Count isolates per state / location (top 10).
# ------------------------------------------------------------
print("=" * 70)
print("ISOLATES PER LOCATION (top 10)")
print("=" * 70)
print(df["Location"].value_counts().head(10))
print()

# ------------------------------------------------------------
# Step 5: Count the most common AMR genes (top 10).
# Each cell in "AMR genotypes" can hold several genes separated by commas,
# e.g. "aadA2=COMPLETE,aph(3'')-Ib=COMPLETE,sul1=COMPLETE".
# We split on commas so each gene is counted individually, keep ONLY the
# genes marked as COMPLETE, and drop the "=COMPLETE" part to get the name.
# ------------------------------------------------------------
print("=" * 70)
print("MOST COMMON AMR GENES - COMPLETE ONLY (top 10)")
print("=" * 70)

complete_genes = []
for cell in df["AMR genotypes"]:
    for gene in cell.split(","):
        gene = gene.strip()
        if gene.endswith("=COMPLETE"):
            complete_genes.append(gene.split("=")[0])

print(pd.Series(complete_genes).value_counts().head(10))
print()

# ------------------------------------------------------------
# Step 6: Filter to clinical isolates only.
# The "Isolation type" column holds the source type. NOTE: in this file
# every isolate is "environmental/other", so there are no clinical
# isolates and this filter returns 0 rows.
# ------------------------------------------------------------
print("=" * 70)
print("CLINICAL ISOLATES ONLY (from 'Isolation type')")
print("=" * 70)

clinical = df[df["Isolation type"].str.contains("clinical", case=False, na=False)]
print("Number of clinical isolates:", len(clinical))
print()
print("Distinct 'Isolation type' values in the whole file:")
print(df["Isolation type"].value_counts())
print()

# ------------------------------------------------------------
# Step 7: Compare AMR gene counts between clinical and non-clinical sources.
# Label each isolate as clinical or non-clinical based on "Isolation type",
# then count COMPLETE genes per group using groupby.
# (In this file there are no clinical isolates, so that group is empty.)
# ------------------------------------------------------------
print("=" * 70)
print("COMPLETE AMR GENE COUNTS - CLINICAL vs NON-CLINICAL (groupby)")
print("=" * 70)

df["source_class"] = df["Isolation type"].apply(
    lambda x: "clinical" if "clinical" in str(x).lower() else "non-clinical"
)

# Build a tidy table of (source_class, gene) pairs for COMPLETE genes only
pairs = []
for _, row in df.iterrows():
    for gene in row["AMR genotypes"].split(","):
        gene = gene.strip()
        if gene.endswith("=COMPLETE"):
            pairs.append((row["source_class"], gene.split("=")[0]))

pair_df = pd.DataFrame(pairs, columns=["source_class", "gene"])

# One column per gene, one row per source_class
comparison = pair_df.groupby(["source_class", "gene"]).size().unstack(fill_value=0)
comparison = comparison.reindex(["clinical", "non-clinical"], fill_value=0)

# Show the 10 genes that are most common overall
top_genes = comparison.T.sum(axis=1).sort_values(ascending=False).head(10).index
print(comparison[top_genes])
print()

# ------------------------------------------------------------
# BONUS: Compare COMPLETE AMR genes across the top isolation sources.
# The clinical-vs-non-clinical table above has an empty clinical group,
# so this bonus groups by the "Isolation source" column instead to give
# a real comparison (e.g. beef vs chicken vs cattle isolates).
# ------------------------------------------------------------
print("=" * 70)
print("BONUS: COMPLETE AMR GENE COUNTS BY TOP ISOLATION SOURCES")
print("=" * 70)

source_pairs = []
for _, row in df.iterrows():
    for gene in row["AMR genotypes"].split(","):
        gene = gene.strip()
        if gene.endswith("=COMPLETE"):
            source_pairs.append((row["Isolation source"], gene.split("=")[0]))

source_pair_df = pd.DataFrame(source_pairs, columns=["source", "gene"])

top_sources = df["Isolation source"].value_counts().head(5).index
subset = source_pair_df[source_pair_df["source"].isin(top_sources)]

source_comparison = subset.groupby(["source", "gene"]).size().unstack(fill_value=0)
top_genes2 = source_comparison.T.sum(axis=1).sort_values(ascending=False).head(10).index
print(source_comparison[top_genes2])
print()

print("Analysis complete.")


# ===================================================================
# NEW SECTION - plots and a chi-square test (appended)
# ===================================================================

# First, print the REAL column names from the CSV so nothing is guessed.
print("=" * 70)
print("REAL COLUMN NAMES (from the CSV)")
print("=" * 70)
print(df.columns.tolist())
print()

# -------------------------------------------------------------------
# 1. Extract the year from the date column.
#    The only date column is "Create date" (e.g. "2024-10-08T17:59:57Z").
#    (An earlier step already made a "year" column; we re-create it here
#     so this new section works even on its own.)
# -------------------------------------------------------------------
print("=" * 70)
print("1. ISOLATES PER YEAR")
print("=" * 70)
df["year"] = pd.to_datetime(df["Create date"], errors="coerce").dt.year
print(df["year"].value_counts().sort_index())
print()

# -------------------------------------------------------------------
# 2. Parse "AMR genotypes" into a list per isolate.
#    Each cell holds several "gene=SUFFIX" parts separated by commas.
#    We keep only the parts ending in "=COMPLETE", strip the suffix,
#    and store the gene names as a list in the "gene_list" column.
#    "n_genes" is the length (count) of each isolate's list.
# -------------------------------------------------------------------
print("=" * 70)
print("2. GENE LIST AND GENE COUNT PER ISOLATE")
print("=" * 70)

gene_lists = []
for cell in df["AMR genotypes"]:
    keep = []
    for gene in cell.split(","):
        gene = gene.strip()
        if gene.endswith("=COMPLETE"):
            keep.append(gene.split("=")[0])
    gene_lists.append(keep)

df["gene_list"] = gene_lists
df["n_genes"] = df["gene_list"].apply(len)

print(df[["AMR genotypes", "gene_list", "n_genes"]].head())
print()
print("Average COMPLETE genes per isolate:", round(df["n_genes"].mean(), 2))
print()

# -------------------------------------------------------------------
# 3. Make three plots and save each one as a PNG file.
#    We use matplotlib with the "Agg" backend so no window is needed.
# -------------------------------------------------------------------
import matplotlib
matplotlib.use("Agg")   # "Agg" lets us save images without a screen
import matplotlib.pyplot as plt

# (a) Top 10 COMPLETE genes across all isolates -> horizontal bar chart
all_genes = [g for genes in df["gene_list"] for g in genes]
top10 = pd.Series(all_genes).value_counts().head(10)

plt.figure(figsize=(8, 5))
top10.sort_values().plot(kind="barh", color="steelblue")
plt.xlabel("Number of isolates")
plt.title("Top 10 COMPLETE AMR genes (all isolates)")
plt.tight_layout()
plt.savefig("top_amr_genes.png", dpi=150)
plt.close()
print("Saved top_amr_genes.png")
print()

# (b) Isolates per year -> vertical bar chart
year_counts = df["year"].value_counts().sort_index()

plt.figure(figsize=(6, 4))
year_counts.plot(kind="bar", color="seagreen")
plt.xlabel("Year")
plt.ylabel("Number of isolates")
plt.title("Isolates per year")
plt.xticks(rotation=0)
plt.tight_layout()
plt.savefig("isolates_per_year.png", dpi=150)
plt.close()
print("Saved isolates_per_year.png")
print()

# (c) Percentage of isolates carrying the three nominally-significant
#     genes (tet(A), sul1, aadA1) per year, as a grouped bar chart.
#     First make a True/False column for each gene.
df["has_tetA"] = df["gene_list"].apply(lambda genes: "tet(A)" in genes)
df["has_sul1"] = df["gene_list"].apply(lambda genes: "sul1" in genes)
df["has_aadA1"] = df["gene_list"].apply(lambda genes: "aadA1" in genes)

gene_pct = pd.DataFrame({
    "tet(A)": df.groupby("year")["has_tetA"].mean() * 100,
    "sul1": df.groupby("year")["has_sul1"].mean() * 100,
    "aadA1": df.groupby("year")["has_aadA1"].mean() * 100,
})

print("Percentage of isolates carrying each gene per year:")
print(gene_pct.round(1))
print()

gene_pct.plot(kind="bar", figsize=(7, 5))
plt.xlabel("Year")
plt.ylabel("Percentage of isolates carrying the gene")
plt.title("AMR gene prevalence per year (COMPLETE)")
plt.xticks(rotation=0)
plt.tight_layout()
plt.savefig("amr_genes_by_year.png", dpi=150)
plt.close()
print("Saved amr_genes_by_year.png")
print()

# -------------------------------------------------------------------
# 4. Chi-square tests: does prevalence differ between 2025 and 2026
#    for the three nominally-significant genes (tet(A), sul1, aadA1)?
#    (2024 is excluded because it has very few isolates.)
# -------------------------------------------------------------------
print("=" * 70)
print("4. CHI-SQUARE TESTS - prevalence 2025 vs 2026 (tet(A), sul1, aadA1)")
print("=" * 70)

from scipy.stats import chi2_contingency

# Keep only the 2025 and 2026 isolates
sub = df[df["year"].isin([2025, 2026])]

# Run the same 2x2 chi-square test for each of the three genes
for gene_name, col in [("tet(A)", "has_tetA"), ("sul1", "has_sul1"), ("aadA1", "has_aadA1")]:
    table = pd.crosstab(sub["year"], sub[col])
    chi2, p, dof, expected = chi2_contingency(table)
    print(f"{gene_name}: chi2 = {round(chi2, 3)}, p = {round(p, 4)}, dof = {dof}")
    if p < 0.05:
        print(f"  Conclusion: SIGNIFICANT - {gene_name} prevalence differs between 2025 and 2026 (p < 0.05).")
    else:
        print(f"  Conclusion: NOT significant - {gene_name} prevalence does not differ (p >= 0.05).")
    print()

