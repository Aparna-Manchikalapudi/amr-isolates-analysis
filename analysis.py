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
