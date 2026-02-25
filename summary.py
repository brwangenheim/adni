import pandas as pd
import numpy as np
from statsmodels.stats.multitest import multipletests

# ======================
# LOAD RESULTS
# ======================
input_file = "chi_square_results.csv"

df = pd.read_csv(input_file)

# ======================
# FDR CORRECTION
# ======================
# Benjamini-Hochberg
df["p_adj"] = multipletests(df["p_value"], method="fdr_bh")[1]

# ======================
# SORT RESULTS
# ======================
df = df.sort_values("p_adj")

# ======================
# BASIC STATS
# ======================
total_snps = len(df)

sig_005 = (df["p_adj"] < 0.05).sum()
sig_01 = (df["p_adj"] < 0.1).sum()
sig_p_005 = (df["p_value"] < 0.05).sum()

print("Total SNPs:", total_snps)
print("Significant (FDR < 0.05):", sig_005)
print("Significant (FDR < 0.1):", sig_01)
print("Significant (p < 0.05):", sig_p_005)

# ======================
# TOP SNPs
# ======================
print("\nTop 10 SNPs (by FDR):")
print(df.head(10))

# ======================
# ADD -LOG10 P FOR PLOTTING
# ======================
df["minus_log10_p"] = -np.log10(df["p_value"])

# ======================
# SAVE FULL RESULTS
# ======================
df.to_csv("chi_square_results_with_fdr.csv", index=False)

# ======================
# SAVE ONLY SIGNIFICANT SNPs
# ======================

df[df["p_value"] < 0.05].to_csv("significant_snps_p_0.05.csv", index=False)

df[df["p_adj"] < 0.05].to_csv("significant_snps_fdr_0.05.csv", index=False)
df[df["p_adj"] < 0.1].to_csv("significant_snps_fdr_0.1.csv", index=False)

print("\nFiles saved:")
print("- chi_square_results_with_fdr.csv")
print("- significant_snps_fdr_0.05.csv")
print("- significant_snps_fdr_0.1.csv")
print("- significant_snps_p_0.05.csv")