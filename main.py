import os
import pandas as pd
import numpy as np
from scipy.stats import chi2_contingency
from statsmodels.stats.multitest import multipletests

# ======================
# CONFIG
# ======================
data_folder = "/Users/brookewangenheim/Desktop/ADNI/ADNIGO2_GWAS"
phenotype_file = "/Users/brookewangenheim/Desktop/ADNI/phenotype.txt"
output_file = "chi_square_results.csv"

# ======================
# LOAD PHENOTYPES
# ======================
diseased_samples = set(
    pd.read_csv(phenotype_file, header=None)[0].values
)

def get_phenotype(sample_id):
    return "Disease" if sample_id in diseased_samples else "Normal"

# ======================
# INIT COUNTS
# ======================
counts = {}  # snp -> genotype -> phenotype

# ======================
# PROCESS FILES (FAST PART)
# ======================
files = [f for f in os.listdir(data_folder) if f.endswith(".csv")]
total_files = len(files)

for i, file in enumerate(files):
    filepath = os.path.join(data_folder, file)

    df = pd.read_csv(
        filepath,
        usecols=["Sample ID", "SNP Name", "Allele1 - AB", "Allele2 - AB"]
    )

    sample_id = df["Sample ID"].iloc[0]
    phenotype = get_phenotype(sample_id)

    # Vectorized genotype creation (FAST)
    alleles = df[["Allele1 - AB", "Allele2 - AB"]].values
    genotypes = np.array([
        "".join(sorted(x)) if not pd.isna(x).any() else None
        for x in alleles
    ])

    df["Genotype"] = genotypes

    # Aggregate counts
    for snp, genotype in zip(df["SNP Name"], df["Genotype"]):

        if genotype not in ["AA", "AB", "BB"]:
            continue

        if snp not in counts:
            counts[snp] = {
                "AA": {"Disease": 0, "Normal": 0},
                "AB": {"Disease": 0, "Normal": 0},
                "BB": {"Disease": 0, "Normal": 0},
            }

        counts[snp][genotype][phenotype] += 1

    if i % 10 == 0:
        print(f"Processed {i}/{total_files} files ({i/total_files:.1%})")

# ======================
# CHI-SQUARE (FAST)
# ======================
results = []

for snp, gdict in counts.items():

    table = np.array([
        [gdict["AA"]["Disease"], gdict["AA"]["Normal"]],
        [gdict["AB"]["Disease"], gdict["AB"]["Normal"]],
        [gdict["BB"]["Disease"], gdict["BB"]["Normal"]],
    ])

    if table.sum() == 0:
        continue

    try:
        chi2, p, dof, expected = chi2_contingency(table)
    except:
        continue

    results.append([snp, chi2, p])

# ======================
# SAVE
# ======================
results_df = pd.DataFrame(results, columns=["SNP", "Chi2", "p_value"])
results_df.sort_values("p_value").to_csv(output_file, index=False)

print("Done.")