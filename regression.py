import pandas as pd

# Load FDR results
df = pd.read_csv("chi_square_results_with_fdr.csv")

# Sort by adjusted p-value
df = df.sort_values("p_adj")

# Extract top 10 SNP names
top_snps = df["SNP"].head(10).tolist()

print("Top 10 SNPs:")
print(top_snps)

import os
import numpy as np

data_folder = "/Users/brookewangenheim/Desktop/ADNI/ADNIGO2_GWAS"
phenotype_file = "/Users/brookewangenheim/Desktop/ADNI/phenotype.txt"

# Load phenotype
diseased_samples = set(pd.read_csv(phenotype_file, header=None)[0].values)

def get_phenotype(sample_id):
    return 1 if sample_id in diseased_samples else 0  # 1 = disease

rows = []

files = [f for f in os.listdir(data_folder) if f.endswith(".csv")]

for file in files:
    filepath = os.path.join(data_folder, file)
    df = pd.read_csv(filepath, usecols=["Sample ID", "SNP Name", "Allele1 - AB", "Allele2 - AB"])
    
    sample_id = df["Sample ID"].iloc[0]
    phenotype = get_phenotype(sample_id)
    
    sample_data = {"Sample_ID": sample_id, "Disease": phenotype}
    
    # Filter to top SNPs only
    df = df[df["SNP Name"].isin(top_snps)]
    
    for _, row in df.iterrows():
        a1, a2 = row["Allele1 - AB"], row["Allele2 - AB"]
        
        if pd.isna(a1) or pd.isna(a2):
            continue
        
        genotype = "".join(sorted([a1, a2]))
        
        # Encode additively: AA=0, AB=1, BB=2
        if genotype == "AA":
            encoded = 0
        elif genotype == "AB":
            encoded = 1
        elif genotype == "BB":
            encoded = 2
        else:
            continue
        
        sample_data[row["SNP Name"]] = encoded
    
    rows.append(sample_data)

analysis_df = pd.DataFrame(rows)

print("Regression dataframe shape:", analysis_df.shape)

import statsmodels.api as sm

results = []

for snp in top_snps:
    
    if snp not in analysis_df.columns:
        continue
    
    X = analysis_df[[snp]].dropna()
    y = analysis_df.loc[X.index, "Disease"]
    
    X = sm.add_constant(X)
    
    model = sm.Logit(y, X).fit(disp=False)
    
    coef = model.params[snp]
    pval = model.pvalues[snp]
    odds_ratio = np.exp(coef)
    
    results.append({
        "SNP": snp,
        "Odds_Ratio": odds_ratio,
        "p_value": pval
    })

logit_results = pd.DataFrame(results).sort_values("p_value")

print(logit_results)