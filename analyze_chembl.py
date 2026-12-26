"""v2 Step 2: RDKit properties for ChEMBL approved drugs, grouped by ATC class.

Input : data/chembl_approved.csv
Output: data/chembl_properties.csv, data/chembl_summary_by_class.csv,
        figures/chembl/*.png
"""
import os

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from rdkit import Chem
from rdkit.Chem import Crippen, Descriptors, Lipinski, rdMolDescriptors
from rdkit.Chem.MolStandardize import rdMolStandardize

OUT_DIR = "figures/chembl"
MIN_PER_CLASS = 30      # ignore classes with fewer drugs than this
CNS_CLASS = "Nervous system"

os.makedirs(OUT_DIR, exist_ok=True)
sns.set_theme(style="whitegrid")
chooser = rdMolStandardize.LargestFragmentChooser()


def calc_properties(mol):
    return {
        "MW": Descriptors.MolWt(mol),
        "logP": Crippen.MolLogP(mol),
        "TPSA": rdMolDescriptors.CalcTPSA(mol),
        "HBD": Lipinski.NumHDonors(mol),
        "HBA": Lipinski.NumHAcceptors(mol),
        "RotBonds": Lipinski.NumRotatableBonds(mol),
    }


def lipinski_violations(p):
    return int(p["MW"] > 500) + int(p["logP"] > 5) + int(p["HBD"] > 5) + int(p["HBA"] > 10)


def main():
    df = pd.read_csv("data/chembl_approved.csv")
    print(f"Loaded {len(df)} drugs")

    rows, seen = [], set()
    n_invalid = n_duplicate = 0
    for _, row in df.iterrows():
        mol = Chem.MolFromSmiles(row["smiles"])
        if mol is None:
            n_invalid += 1
            continue
        mol = chooser.choose(mol)            # remove salts / counter-ions
        key = Chem.MolToSmiles(mol)
        if key in seen:                      # same parent drug listed as several salts
            n_duplicate += 1
            continue
        seen.add(key)

        props = calc_properties(mol)
        props["violations"] = lipinski_violations(props)
        rows.append({**row.to_dict(), **props})

    data = pd.DataFrame(rows)
    print(f"Kept {len(data)} drugs ({n_invalid} invalid SMILES, {n_duplicate} duplicates removed)")

    # Keep only classes with enough drugs for a fair comparison
    counts = data["drug_class"].value_counts()
    keep = counts[counts >= MIN_PER_CLASS].index
    data = data[data["drug_class"].isin(keep)].copy()
    data.to_csv("data/chembl_properties.csv", index=False)

    summary = data.groupby("drug_class").agg(
        n_drugs=("name", "count"),
        median_MW=("MW", "median"),
        median_logP=("logP", "median"),
        median_TPSA=("TPSA", "median"),
        pct_breaking_rule=("violations", lambda v: (v >= 1).mean() * 100),
    ).round(1).sort_values("n_drugs", ascending=False)
    summary.to_csv("data/chembl_summary_by_class.csv")
    print(summary)

    # Figure 1: MW, logP, TPSA by ATC class (outliers hidden for readability)
    order = summary.sort_values("median_MW").index
    fig, axes = plt.subplots(1, 3, figsize=(18, 7), sharey=True)
    for ax, prop in zip(axes, ["MW", "logP", "TPSA"]):
        sns.boxplot(data=data, y="drug_class", x=prop, order=order,
                    hue="drug_class", legend=False, showfliers=False, ax=ax)
        ax.set_title(f"{prop} by ATC class")
        ax.set_ylabel("")
    plt.tight_layout()
    plt.savefig(f"{OUT_DIR}/properties_by_class.png", dpi=200)
    plt.close()

    # Figure 2: share of drugs breaking at least one Lipinski rule
    plot_df = summary.sort_values("pct_breaking_rule")
    plt.figure(figsize=(9, 6))
    plt.barh(plot_df.index, plot_df["pct_breaking_rule"])
    plt.xlabel("% of drugs breaking at least one Lipinski rule")
    plt.title("Rule of Five violations by ATC class")
    plt.tight_layout()
    plt.savefig(f"{OUT_DIR}/lipinski_by_class.png", dpi=200)
    plt.close()

    # Figure 3: do nervous system drugs have lower TPSA? (blood-brain barrier)
    data["group"] = np.where(data["drug_class"] == CNS_CLASS,
                             "Nervous system", "All other classes")
    plt.figure(figsize=(8, 5))
    sns.kdeplot(data=data, x="TPSA", hue="group", common_norm=False,
                fill=True, alpha=0.4, clip=(0, None))
    plt.axvline(90, color="grey", linestyle="--", linewidth=1)
    plt.title("TPSA: nervous system drugs vs all others (dashed line = 90 Å²)")
    plt.tight_layout()
    plt.savefig(f"{OUT_DIR}/tpsa_cns_vs_others.png", dpi=200)
    plt.close()

    # Figure 4: MW vs logP for every drug
    plt.figure(figsize=(8, 6))
    sns.scatterplot(data=data, x="MW", y="logP", hue="group", alpha=0.5, s=25)
    plt.axvline(500, color="grey", linestyle="--", linewidth=1)
    plt.axhline(5, color="grey", linestyle="--", linewidth=1)
    plt.title("Molecular weight vs logP (dashed lines = Lipinski limits)")
    plt.tight_layout()
    plt.savefig(f"{OUT_DIR}/mw_vs_logp.png", dpi=200)
    plt.close()

    # A number worth quoting in your README
    cns = data[data["group"] == "Nervous system"]["TPSA"]
    rest = data[data["group"] != "Nervous system"]["TPSA"]
    print(f"\nMedian TPSA: nervous system {cns.median():.1f} vs others {rest.median():.1f}")
    print(f"Figures saved in {OUT_DIR}/")


if __name__ == "__main__":
    main()
