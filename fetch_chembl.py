"""v2 Step 1: download approved small-molecule drugs from ChEMBL with ATC codes.

ATC (Anatomical Therapeutic Chemical) is the WHO drug classification.
The first letter of an ATC code is the main therapeutic group
(e.g. N = Nervous system, C = Cardiovascular, J = Anti-infectives).

Output: data/chembl_approved.csv
"""
import os

import pandas as pd
from chembl_webresource_client.new_client import new_client

ATC_LEVEL1 = {
    "A": "Alimentary tract & metabolism",
    "B": "Blood",
    "C": "Cardiovascular",
    "D": "Dermatological",
    "G": "Genito-urinary & sex hormones",
    "H": "Systemic hormones",
    "J": "Anti-infectives (systemic)",
    "L": "Antineoplastic & immunomodulating",
    "M": "Musculo-skeletal",
    "N": "Nervous system",
    "P": "Antiparasitic",
    "R": "Respiratory",
    "S": "Sensory organs",
    "V": "Various",
}


def main():
    os.makedirs("data", exist_ok=True)
    molecule = new_client.molecule

    # max_phase=4 means approved drugs
    results = molecule.filter(max_phase=4).only([
        "molecule_chembl_id",
        "pref_name",
        "molecule_type",
        "molecule_structures",
        "atc_classifications",
    ])

    rows = []
    for i, m in enumerate(results):
        if i % 500 == 0:
            print(f"Checked {i} molecules so far...")

        if m.get("molecule_type") != "Small molecule":
            continue  # skip antibodies, proteins, etc.

        structures = m.get("molecule_structures") or {}
        smiles = structures.get("canonical_smiles")
        atc_codes = m.get("atc_classifications") or []
        if not smiles or not atc_codes:
            continue

        main_code = atc_codes[0]          # use the first ATC code as the main one
        group = main_code[0]
        if group not in ATC_LEVEL1:
            continue

        rows.append({
            "chembl_id": m["molecule_chembl_id"],
            "name": m.get("pref_name") or m["molecule_chembl_id"],
            "smiles": smiles,
            "atc_codes": ";".join(atc_codes),
            "atc_main": main_code,
            "atc_group": group,
            "drug_class": ATC_LEVEL1[group],
        })

    df = pd.DataFrame(rows)
    df.to_csv("data/chembl_approved.csv", index=False)
    print(f"Saved {len(df)} approved small molecules to data/chembl_approved.csv")
    print(df["drug_class"].value_counts())


if __name__ == "__main__":
    main()
