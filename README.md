# Drug Property Explorer

Do approved drugs from different therapeutic classes occupy different
physicochemical space? This project calculates molecular properties
(MW, logP, TPSA, H-bond donors/acceptors, rotatable bonds) for 40
approved drugs across five classes and checks them against Lipinski's
Rule of Five.

## Method
1. Drug names and classes are listed in `data/drugs.csv`.
2. `fetch_smiles.py` retrieves structures (SMILES) from the PubChem REST API.
3. `analyze_properties.py` cleans structures (removes salts) and calculates
   properties with RDKit, then produces plots.

## How to run
```bash
pip install -r requirements.txt
python fetch_smiles.py
python analyze_properties.py
```

## Results
<!-- Add 2-3 figures from figures/ and write your findings here -->

## Limitations
<!-- e.g. small sample, Lipinski rules are guidelines, classes chosen manually -->

## Data source
PubChem (https://pubchem.ncbi.nlm.nih.gov/)
