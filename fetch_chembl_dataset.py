import urllib.request
import json
import math
import pandas as pd
from rdkit import Chem

def fetch_egfr_bioactivity(target_chembl_id="CHEMBL203", max_records=300, output_csv="egfr_dataset.csv"):
    print(f"Fetching bioactivity data from ChEMBL for target {target_chembl_id} (EGFR)...")
    
    url = (
        f"https://www.ebi.ac.uk/chembl/api/data/activity.json?"
        f"target_chembl_id={target_chembl_id}&"
        f"standard_type=IC50&"
        f"standard_relation=%3D&"
        f"limit={max_records}"
    )
    
    req = urllib.request.Request(url, headers={'User-Agent': 'Mozilla/5.0'})
    
    try:
        with urllib.request.urlopen(req) as response:
            data = json.loads(response.read().decode('utf-8'))
    except Exception as e:
        print(f"Error fetching data from ChEMBL API: {e}")
        return False
        
    activities = data.get('activities', [])
    print(f"Retrieved {len(activities)} raw activity records from ChEMBL.")
    
    records = []
    seen_smiles = set()
    
    for act in activities:
        canonical_smiles = act.get('canonical_smiles')
        standard_value = act.get('standard_value')
        standard_units = act.get('standard_units')
        molecule_chembl_id = act.get('molecule_chembl_id')
        
        if not canonical_smiles or not standard_value or standard_units != 'nM':
            continue
            
        try:
            ic50_nm = float(standard_value)
            if ic50_nm <= 0:
                continue
        except ValueError:
            continue
            
        # Verify SMILES with RDKit
        mol = Chem.MolFromSmiles(canonical_smiles)
        if mol is None:
            continue
            
        clean_smiles = Chem.MolToSmiles(mol, canonical=True)
        if clean_smiles in seen_smiles:
            continue
        seen_smiles.add(clean_smiles)
        
        # Calculate pIC50: -log10(IC50 in M) = 9 - log10(IC50 in nM)
        pic50 = 9.0 - math.log10(ic50_nm)
        
        records.append({
            'Molecule_ID': molecule_chembl_id,
            'SMILES': clean_smiles,
            'IC50_nM': ic50_nm,
            'pIC50': round(pic50, 3)
        })
        
    df = pd.DataFrame(records)
    print(f"Successfully processed {len(df)} unique, valid chemical compounds.")
    print("Sample dataset head:")
    print(df.head())
    
    df.to_csv(output_csv, index=False)
    print(f"Dataset saved to {output_csv}")
    return True

if __name__ == "__main__":
    fetch_egfr_bioactivity()
