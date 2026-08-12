import sys
import pandas as pd
from rdkit import Chem
from rdkit.Chem import Descriptors
from rdkit.Chem import AllChem

def calculate_features(input_csv, output_csv, include_fingerprints=False):
    print(f"Loading dataset from {input_csv}...")
    df = pd.read_csv(input_csv)
    
    if 'SMILES' not in df.columns:
        raise ValueError("Input CSV must contain a 'SMILES' column.")
        
    print("Extracting 200+ RDKit 2D chemical descriptors...")
    descriptor_names = [desc[0] for desc in Descriptors._descList]
    
    feature_rows = []
    
    for idx, smiles in enumerate(df['SMILES']):
        mol = Chem.MolFromSmiles(str(smiles))
        if mol is not None:
            # Calculate all 208+ RDKit descriptors as a dictionary
            desc_dict = Descriptors.CalcMolDescriptors(mol)
            
            if include_fingerprints:
                # 1024-bit Morgan Fingerprint (ECFP4)
                fp = AllChem.GetMorganFingerprintAsBitVect(mol, radius=2, nBits=1024)
                fp_dict = {f"FP_{i}": int(b) for i, b in enumerate(fp)}
                desc_dict.update(fp_dict)
                
            feature_rows.append(desc_dict)
        else:
            # Fallback for invalid SMILES: fill with zeros
            fallback = {name: 0.0 for name in descriptor_names}
            feature_rows.append(fallback)
            
    features_df = pd.DataFrame(feature_rows)
    
    # Clean up column names to avoid special characters that MATLAB table header import might dislike
    features_df.columns = [col.replace('-', '_').replace('+', '_').replace('/', '_') for col in features_df.columns]
    
    # Merge original metadata (Molecule_ID, SMILES, pIC50, etc.) with calculated features
    result_df = pd.concat([df.reset_index(drop=True), features_df.reset_index(drop=True)], axis=1)
    
    print(f"Total features extracted per molecule: {features_df.shape[1]}")
    print(f"Saving expanded feature dataset to {output_csv}...")
    result_df.to_csv(output_csv, index=False)
    print("Feature extraction complete!")

if __name__ == "__main__":
    if len(sys.argv) < 3:
        print("Usage: python calculate_features.py <input.csv> <output.csv> [--fp]")
        sys.exit(1)
        
    input_file = sys.argv[1]
    output_file = sys.argv[2]
    use_fp = "--fp" in sys.argv
    
    calculate_features(input_file, output_file, include_fingerprints=use_fp)
