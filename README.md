# QSAR EGFR Predictor

A hybrid Computational Drug Discovery pipeline combining Python (RDKit) and MATLAB (Machine Learning) to predict the binding affinity ($pIC_{50}$) of novel small molecules against the Epidermal Growth Factor Receptor (EGFR) kinase.

## 🚀 Features & Architecture

This project uses a Ligand-Based Drug Design (LBDD) approach via Quantitative Structure-Activity Relationship (QSAR) modeling.
- **Python / RDKit Pipeline**: Fetches real bioactivity datasets from the ChEMBL API and extracts 217 2D molecular chemical descriptors per compound.
- **MATLAB ML Pipeline**: Automatically handles missing data, extracts feature matrices, trains a Random Forest Regression Ensemble, and evaluates performance ($R^2$, RMSE, Out-Of-Bag Predictor Importance).
- **Inference Engine**: Evaluates novel candidate SMILES strings and predicts their binding affinity ($pIC_{50}$ / $IC_{50}$ in nM).

## 🛠️ Project Evolution & Roadmap

- [x] **Phase 1: Proof of Concept** - Established the Python-MATLAB bridge with a tiny 10-compound mock dataset and 5 basic descriptors.
- [x] **Phase 2: Real Bioactivity Data & High-Dimensional Features** - Integrated the ChEMBL REST API to fetch real EGFR experimental data (`CHEMBL203`). Upgraded Python extraction to calculate 208+ chemical descriptors. Added model performance metrics ($R^2$ ~0.96) and feature importance visualization.
- [ ] **Phase 3: Structure-Based Docking (Upcoming)** - Integrate deep learning 3D molecular docking (GNINA / AutoDock Vina) to combine our 2D QSAR predictions with 3D structural protein-ligand binding affinities.

## ⚙️ How to Run

1. **Setup Python Environment**
   This project uses `uv` or Conda for fast virtual environments.
   ```bash
   uv venv .venv --python 3.12
   uv pip install pandas rdkit requests
   ```
2. **Run Pipeline in MATLAB**
   - Open MATLAB and set the Current Folder to this repository.
   - Run `Data_Prep.m` to fetch data and extract features.
   - Run `Train_QSAR.m` to build the model and visualize accuracy.
   - Run `Predict_New_Drug.m` to test novel SMILES candidates!
