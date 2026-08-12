% Predict_New_Drug.m
% Evaluates a novel candidate SMILES string, computes 200+ RDKit chemical descriptors,
% and predicts binding affinity (pIC50) using the trained QSAR model.

clear; clc;
disp('=======================================');
disp('   QSAR Predictor: Test New Drug       ');
disp('=======================================');

% 1. Define a novel candidate SMILES string (e.g. Gefitinib analogue for EGFR)
new_smiles = 'COC1=C(C=C2C(=C1)C(=NC=N2)NC3=CC(=C(C=C3)F)Cl)OCCCN4CCOCC4'; 
fprintf('Testing novel candidate drug SMILES: %s\n', new_smiles);

% 2. Create temporary CSV files for Python processing
temp_input = 'temp_new_drug.csv';
temp_output = 'temp_new_features.csv';

fid = fopen(temp_input, 'w');
fprintf(fid, 'Molecule_ID,SMILES,pIC50\n');
fprintf(fid, 'Novel_Drug,%s,0\n', new_smiles);
fclose(fid);

% 3. Extract 200+ chemical features using calculate_features.py
disp('Extracting 200+ chemical properties via RDKit...');
if isfile(fullfile('.venv', 'Scripts', 'python.exe'))
    python_exe = fullfile('.venv', 'Scripts', 'python.exe');
else
    python_exe = 'python';
end
python_script = 'calculate_features.py';
command = sprintf('"%s" %s %s %s', python_exe, python_script, temp_input, temp_output);

[status, cmdout] = system(command);
if status ~= 0
    error('Feature extraction failed:\n%s', cmdout);
end

% 4. Load trained model & feature list
disp('Loading trained QSAR model...');
if ~isfile('qsar_model.mat')
    error('Model file qsar_model.mat not found. Please run Train_QSAR.m first.');
end
load('qsar_model.mat', 'qsar_model', 'feature_list');

% Load extracted features and align to trained feature_list
new_data = readtable(temp_output);
matched_cols = ismember(feature_list, new_data.Properties.VariableNames);

if ~all(matched_cols)
    warning('Some trained features are missing in novel molecule output. Filling missing with zeros.');
end

% Extract exact feature columns used during model training
new_features = table();
for i = 1:length(feature_list)
    col = feature_list{i};
    if ismember(col, new_data.Properties.VariableNames)
        new_features.(col) = new_data.(col);
    else
        new_features.(col) = 0;
    end
end

% 5. Predict Binding Affinity (pIC50)
predicted_pIC50 = predict(qsar_model, new_features);
predicted_ic50_nm = 10^(9 - predicted_pIC50);

fprintf('\n===================================================\n');
fprintf('  PREDICTED DRUG BINDING AFFINITY (pIC50): %.2f\n', predicted_pIC50);
fprintf('  ESTIMATED IC50: %.2f nM\n', predicted_ic50_nm);
fprintf('===================================================\n\n');

% Clean temporary files
delete(temp_input);
delete(temp_output);

% 6. Visualization: Feature Profile & Importance
disp('Plotting feature importance and drug profile...');
figure('Name', 'Novel Drug Prediction Analysis', 'NumberTitle', 'off', 'Position', [150 150 900 400]);

importance = oobPermutedPredictorImportance(qsar_model);
[sorted_imp, idx] = sort(importance, 'descend');
top_k = min(10, length(importance));
top_feature_names = feature_list(idx(top_k:-1:1));
top_values = table2array(new_features(1, top_feature_names));

barh(top_values, 'FaceColor', [0.8 0.4 0.2]);
set(gca, 'YTickLabel', top_feature_names, 'FontSize', 9);
xlabel('Descriptor Value in Novel Molecule');
title(sprintf('Key Descriptor Profile (Predicted pIC50: %.2f / IC50: %.1f nM)', predicted_pIC50, predicted_ic50_nm));
grid on;

disp('Prediction script complete!');
