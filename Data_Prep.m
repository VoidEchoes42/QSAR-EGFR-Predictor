% Data_Prep.m
% This script fetches a real ChEMBL EGFR bioactivity dataset, computes 200+
% RDKit chemical descriptors via Python, and prepares a cleaned matrix in MATLAB.

clear; clc;
disp('=======================================');
disp('   QSAR Predictor: Data Preparation    ');
disp('=======================================');

% Define file paths
input_csv = 'egfr_dataset.csv';
output_csv = 'features.csv';

if isfile(fullfile('.venv', 'Scripts', 'python.exe'))
    python_exe = fullfile('.venv', 'Scripts', 'python.exe');
else
    python_exe = 'python';
end

% 1. Check if dataset exists, if not run fetch_chembl_dataset.py
if ~isfile(input_csv)
    disp('EGFR bioactivity dataset not found locally.');
    disp('Fetching real dataset from ChEMBL API...');
    fetch_cmd = sprintf('"%s" fetch_chembl_dataset.py', python_exe);
    [status, cmdout] = system(fetch_cmd);
    if status ~= 0
        error('Failed to fetch dataset from ChEMBL:\n%s', cmdout);
    end
    disp(cmdout);
end

% 2. Extract 200+ RDKit descriptors using calculate_features.py
python_script = 'calculate_features.py';
disp('Calling Python/RDKit to extract 200+ chemical features...');
command = sprintf('"%s" %s %s %s', python_exe, python_script, input_csv, output_csv);

[status, cmdout] = system(command);
if status ~= 0
    error('Python feature extraction failed with error:\n%s', cmdout);
else
    disp('Feature extraction complete!');
    disp(cmdout);
end

% 3. Load calculated features into MATLAB
disp('Loading feature dataset into MATLAB...');
qsar_data = readtable(output_csv);

fprintf('Raw dataset dimensions: %d molecules x %d columns\n', size(qsar_data, 1), size(qsar_data, 2));

% 4. Separate metadata / target from descriptor features
metadata_cols = {'Molecule_ID', 'SMILES', 'IC50_nM', 'pIC50'};
existing_meta = intersect(qsar_data.Properties.VariableNames, metadata_cols);

% Target variable (pIC50)
if ismember('pIC50', qsar_data.Properties.VariableNames)
    target = qsar_data.pIC50;
else
    error('Target variable pIC50 not found in table.');
end

% Feature columns: all columns except metadata
feature_names = setdiff(qsar_data.Properties.VariableNames, metadata_cols, 'stable');
X_table = qsar_data(:, feature_names);

% Convert table features to numeric matrix for filtering
X_mat = table2array(X_table);

% 5. Data Cleaning: Remove zero-variance (constant) features and NaN/Inf columns
disp('Cleaning feature matrix...');
nan_cols = any(isnan(X_mat) | isinf(X_mat), 1);
var_cols = std(X_mat, 0, 1, 'omitnan') == 0;

invalid_cols = nan_cols | var_cols;
clean_feature_names = feature_names(~invalid_cols);
X_clean_table = X_table(:, clean_feature_names);

fprintf('Filtered out %d uninformative/NaN features.\n', sum(invalid_cols));
fprintf('Final Cleaned Feature Matrix: %d molecules x %d features\n', size(X_clean_table, 1), size(X_clean_table, 2));
fprintf('Target (pIC50) range: [%.2f to %.2f]\n', min(target), max(target));

% Display preview of first 5 compounds and first 5 features
disp('Dataset Preview (First 5 drugs, first 5 descriptors):');
disp(X_clean_table(1:min(5, height(X_clean_table)), 1:min(5, width(X_clean_table))));

disp('=======================================');
disp('Data Preparation Complete! Ready for Train_QSAR.m.');
disp('=======================================');
