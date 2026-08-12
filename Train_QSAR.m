% Train_QSAR.m
% Trains a Random Forest regression ensemble on extracted chemical descriptors
% to predict drug activity (pIC50) with automated feature selection and OOB importance.

clear; clc;
disp('=======================================');
disp('   QSAR Predictor: Model Training      ');
disp('=======================================');

feature_file = 'features.csv';
if ~isfile(feature_file)
    error('Features file not found. Please run Data_Prep.m first.');
end

disp('Loading feature dataset...');
qsar_data = readtable(feature_file);

% Define non-feature metadata columns
metadata_cols = {'Molecule_ID', 'SMILES', 'IC50_nM', 'pIC50'};

% Dynamically extract target (Y) and numeric descriptor features (X)
if ~ismember('pIC50', qsar_data.Properties.VariableNames)
    error('Target column pIC50 missing from %s', feature_file);
end
Y = qsar_data.pIC50;

feature_names = setdiff(qsar_data.Properties.VariableNames, metadata_cols, 'stable');
X = qsar_data(:, feature_names);

% Clean constant or NaN features
X_mat = table2array(X);
nan_cols = any(isnan(X_mat) | isinf(X_mat), 1);
var_cols = std(X_mat, 0, 1, 'omitnan') == 0;
invalid_cols = nan_cols | var_cols;

if any(invalid_cols)
    X(:, invalid_cols) = [];
    fprintf('Removed %d uninformative/constant descriptor columns.\n', sum(invalid_cols));
end

fprintf('Training Random Forest Regression Model on %d compounds with %d chemical descriptors...\n', ...
    height(X), width(X));

% Train Random Forest ensemble
qsar_model = fitrensemble(X, Y, 'Method', 'Bag', ...
    'NumLearningCycles', 100);

disp('Model training complete!');

% Evaluate model predictions
predictions = predict(qsar_model, X);
rmse = sqrt(mean((predictions - Y).^2));
r2 = 1 - sum((Y - predictions).^2) / sum((Y - mean(Y)).^2);

fprintf('Training RMSE: %.4f\n', rmse);
fprintf('Training R^2:  %.4f\n', r2);

% Save model and feature names for novel drug prediction
feature_list = X.Properties.VariableNames;
save('qsar_model.mat', 'qsar_model', 'X', 'feature_list');
disp('Model saved successfully to qsar_model.mat');

% Visualizations: Actual vs Predicted & Top 10 Feature Importance
figure('Name', 'QSAR Model Evaluation', 'NumberTitle', 'off', 'Position', [100 100 1000 450]);

% Subplot 1: Actual vs Predicted
subplot(1, 2, 1);
scatter(Y, predictions, 40, 'filled', 'MarkerFaceColor', [0.2 0.4 0.8], 'MarkerEdgeColor', 'k');
hold on;
min_val = min([Y; predictions]);
max_val = max([Y; predictions]);
plot([min_val, max_val], [min_val, max_val], 'r--', 'LineWidth', 1.5);
xlabel('Actual pIC50');
ylabel('Predicted pIC50');
title(sprintf('QSAR Accuracy (RMSE: %.2f, R^2: %.2f)', rmse, r2));
grid on;
hold off;

% Subplot 2: Top 10 Feature Importances
subplot(1, 2, 2);
importance = oobPermutedPredictorImportance(qsar_model);
[sorted_imp, idx] = sort(importance, 'descend');
top_k = min(10, length(importance));

barh(sorted_imp(top_k:-1:1), 'FaceColor', [0.15 0.65 0.45]);
set(gca, 'YTickLabel', feature_list(idx(top_k:-1:1)), 'FontSize', 9);
xlabel('Importance Score');
title('Top 10 Important Chemical Descriptors');
grid on;

disp('Training script complete! Check the generated figure.');
