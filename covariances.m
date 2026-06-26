% *************************************************************************
% Reads excel data file and calculates the covariances/correlations       *
% Used to define the selection order of the different timeseries          *
% *************************************************************************

% Diverging gradient to distinguish negative and positive values
themeMapDiverging = [[linspace(0.00, 1, 128), linspace(1, 0.50, 128)]', [linspace(0.45, 1, 128), linspace(1, 0.00, 128)]', [linspace(0.74, 1, 128), linspace(1, 0.25, 128)]'];

customLabels = {'WS', 'WD', 'T', 'RH', 'T_{max}', 'T_{avg}', 'T_{min}', 'DP_{max}', 'DP_{avg}', 'DP_{min}', 'RH_{max}', 'RH_{avg}', 'RH_{min}', 'WS_{max}', 'WS_{avg}', 'WS_{min}', 'P_{max}', 'P_{avg}', 'P_{min}'};

% Read Excel file
filename = 'Thessaloniki_Merged_Weather_2013-2017.xlsx';
dataTable = readtable(filename);

% Extract numeric data only
% (removes non-numeric columns automatically)
numericData = dataTable(:, varfun(@isnumeric, dataTable, 'OutputFormat', 'uniform'));

% Convert table to array
X = table2array(numericData);

% Get variable names
varNames = numericData.Properties.VariableNames;

% Compute covariance matrix (omit rows with NaN)
C = cov(X, 'omitrows');

% 4. Convert covariance matrix to labeled table
covTable = array2table(C, 'VariableNames', varNames, 'RowNames', varNames);

disp('Covariance Matrix:');
disp(covTable);

% Plot covariance heatmap
figure;
h1 = heatmap(varNames, varNames, C);
h1.Colormap = themeMapDiverging;
h1.XDisplayLabels = customLabels;
h1.YDisplayLabels = customLabels;
title('Covariance Matrix Heatmap');

% Compute correlation matrix
R = corrcoef(X, 'Rows', 'complete');

% Convert correlation matrix to labeled table
corrTable = array2table(R, 'VariableNames', varNames, 'RowNames', varNames);

disp('Correlation Matrix:');
disp(corrTable);

% Plot correlation heatmap
figure;
h2 = heatmap(varNames, varNames, R);
h2.Colormap = themeMapDiverging;
h2.XDisplayLabels = customLabels;
h2.YDisplayLabels = customLabels;
h2.FontSize = 14;

% Change the title text
h2.Title = 'Correlation Matrix Heatmap - Meteorological Variables'; 

warnState = warning('off', 'MATLAB:structOnObject'); 
s2 = struct(h2);
s2.Axes.Title.FontSize = 22;                      
ylabel(s2.Colorbar, 'Correlation Coefficient', 'FontSize', 20);   
warning(warnState);                               