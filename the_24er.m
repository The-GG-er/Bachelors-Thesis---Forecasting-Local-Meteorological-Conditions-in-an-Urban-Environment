% *************************************************************************
%  Script to synchronize the hourly and the historic data                 *
% 1) Historic data : 24 [hr] extension                                    *
% 2) Hourly data   : No changing                                          *
% Combines the above data in a single file                                *
% *************************************************************************

% File selection
dailyFile = 'Historic temperature thessaloniki daily_Neo_Rysion.xlsx';
hourlyFile = 'Martiou_Weather_2013-2017.xlsx';
outputFile = 'Thessaloniki_Merged_Weather_2013-2017.xlsx';

% Time window selection
numDays = 1826;         
hoursPerDay = 24;
expectedHours = numDays * hoursPerDay; 

% Data reading
dailyTable = readtable(dailyFile, 'HeaderLines', 2, 'VariableNamingRule','preserve');
hourlyTable = readtable(hourlyFile, 'HeaderLines', 8, 'VariableNamingRule','preserve');

% Addition of time column
% The 2nd column of the hourly data file
timeColumn = hourlyTable(1:expectedHours, 2); 
timeColumn.Properties.VariableNames = {'Martiou_Time'}; % Naming the column

% Editing the historic data columns
dailyCols = 2:16; 
dailySelectedTable = dailyTable(1:numDays, dailyCols);
dailyMatrix = zeros(numDays, length(dailyCols));
for i = 1:length(dailyCols)
    colData = dailySelectedTable{:, i};
    if isnumeric(colData)
        dailyMatrix(:, i) = colData;
    else
        dailyMatrix(:, i) = str2double(string(colData));
    end
end
dailyExpanded = repelem(dailyMatrix, hoursPerDay, 1);

% Editing the hourly data columns
hourlyCols = 3:6; 
if height(hourlyTable) < expectedHours % Debug
    error('Το ωριαίο αρχείο έχει λιγότερες γραμμές από τις αναμενόμενες 43824.');
end
hourlySelectedTable = hourlyTable(1:expectedHours, hourlyCols);

hourlyMatrix = zeros(expectedHours, length(hourlyCols));
for i = 1:length(hourlyCols)
    colData = hourlySelectedTable{:, i};
    if isnumeric(colData)
        hourlyMatrix(:, i) = colData;
    else
        hourlyMatrix(:, i) = str2double(string(colData));
    end
end

% Combination of data
% Προετοιμασία ονομάτων για τα numeric δεδομένα
namesHourly = hourlySelectedTable.Properties.VariableNames;
namesDaily = dailySelectedTable.Properties.VariableNames;

for i = 1:length(namesHourly)
    namesHourly{i} = ['Martiou_' namesHourly{i}];
end
for i = 1:length(namesDaily)
    namesDaily{i} = ['Rysio_' namesDaily{i}];
end

% Turning the matrixes into a table
dataPart = array2table([hourlyMatrix, dailyExpanded], 'VariableNames', [namesHourly, namesDaily]);

% Column of time as first column
finalTable = [timeColumn, dataPart];

% Save table
writetable(finalTable, outputFile);

fprintf('Επιτυχία!\n');
fprintf('Δημιουργήθηκε το αρχείο: %s\n', outputFile);
fprintf('Συνολικές γραμμές: %d\n', height(finalTable));