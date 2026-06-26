function [Result_Matrix] = Stationary_Input_Multi(File_Name, Col_Nums, First_Row, Last_Row)
% *************************************************************************
%  Compatible with No_more_NaN_multi output                               *
%  Input must must contain: Time_Hours, T_clean, Stitch_Flag              *
%  Output: [ Time | Series1 ... SeriesN | Flag1 ... FlagN ]               *
% *************************************************************************

% Load data
S = load(File_Name);

if ~isfield(S,'Time_Hours') || ~isfield(S,'T_clean') || ~isfield(S,'Stitch_Flag')
    error('Το .mat δεν είναι από No_more_NaN_multi');
end

Time_Hours  = S.Time_Hours(:);
T_clean     = S.T_clean;
Stitch_Flag = S.Stitch_Flag;

% Full matrix creation
Full_Matrix = [Time_Hours, T_clean, Stitch_Flag];

numSeries = size(T_clean,2);

% Column check
if any(Col_Nums > size(Full_Matrix,2))
    error('Κάποια από τις στήλες Col_Nums δεν υπάρχει.');
end

% Choosing rows of start and end
Working_Matrix = Full_Matrix(First_Row:Last_Row, :);

% Parameters
Window_Size_Smoothing = 365 * 24;
Window_Size_Std       = 2 * 30 * 24;

L = -1;
H = 1;

% Loop on every timeseries
for i = 1:length(Col_Nums)

    col  = Col_Nums(i);
    data = Working_Matrix(:, col);

    % Smoothing
    smoothed_series = movmean(data, Window_Size_Smoothing, 'omitnan');

    % Mixed
    Mixed_Timeseries = data - smoothed_series;

% First pass std
Std_Temp = movstd(Mixed_Timeseries, Window_Size_Std, 'omitnan');

% Outliers detection (6σ ruling)
Outlier_Mask = abs(Mixed_Timeseries) > 6 .* Std_Temp;

% Outliers removal from std calculation
Mixed_NoOutliers = Mixed_Timeseries;
Mixed_NoOutliers(Outlier_Mask) = NaN;

% Final std calculation
Std_Timeseries = movstd(Mixed_NoOutliers, Window_Size_Std, 'omitnan');

% Debug
Std_Timeseries(Std_Timeseries == 0) = NaN;

% Normalize non-outliers
Static_Timeseries = NaN(size(Mixed_Timeseries));

valid_mask = ~Outlier_Mask & ~isnan(Std_Timeseries);

Static_Timeseries(valid_mask) = Mixed_Timeseries(valid_mask) ./ Std_Timeseries(valid_mask);

% Normalization limits
Static_min = min(Static_Timeseries(valid_mask), [], 'omitnan');
Static_max = max(Static_Timeseries(valid_mask), [], 'omitnan');

Normalized_Timeseries = NaN(size(Static_Timeseries));

% Normalize valid
range_val = Static_max - Static_min;

if range_val == 0 || isnan(range_val)
    Normalized_Timeseries(valid_mask) = 0;
else
    Normalized_Timeseries(valid_mask) = L + ((Static_Timeseries(valid_mask) - Static_min) * (H - L)) ./ range_val;
end

% Clip
Normalized_Timeseries(valid_mask & Normalized_Timeseries > H) = H;
Normalized_Timeseries(valid_mask & Normalized_Timeseries < L) = L;

% Fill outliers (remove any NaNs)
Normalized_Timeseries = fillmissing(Normalized_Timeseries, 'linear');

    % Series replacing
    Working_Matrix(:, col) = Normalized_Timeseries;

end

% Reassemble
Result_Matrix = Full_Matrix;
Result_Matrix(First_Row:Last_Row, :) = Working_Matrix;

% Save file
save('Stationary_Timeseries_Multi_rows_merged_all_covariated_with_T_output.mat', 'Result_Matrix');

fprintf('Stationary μετασχηματισμός ολοκληρώθηκε για %d χρονοσειρές.\n', length(Col_Nums));

end