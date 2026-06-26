function [metrics, Run_Metrics] = Calculate_Extrema_Metrics(y_true, y_pred, max_lag_hours, samples_per_hour)
% *************************************************************************
% Calculate_Extrema_Metrics function computes the following metrics:      *
%                                                                         *
% 1. Total RMSE (weighted), (0-1)                                         *
%    -> Good: As close as possible to 0                                   *
%                                                                         *
% 2. RMSE per 12 [hr] (12, 24, 36, 48), (0-1)                             *
%    -> Good: Doesn't increase dramatically over time                     *
%                                                                         *
% 3. Stability Score (0–1)                                                *
%    -> Good: As close as possible to 1                                   *
%                                                                         *
% 4. Peak / Valley detection:                                             *
%    - Recall   (0–1)      -> Good: As close as possible to 1             *
%    - F1 score (0–1)      -> Good: As close as possible to 1             *
%                                                                         *
% 5. Time Shift (real value in [hr])                                      *
%    -> Good: As close as possible to 0                                   *
%                                                                         *
% 6. Amplitude Shift (real value in [degrees Celsius])                    *
%    -> Good: As close as possible to 0                                   *
%                                                                         *
% 7. Normalized Mean Square Error (NMSE) (weighted), (0-1)                *
%    -> Good: As close as possible to 0                                   *
% *************************************************************************
if nargin < 3, max_lag_hours = 6; end
if nargin < 4, samples_per_hour = 1; end
theta = Inf; % Change this if you change the runMultiESN

% Preserve original 2D matrix representations (Rows = Horizons, Cols = Simulation Runs)
Y_true_mat = y_true;
Y_pred_mat = y_pred;

% Ensure both matrices are aligned to the minimum available dimensions
min_rows = min(size(Y_true_mat, 1), size(Y_pred_mat, 1));
min_cols = min(size(Y_true_mat, 2), size(Y_pred_mat, 2));

Y_true_mat = Y_true_mat(1:min_rows, 1:min_cols);
Y_pred_mat = Y_pred_mat(1:min_rows, 1:min_cols);

% Global Normalization Scale factor derived securely from the true dataset
DiffMinMax1 = max(Y_true_mat(:)) - min(Y_true_mat(:));
if DiffMinMax1 == 0
    DiffMinMax1 = 1;
end

%% 1. Total Global RMSE
[metrics.total_rmse, ~] = MultiESN.RMSE_weighted(Y_true_mat(:), Y_pred_mat(:), theta, DiffMinMax1);

%% 2. RMSE per 12 [hr] Blocks (Evaluated across all independent runs)
steps = 12 * samples_per_hour;

metrics.rmse_12 = calc_rmse_matrix_weighted(Y_true_mat, Y_pred_mat, 1, steps, DiffMinMax1, theta);
metrics.rmse_24 = calc_rmse_matrix_weighted(Y_true_mat, Y_pred_mat, steps+1, 2*steps, DiffMinMax1, theta);
metrics.rmse_36 = calc_rmse_matrix_weighted(Y_true_mat, Y_pred_mat, 2*steps+1, 3*steps, DiffMinMax1, theta);
metrics.rmse_48 = calc_rmse_matrix_weighted(Y_true_mat, Y_pred_mat, 3*steps+1, 4*steps, DiffMinMax1, theta);

%% 3. Stability Tracking (Processed down rows to prevent cross-sample contamination)
std_t = movstd(Y_true_mat, 5, 1); 
std_p = movstd(Y_pred_mat, 5, 1);
metrics.stability_score = max(0, 1 - mean(abs(std_t - std_p), 'all', 'omitnan') / (std(Y_true_mat(:)) + eps));

%% 4. Peaks (max) and Valleys (min) Column-by-Column Aggregator
prom = 0.15 * std(Y_true_mat(:));
maxLag = round(max_lag_hours * samples_per_hour);

% Analyze Peaks
[metrics.peak_recall, metrics.peak_f1, metrics.peak_delay_hours, metrics.peak_amp_shift, metrics.peak_NMSE] = analyze_extrema_matrix(Y_true_mat, Y_pred_mat, maxLag, samples_per_hour, DiffMinMax1, prom, false);

% Analyze Valleys
[metrics.valley_recall, metrics.valley_f1, metrics.valley_delay_hours, metrics.valley_amp_shift, metrics.valley_NMSE] = analyze_extrema_matrix(Y_true_mat, Y_pred_mat, maxLag, samples_per_hour, DiffMinMax1, prom, true);

%% 5. Compile Output Summary Matrix
Run_Metrics = NaN(8,4);
Run_Metrics(1,1:2) = [metrics.peak_f1, metrics.valley_f1];
Run_Metrics(2,:)   = [metrics.rmse_12, metrics.rmse_24, metrics.rmse_36, metrics.rmse_48];
Run_Metrics(3,1)   = metrics.stability_score;
Run_Metrics(5,1:2) = [metrics.peak_delay_hours, metrics.valley_delay_hours];
Run_Metrics(6,1:2) = [metrics.peak_amp_shift, metrics.valley_amp_shift];
Run_Metrics(7,1:2) = [metrics.peak_NMSE, metrics.valley_NMSE];
Run_Metrics(8,1:2) = [metrics.peak_recall, metrics.valley_recall];

end

%% Helper Function: Calculates continuous RMSE for specific hour blocks across ALL samples
function rmse = calc_rmse_matrix_weighted(Y_t, Y_p, s, e, scale, theta)
    if s > size(Y_t, 1), rmse = NaN; return; end
    end_row = min(e, size(Y_t, 1));
    
    % Extract the specific horizon row-range across all test columns
    sub_t = Y_t(s:end_row, :);
    sub_p = Y_p(s:end_row, :);
    
    % Flatten only the extracted sub-horizon slice for global error metric processing
    [rmse, ~] = MultiESN.RMSE_weighted(sub_t(:), sub_p(:), theta, scale);
end

%% Helper Function: Robust Column-by-Column Extrema Analyzer
function [recall, f1, avg_delay, amp_shift, NMSE] = analyze_extrema_matrix(Y_t, Y_p, maxLag, sph, scale, prom, is_valley)
    total_true_events = 0;
    total_pred_events = 0;
    
    % Accumulator arrays across all independent columns
    all_delays = [];
    all_amp_shifts = [];
    all_sq_errors = [];
    
    num_cols = size(Y_t, 2);
    
    for j = 1:num_cols
        y_t_col = Y_t(:, j);
        y_p_col = Y_p(:, j);
        
        % Extract extrema coordinates natively per column configuration
        if is_valley
            [val_t, loc_t] = findpeaks(-y_t_col, 'MinPeakProminence', prom);
            val_t = -val_t;
            [val_p, loc_p] = findpeaks(-y_p_col, 'MinPeakProminence', prom);
            val_p = -val_p;
        else
            [val_t, loc_t] = findpeaks(y_t_col, 'MinPeakProminence', prom);
            [val_p, loc_p] = findpeaks(y_p_col, 'MinPeakProminence', prom);
        end
        
        total_true_events = total_true_events + length(loc_t);
        total_pred_events = total_pred_events + length(loc_p);
        
        % Linear Assignment pairing within this isolated sample run
        if ~isempty(loc_t) && ~isempty(loc_p)
            C = abs(loc_t(:) - loc_p(:)');
            C(C > maxLag) = Inf; 
            pairs = matchpairs(C, maxLag + 1);
            num_match = size(pairs, 1);
            
            if num_match > 0
                % Accumulate localized delays
                delays = (loc_p(pairs(:, 2)) - loc_t(pairs(:, 1))) / sph;
                all_delays = [all_delays; delays(:)];
                
                % Accumulate amplitude metrics
                vt = val_t(pairs(:, 1));
                vp = val_p(pairs(:, 2));
                shifts = vp - vt;
                all_amp_shifts = [all_amp_shifts; shifts(:)];
                
                % Normalized squared error calculation
                errs = shifts / scale;
                all_sq_errors = [all_sq_errors; (errs(:)).^2];
            end
        end
    end
    
    % Calculate global detection statistics based on un-contaminated matches
    num_total_matches = length(all_delays);
    
    recall = num_total_matches / max(total_true_events, 1);
    precision = num_total_matches / max(total_pred_events, 1);
    f1 = (2 * precision * recall) / (precision + recall + eps);
    
    if num_total_matches > 0
        avg_delay = mean(all_delays, 'omitnan');
        amp_shift = mean(all_amp_shifts, 'omitnan');
        NMSE = mean(all_sq_errors, 'omitnan');
    else
        avg_delay = NaN;
        amp_shift = NaN;
        NMSE = NaN;
    end
end