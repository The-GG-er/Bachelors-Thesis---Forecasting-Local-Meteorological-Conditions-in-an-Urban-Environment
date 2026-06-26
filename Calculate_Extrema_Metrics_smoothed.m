function [metrics, Run_Metrics] = Calculate_Extrema_Metrics_smoothed(y_true, y_pred, max_lag_hours, samples_per_hour)
% *************************************************************************
% Calculate_Extrema_Metrics function for smoothed/denoised data           *
% Takes in mind the shape of the prediction and the target timeseries     *
% Gets rid of jittery effect of prediction on the metrics (average axis)  *
%                                                                         *
% Calculates the following metrics directly from 2D structures:           *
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
% 4. Peak / Valley detection                                              *
%    - Recall   (0–1)   : Good as close as possible to 1                  *
%    - F1 score (0–1)   : Good as close as possible to 1                  *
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
theta = Inf; 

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

%% 2. RMSE per 12 [hr] Blocks (Natively evaluated across independent horizons)
steps = 12 * samples_per_hour;

metrics.rmse_12 = calc_rmse_matrix_weighted(Y_true_mat, Y_pred_mat, 1, steps, DiffMinMax1, theta);
metrics.rmse_24 = calc_rmse_matrix_weighted(Y_true_mat, Y_pred_mat, steps+1, 2*steps, DiffMinMax1, theta);
metrics.rmse_36 = calc_rmse_matrix_weighted(Y_true_mat, Y_pred_mat, 2*steps+1, 3*steps, DiffMinMax1, theta);
metrics.rmse_48 = calc_rmse_matrix_weighted(Y_true_mat, Y_pred_mat, 3*steps+1, 4*steps, DiffMinMax1, theta);

%% 3. Stability Tracking (Processed down rows/horizons to prevent cross-sample contamination)
std_t = movstd(Y_true_mat, 5, 1); 
std_p = movstd(Y_pred_mat, 5, 1);
metrics.stability_score = max(0, 1 - mean(abs(std_t - std_p), 'all', 'omitnan') / (std(Y_true_mat(:)) + eps));

%% 4. Axis-Based Peak and Valley Detection (Column-by-Column Aggregation)
prom = 0.1 * std(Y_true_mat(:));
window = round(max_lag_hours * samples_per_hour);

% Analyze Peaks
[metrics.peak_delay_hours, metrics.peak_amp_shift, metrics.peak_NMSE, metrics.peak_recall, metrics.peak_f1] = analyze_axis_regions_matrix(Y_true_mat, Y_pred_mat, window, samples_per_hour, DiffMinMax1, prom, false);

% Analyze Valleys
[metrics.valley_delay_hours, metrics.valley_amp_shift, metrics.valley_NMSE, metrics.valley_recall, metrics.valley_f1] = analyze_axis_regions_matrix(Y_true_mat, Y_pred_mat, window, samples_per_hour, DiffMinMax1, prom, true);

%% 5. Compile Summary Output Matrix
Run_Metrics = NaN(8,4);
Run_Metrics(1,1:2) = [metrics.peak_f1, metrics.valley_f1];
Run_Metrics(2,:)   = [metrics.rmse_12, metrics.rmse_24, metrics.rmse_36, metrics.rmse_48];
Run_Metrics(3,1)   = metrics.stability_score;
Run_Metrics(5,1:2) = [metrics.peak_delay_hours, metrics.valley_delay_hours];
Run_Metrics(6,1:2) = [metrics.peak_amp_shift, metrics.valley_amp_shift];
Run_Metrics(7,1:2) = [metrics.peak_NMSE, metrics.valley_NMSE];
Run_Metrics(8,1:2) = [metrics.peak_recall, metrics.valley_recall];

end

%% Helper Function: Matrix-based horizon block RMSE calculation
function rmse = calc_rmse_matrix_weighted(Y_t, Y_p, s, e, scale, theta)
    if s > size(Y_t, 1), rmse = NaN; return; end
    end_row = min(e, size(Y_t, 1));

    sub_t = Y_t(s:end_row, :);
    sub_p = Y_p(s:end_row, :);

    % Flatten temporary slices only during the final metric call execution
    [rmse, ~] = MultiESN.RMSE_weighted(sub_t(:), sub_p(:), theta, scale);
end

%% Helper Function: 2D Matrix Native Axis Region Analyzer (Dual-Pass Fix)
function [avg_delay, amp_shift, nmse_val, recall, f1] = analyze_axis_regions_matrix(Y_t, Y_p, window, sph, scale, prom, is_valley)
    total_true_events = 0;
    total_pred_events = 0;
    total_detected_true = 0; % Tracked for Recall
    total_detected_pred = 0; % Tracked for Precision
    
    all_delays = [];
    all_amp_diffs = [];
    all_nmse_vals = [];

    num_cols = size(Y_t, 2);
    num_rows = size(Y_t, 1);
    signal_std = std(Y_t(:));

    % Loop through columns (independent simulation runs)
    for j = 1:num_cols
        y_t_col = Y_t(:, j);
        y_p_col = Y_p(:, j);

        % Localized peak/valley extraction per run
        if is_valley
            [~, locs_t] = findpeaks(-y_t_col, 'MinPeakProminence', prom);
            [~, locs_p] = findpeaks(-y_p_col, 'MinPeakProminence', prom);
        else
            [~, locs_t] = findpeaks(y_t_col, 'MinPeakProminence', prom);
            [~, locs_p] = findpeaks(y_p_col, 'MinPeakProminence', prom);
        end

        total_true_events = total_true_events + length(locs_t);
        total_pred_events = total_pred_events + length(locs_p);

        % Pass 1: Recall (Evaluate from True Peaks perspective)
        for i = 1:length(locs_t)
            c = locs_t(i);

            s = max(1, c - window);
            e = min(num_rows, c + window);

            region_t = y_t_col(s:e);
            region_p = y_p_col(s:e);
            t_idx = (s:e)';

            % Center of mass calculations
            wt = abs(region_t);
            wp = abs(region_p);

            ct = sum(t_idx .* wt) / (sum(wt) + eps);
            cp = sum(t_idx .* wp) / (sum(wp) + eps);

            delay = (cp - ct) / sph;
            all_delays(end+1) = delay;

            % Amplitude changes
            mt = mean(region_t);
            mp = mean(region_p);

            amp_diff = mp - mt;
            all_amp_diffs(end+1) = amp_diff;

            % Extrema-localized Normalized Mean Squared Error (NMSE)
            err = (region_p - region_t) / scale;
            all_nmse_vals(end+1) = mean(err.^2);

            % Criteria to mark this true event as "captured"
            delay_tol = 0.5;
            amp_tol = 0.2 * signal_std;

            if abs(delay) <= delay_tol && abs(amp_diff) <= amp_tol
                total_detected_true = total_detected_true + 1;
            end
        end
        
        % Pass 2: Precision (Evaluate from Predicted Peaks perspective)
        for i = 1:length(locs_p)
            c = locs_p(i);

            s = max(1, c - window);
            e = min(num_rows, c + window);

            region_t = y_t_col(s:e);
            region_p = y_p_col(s:e);
            t_idx = (s:e)';

            % Center of mass calculations
            wt = abs(region_t);
            wp = abs(region_p);

            ct = sum(t_idx .* wt) / (sum(wt) + eps);
            cp = sum(t_idx .* wp) / (sum(wp) + eps);

            delay = (cp - ct) / sph;
            amp_diff = mean(region_p) - mean(region_t);

            % Criteria to check if this prediction is a false positive
            delay_tol = 0.5;
            amp_tol = 0.2 * signal_std;

            if abs(delay) <= delay_tol && abs(amp_diff) <= amp_tol
                total_detected_pred = total_detected_pred + 1;
            end
        end
    end

    % Global calculation safely bounded between 0 and 1
    recall = total_detected_true / max(total_true_events, 1);
    precision = total_detected_pred / max(total_pred_events, 1);
    f1 = (2 * precision * recall) / (precision + recall + eps);

    avg_delay = mean(all_delays, 'omitnan');
    amp_shift = mean(all_amp_diffs, 'omitnan');
    nmse_val  = mean(all_nmse_vals, 'omitnan');
end