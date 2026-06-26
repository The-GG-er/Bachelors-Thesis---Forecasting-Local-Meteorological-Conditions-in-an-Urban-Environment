function [Time_Hours, T_clean, Stitch_Flag] = No_more_NaN_multi( filename, column_of_time, columns_of_timeseries, row_start, row_end, mode)

% mode = "create"  : creates GLOBAL mask
% mode = "use"     : uses created GLOBAL mask

% Column preparation
if isnumeric(column_of_time)
    column_of_time = char('A' + column_of_time - 1);
end

if isnumeric(columns_of_timeseries)
    temp_cells = cell(1, numel(columns_of_timeseries));
    for j = 1:numel(columns_of_timeseries)
        temp_cells{j} = char('A' + columns_of_timeseries(j) - 1);
    end
    columns_of_timeseries = temp_cells;
elseif ischar(columns_of_timeseries)
    columns_of_timeseries = {columns_of_timeseries};
end

N_series = numel(columns_of_timeseries);
range_time = sprintf('%s%d:%s%d', column_of_time, row_start, column_of_time, row_end);

% Time reading
Time_text_cell = readcell(filename, 'Range', range_time);
Time_serial = datenum(Time_text_cell, 'HH:MM');
Time_frac   = mod(Time_serial, 1);
Time_hours  = round(Time_frac * 24);
Time_hours(Time_hours == 0) = 24;
Time_hours = Time_hours(:);
N_initial = length(Time_hours);

% Initialisation
all_T_processed = NaN(N_initial, N_series);
all_F_processed = zeros(N_initial, N_series);
global_valid = true(N_initial, 1);

% Loop on every time series
for i = 1:N_series

    col = columns_of_timeseries{i};
    range_T = sprintf('%s%d:%s%d', col, row_start, col, row_end);
    T_raw = readmatrix(filename, 'Range', range_T, 'TreatAsMissing', {'', '0'});

    current_T = T_raw(:);
    current_F = zeros(N_initial, 1);
    current_keep_mask = true(N_initial, 1);

    % Interpolation
    isn = isnan(current_T);
    d = diff([0; isn; 0]);
    s_idx = find(d == 1);
    e_idx = find(d == -1) - 1;

    for k = 1:length(s_idx)
        s = s_idx(k); e = e_idx(k);
        if (e - s + 1) <= 4 && s > 1 && e < N_initial
            x_pts = [s-1, e+1];
            y_pts = current_T(x_pts);
            if all(~isnan(y_pts))
                current_T(s:e) = interp1(x_pts, y_pts, s:e, 'linear');
                current_F(s:e) = 1;
            end
        end
    end

    % Stitching
    DM = [Time_hours, current_T, current_F];
    orig_idx_map = (1:N_initial)';

    while true
        isn_dm = isnan(DM(:,2));
        d_dm = diff([0; isn_dm; 0]);
        s_idx_dm = find(d_dm == 1);
        e_idx_dm = find(d_dm == -1) - 1;
        if isempty(s_idx_dm), break; end

        stitched = false;

        for k = 1:length(s_idx_dm)
            s = s_idx_dm(k); e = e_idx_dm(k);

            if (e - s + 1) > 6 && s > 1
                h_target = DM(s-1, 1);

                n = 1;
                while true
                    target_row = s - 1 + 24*n;
                    if target_row > size(DM,1), break; end

                    if ~isnan(DM(target_row,2)) && DM(target_row,1) == h_target
                        DM(s-1,3) = -1;

                        current_keep_mask(orig_idx_map(s:e)) = false;

                        DM(s:e,:) = [];
                        orig_idx_map(s:e) = [];

                        stitched = true;
                        break;
                    end
                    n = n + 1;
                end
            end

            if stitched, break; end
        end

        if ~stitched, break; end
    end

    % Global valid (create mode)
    if mode == "create"
        global_valid = global_valid & current_keep_mask & ~isnan(current_T);
    end

    all_T_processed(orig_idx_map, i) = DM(:,2);
    all_F_processed(orig_idx_map, i) = DM(:,3);
end

% Load/Save global mask
if mode == "create"
    save("GLOBAL_VALID_MASK.mat", "global_valid");
    fprintf("GLOBAL MASK δημιουργήθηκε και αποθηκεύτηκε.\n");
else
    load("GLOBAL_VALID_MASK.mat", "global_valid");
    fprintf("GLOBAL MASK φορτώθηκε.\n");
end

% Apply global mask
Time_Hours  = Time_hours(global_valid);
T_clean     = all_T_processed(global_valid, :);
Stitch_Flag = all_F_processed(global_valid, :);

fprintf('Τελικό μέγεθος (fixed): %d x %d\n', size(T_clean,1), size(T_clean,2));
% Save output 
save("No_more_NaN_multi_rows_merged_all_covariated_with_T_output.mat", "Time_Hours", "T_clean", "Stitch_Flag");
end