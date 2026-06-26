function task = set_task_multi(taskname,ODE,InputPastTime,TargetFutureTime, seriestime, SeriesSamplingRate,trainingPer, validationPer,indexINPUT,indexTARGET, IsContinuous,NumHeaderLines,ColumnOfTime)
% *************************************************************************
% Multi-series setting of set_task (v1.8 - Final Version)                 *
% Multi-input and Single target logic                                     *
% Compatible with Stationary_Input_Multi output                           *
% *************************************************************************

% Read data
if isstring(ODE) || ischar(ODE)
    [~,~,ext] = fileparts(ODE);
    if strcmpi(ext,'.mat')
        S = load(ODE);
        vars = fieldnames(S);
        YALL = S.(vars{1});
    elseif strcmpi(ext,'.csv') || strcmpi(ext,'.txt')
        YALL = readmatrix(ODE,'NumHeaderLines',NumHeaderLines);
    else
        error('Μη έγκυρη είσοδος αρχείου (.mat, .csv, .txt)');
    end
else
    error('Η multi έκδοση υποστηρίζει string/char input (.mat, .csv, .txt)');
end

% Auto parse: Time / Series / Flags
[num_rows, num_cols] = size(YALL);

time_col = ColumnOfTime;

is_flag_matrix = false(1, num_cols);

for c = 1:num_cols
    col = YALL(:,c);
    u = unique(col(~isnan(col)));

    if all(ismember(u, [-1 0 1])) || all(ismember(u, [0 1]))
        is_flag_matrix(c) = true;
    end
end

flag_cols = find(is_flag_matrix);

if ~isempty(flag_cols)
    break_idx = find(diff(flag_cols) > 1, 1);
    if ~isempty(break_idx)
        flag_cols = flag_cols(break_idx+1:end);
    end
end

all_cols = 1:num_cols;

series_cols = setdiff(all_cols, [time_col, flag_cols]);
series_cols = sort(series_cols);
flag_cols   = sort(flag_cols);

temp_Y = YALL(:, series_cols);

input_cols_idx = 1:size(temp_Y,2);

target_cols_global = indexTARGET;

target_cols_idx = arrayfun(@(x) find(series_cols == x, 1), target_cols_global);
target_cols_idx = target_cols_idx(~isnan(target_cols_idx));

if isempty(flag_cols)
    global_stitch_flag = zeros(num_rows,1);
else
    global_stitch_flag = any(YALL(:,flag_cols) == -1, 2) * (-1);
end

stitch_col_idx = size(temp_Y,2) + 1;

temp_Y = [temp_Y, global_stitch_flag];

numSeries = length(indexINPUT);

% De1ay lines and global stitching calculation
if IsContinuous == 1
    t_vec = YALL(:, ColumnOfTime);
    serieslength_raw = length(YALL);
    for i=2:serieslength_raw
        if t_vec(i) - t_vec(1) > InputPastTime, break; end
    end
    Inputdelaylines = i-1;
    for i=2:serieslength_raw
        if t_vec(i) - t_vec(1) > TargetFutureTime, break; end
    end
    FuturePoints = i-1;
else
    Inputdelaylines = InputPastTime;
    FuturePoints    = TargetFutureTime;
end

% Loop on every time series
for k = 1:numSeries
    data_col = indexINPUT(k);
    y_local = YALL(:, data_col);
    
    figure('Name',['Series Analysis: ',num2str(k)],'NumberTitle','off');
    hold on; box on; grid on;
    
    yl = [min(y_local) max(y_local)];
    if yl(1) == yl(2), yl = [yl(1)-1, yl(1)+1]; end
    
    stitch_indices = find(global_stitch_flag == -1);
    h_patch = [];
    
    for s = 1:length(stitch_indices)
        idx = stitch_indices(s);
        p_start = max(1, idx - FuturePoints);
        p_end   = min(length(y_local), idx + Inputdelaylines);
        
        h_patch = patch([p_start p_end p_end p_start], [yl(1) yl(1) yl(2) yl(2)], [0.29, 0.14, 0.54], 'EdgeColor', 'none', 'FaceAlpha', 0.6);
    end
    
h_sig = plot(y_local, 'k', 'LineWidth', 1);
    
    h_stitch = []; % Initialize empty handle
    if ~isempty(stitch_indices)
        % Capture the handles of the red dashed lines
        h_stitch = plot([stitch_indices stitch_indices]', repmat(yl', 1, length(stitch_indices)), 'r--', 'LineWidth', 1.2);
    end
    
    xlabel('Time [hr]', 'FontSize', 20); 
    ylabel('Magnitude', 'FontSize', 20);
    title('Data Timeseries', 'FontSize', 20);
    
    % Dynamic Legend Builder
    legend_handles = h_sig;
    legend_labels = {'Signal'};
    
    if ~isempty(h_patch)
        legend_handles = [legend_handles, h_patch];
        legend_labels = [legend_labels, {'Stitched/Invalid Zone'}];
    end
    
    if ~isempty(h_stitch)
        % h_stitch is an array of lines; we only pass the first one h_stitch(1) to the legend
        legend_handles = [legend_handles, h_stitch(1)];
        legend_labels = [legend_labels, {'Stitch Points'}];
    end
    
    % Apply the legend
    legend(legend_handles, legend_labels, 'Location', 'northeast', 'FontSize', 18);
    
    ylim(yl);
end

% Interleaved data creation

X = YALL(:, indexINPUT);     % [T x n]
Y = YALL(:, indexTARGET);    % [T x 1] (or more if indexTARGET is vector)
Stitch = global_stitch_flag; % [T x 1]

% Build temp_Y while keeping the matrix form
% Column 1: Time index, Columns 2 to (1+n): Inputs, Column (1+n+1): Target, Last: Stitch
temp_Y = [(1:size(X,1))', X, Y, Stitch];

% Update the row indexes for set_data_optimized (sets the task data, taking into account both the future and the past time window)
input_cols_idx  = 2 : (1 + size(X,2)); 
target_col_idx  = (1 + size(X,2)) + 1 : (size(temp_Y,2) - 1);
stitch_col_idx  = size(temp_Y, 2);

% Calling set_data_optimized - Sliding window will move per time step
[input_data, target_data] = set_data_optimized(Inputdelaylines, FuturePoints, temp_Y, stitch_col_idx, input_cols_idx, target_col_idx);

% Sampling
input_data  = input_data(:, 1:SeriesSamplingRate:end);
target_data = target_data(:, 1:SeriesSamplingRate:end);

serieslength = size(input_data, 2);

% Task creation
training   = 1:int32(trainingPer*serieslength);
validation = int32(trainingPer*serieslength)+1 : int32(trainingPer*serieslength)+int32(validationPer*serieslength);
design     = 1:int32(trainingPer*serieslength)+int32(validationPer*serieslength);
test       = length(design)+1:serieslength;

task = TaskMultiESN();
task.set_name(taskname);
task.set_data(input_data, target_data);

task.set_inputshape([numSeries, Inputdelaylines]);
task.set_holdout_folds(training, validation, design, test);

fprintf('--- Task Created: %s ---\n', taskname);
end