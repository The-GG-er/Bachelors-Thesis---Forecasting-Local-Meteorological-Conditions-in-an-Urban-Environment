function [Result_Matrix] = Smoother_multi(Input_Matrix, Col_Nums, First_Row, Last_Row, Window_Size, use, Block_Size)
% *************************************************************************
% Smoothing chosen timeseries of matrix of stationary_input_multi output  *
% Input form: [ Time | Series1 ... SeriesN | Flag1 ... FlagN ]            *
%                                                                         *
% Modes:                                                                  *
% 1. 'hourly_smooth'                                                      *
%    - movmean                                                            *
%    - Doesn't alter the length of the timeseries data                    *
%                                                                         *
% 2. 'block_smooth'                                                       *
%    - Calculation of average per block of N values                       *
%    - Smoothing on the blocks                                            *
%    - Expands on full completed blocks                                   *
%    - Throws away the incomplete samples at the end                      *
%    - No padding                                                         *
%                                                                         *
% Output form: Full matrix of (time, smoothed_series, flags)              *
% *************************************************************************

% Load data
if ischar(Input_Matrix) || isstring(Input_Matrix)
    temp = load(Input_Matrix);
    fn = fieldnames(temp);
    Full_Matrix = temp.(fn{1});
else
    Full_Matrix = Input_Matrix;
end

if isempty(Full_Matrix)
    error('Το Input_Matrix είναι κενό.');
end

if nargin < 7
    Block_Size = 1;
end

[numRows, numCols] = size(Full_Matrix);

% Input form: [Time | Series | Flags]
numSeries = (numCols - 1) / 2;

if mod(numSeries,1) ~= 0
    error('Το matrix δεν έχει σωστή μορφή [Time | Series | Flags]');
end

flag_start_col = 1 + numSeries + 1;

% Column check
if any(Col_Nums > (1 + numSeries))
    error('Οι Col_Nums πρέπει να αντιστοιχούν σε series columns.');
end

Working_Matrix = Full_Matrix(First_Row:Last_Row, :);

% Loop on every time series
for i = 1:length(Col_Nums)

    col  = Col_Nums(i);
    data = Working_Matrix(:, col);

    % Flag column
    flag_col = flag_start_col + (col - 2);
    flags = Working_Matrix(:, flag_col);

    switch use

        % Hourly smooth
        case 'hourly_smooth'

            smoothed_series = movmean(data, Window_Size, 'omitnan');

        % Block smooth
        case 'block_smooth'

            N = Block_Size;
            L = length(data);

            numBlocks = floor(L / N);

            % Only keep full blocks
            valid_len = numBlocks * N;

            data_trim  = data(1:valid_len);
            flags_trim = flags(1:valid_len);

            % Reshape
            data_r  = reshape(data_trim,  N, numBlocks);
            flags_r = reshape(flags_trim, N, numBlocks);

            % Block mean
            block_avg = mean(data_r, 1, 'omitnan')';

            % Flag logic
            block_flag = any(flags_r == -1, 1)';
            block_flag = -1 * block_flag;

            % Smoothing on blocks
            if isempty(Window_Size)
               smoothed_blocks = block_avg; % No smoothing
            else
               smoothed_blocks = movmean(block_avg, Window_Size, 'omitnan');
            end

            % Expand the full completed blocks
            expanded_data  = repelem(smoothed_blocks, N);
            expanded_flags = repelem(block_flag, N);

            % No padding
            % Fix assignment
            smoothed_series = data;      % default = original
            new_flags       = flags;

            smoothed_series(1:valid_len) = expanded_data;
            new_flags(1:valid_len)       = expanded_flags;

        otherwise
            error('use πρέπει να είναι hourly_smooth ή block_smooth');
    end

    % Assign
    Working_Matrix(:, col) = smoothed_series;

    if strcmp(use, 'block_smooth')
        Working_Matrix(:, flag_col) = new_flags;
    end

end

% Reassemble
Result_Matrix = Full_Matrix;
Result_Matrix(First_Row:Last_Row, :) = Working_Matrix;

% Save file
save('Smoother_Multi_Output_rows_merged_all_blocksmooth_3.mat', 'Result_Matrix');
fprintf('Smoothing (%s) ολοκληρώθηκε για %d χρονοσειρές.\n', use, length(Col_Nums));

end