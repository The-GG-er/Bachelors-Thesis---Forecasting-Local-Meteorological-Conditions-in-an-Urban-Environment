% *************************************************************************
% Fourier denoising script                                                *
% Works with stationary_input_multi output                                *
% Keeps full matrix structure unchanged                                   *
% *************************************************************************
% User parameters
InputFile = "Stationary_Timeseries_Multi_rows_merged_all_output.mat";
RowStart = 1;
RowEnd   = 42613;
% Columns to denoise (Only features, not time/flags)
DenoiseColumns = [2,4,5,7,10,13,16,19]; % Denoising only the hourly features (besides the WD) and the "Average" historic trends. This avoids 'squashing' the Max/Min extremes and ignores Wind Direction
% Training split (for noise estimation only)
TrainFraction = 0.7;
% Noise estimation parameters
HighFreqFraction = 0.25;
NoiseFloorScale  = 20.0;
% Save
SaveOutput = true;
OutputFile = "Fourier_Denoiser_to_dismiss.mat";

% Load data
S = load(InputFile);
fn = fieldnames(S);
assert(numel(fn)==1, 'MAT file must contain ONE variable');
Data = double(S.(fn{1}));
% Keep full copy
Data_out = Data;
% Select working window
Data_sel = Data(RowStart:RowEnd, :);
[N, D] = size(Data_sel);

% Train/Test split
idx = max(1, min(round(TrainFraction*N), N-1));

% Process each column
for col = DenoiseColumns
    fprintf('Processing column %d...\n', col);
    x = Data_sel(:, col);
    x(~isfinite(x)) = 0;
    % Training segment (noise estimation)
    x_train = x(1:idx);
    Nfft = length(x);   % Full signal FFT
    % FFT on training part (zero-padded to Nfft for consistency)
    Xtr = fft(x_train, Nfft);
    Ptr = abs(Xtr).^2 / Nfft;
    % Estimate noise floor only from training
    k0 = round((1 - HighFreqFraction) * Nfft);
    hf_band = Ptr(k0:end);
    NoiseFloor = median(hf_band) * NoiseFloorScale;

    % Full signal denoising (hard cutoff)
    X = fft(x, Nfft);
    
    % Define the cutoff limit (1.5% of total spectrum)
    % This keeps only the slow-moving physical trends
    CutoffLimit = round(0.015 * Nfft); 
    
    % Create a rectangular mask
    mask = zeros(size(X));
    mask(1:CutoffLimit) = 1;             % Keep positive low frequencies
    mask(end-CutoffLimit+1:end) = 1;     % Keep negative low frequencies (symmetry)
    
    % Apply mask and transform back
    Xclean = X .* mask;
    x_denoised = real(ifft(Xclean));
    x_denoised = x_denoised(1:N);

    % Store
    Data_sel(:, col) = x_denoised;
end

% Reassemble full matrix
Data_out(RowStart:RowEnd, :) = Data_sel;

% Save
if SaveOutput
    stationary_input_multi_output_denoised = Data_out;
    save(OutputFile, 'stationary_input_multi_output_denoised');
    fprintf('Saved to %s\n', OutputFile);
end
fprintf('Estimated Noise Floor: %.3e\n', NoiseFloor);

% Plots for every denoised time series
for col = DenoiseColumns
    % Extract original and denoised signals
    x_orig = Data(RowStart:RowEnd, col);
    x_den  = Data_out(RowStart:RowEnd, col);
    % Clean any bad values
    x_orig(~isfinite(x_orig)) = 0;
    x_den(~isfinite(x_den))   = 0;
    Nfft = length(x_orig);
    % Time domain plot
    figure;
    subplot(2,1,1);
plot(x_orig, 'Color', [0.15 0.15 0.15]); hold on;                % Was 'b'
plot(x_den, 'Color', [0.54, 0.00, 0.26], 'LineWidth', 1.5);        % Was 'r'
    title(sprintf('Column %d: Original vs Denoised (Time Domain)', col), 'FontSize', 22);
    xlabel('Time [hr]','FontSize', 20);
    ylabel('Magnitude', 'FontSize', 20);
    legend('Raw','Denoised', 'FontSize', 18, 'Location', 'northeast outside');
    grid on;
    % Frequency domain plot
    Xo = fft(x_orig);
    Xd = fft(x_den);
    Po = abs(Xo).^2 / Nfft;
    Pd = abs(Xd).^2 / Nfft;
    f = (0:Nfft-1)/Nfft;
    subplot(2,1,2);
semilogy(f, Po, 'Color', [0.15 0.15 0.15]); hold on;             
semilogy(f, Pd, 'Color', [0.54, 0.00, 0.26]);                
    title('Power Spectrum', 'FontSize', 22);
    xlabel('Normalized Frequency', 'FontSize', 20);
    ylabel('Power', 'FontSize', 20);
    legend('Raw','Denoised', 'FontSize', 18, 'Location', 'northeastoutside');
    grid on;
end
noise_est = x_orig - x_den;
SNR_before = var(x_orig) / var(noise_est);
SNR_after  = var(x_den)  / var(noise_est);
fprintf('SNR proxy: %.2f\n', SNR_after);
residual = x_orig - x_den;
fprintf('Residual energy ratio: %.4f\n', var(residual)/var(x_orig));