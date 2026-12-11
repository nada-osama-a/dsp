%% ECG_BASELINE  Part I -- ECG denoising baseline pipeline (Member 1)
%
%  Pipeline
%    1. Load ../data/ecg_raw.mat, or synthesise a clean multi-beat P-QRS-T
%       ECG at fs = 360 Hz if that file does not exist yet.
%    2. Corrupt it with the three target noise sources:
%         - baseline wander      (< 0.5 Hz, respiration / electrode motion)
%         - power-line hum       (50 Hz sine)
%         - EMG muscle noise     (band-limited 20-150 Hz random noise)
%       and save the dataset to ../data/ecg_noisy.mat for Member 2.
%    3. Design three filters from closed-form formulas (no toolbox calls):
%         a) FIR high-pass, fc = 0.5 Hz  (Hamming windowed sinc + spectral
%            inversion)                  -> removes baseline wander
%         b) 2nd-order IIR notch, f0 = 50 Hz, BW ~ 4 Hz (pole-zero
%            placement)                  -> removes power-line hum
%         c) FIR low-pass, fc = 45 Hz   (Hamming windowed sinc)
%                                        -> removes EMG noise
%    4. Filter: HP -> notch -> LP using fir_filter / iir_filter, compensate
%       the FIR group delay, report input/output SNR, plot and save
%       ../ecg/m1_baseline_results.png
%
%  Run this script from inside the ecg/ folder (all paths are relative).
%
%  Built-ins used are only generic maths / I/O / plotting (exp, sin, cos,
%  randn, fft for the display spectrum, plot, save, ...). All filter
%  design, filtering and frequency-response code is written by hand.

clear; clc; close all;
addpath(fullfile('..', 'utils'));

%% ======================= 0. Parameters ================================
fs        = 360;            % sampling frequency [Hz]
dur_synth = 60;             % length of the synthetic record [s]

% --- Noise model (amplitudes relative to the clean ECG peak-to-peak) ---
bw_freqs  = [0.15 0.30];    % baseline-wander components [Hz]  (< 0.5 Hz)
bw_amps   = [0.30 0.15];    % ... relative amplitudes
pl_freq   = 50;             % power-line frequency [Hz]
pl_amp    = 0.15;           % ... relative amplitude
emg_band  = [20 150];       % EMG band [Hz]
emg_rms   = 0.05;           % ... relative RMS

% --- Filter specifications ---------------------------------------------
fc_hp   = 0.5;              % high-pass cut-off [Hz]
N_hp    = 2881;             % HP length (odd -> Type-I linear phase)
f0      = 50;               % notch centre [Hz]
bw_notch= 4;                % notch 3-dB bandwidth [Hz]
fc_lp   = 45;               % low-pass cut-off [Hz]
N_lp    = 241;              % LP length (odd -> Type-I linear phase)

rng(0);                     % reproducible synthetic data / EMG noise

%% ======================= 1. Clean ECG =================================
raw_file = fullfile('..', 'data', 'ecg_raw.mat');

if exist(raw_file, 'file')
    % -------- Use the provided recording -------------------------------
    S = load(raw_file);
    if isfield(S, 'fs') && S.fs ~= fs
        warning('ecg_raw.mat has fs = %g Hz; this script assumes %g Hz.', ...
                S.fs, fs);
    end
    % Take the first numeric vector in the file that is not 'fs' / 't'.
    fn = fieldnames(S);
    ecg_clean = [];
    for i = 1:numel(fn)
        v = S.(fn{i});
        if isnumeric(v) && isvector(v) && numel(v) > 1 && ...
                ~any(strcmp(fn{i}, {'fs', 't'}))
            ecg_clean = double(v(:));
            break;
        end
    end
    if isempty(ecg_clean)
        error('No ECG vector found in %s.', raw_file);
    end
    fprintf('Loaded ECG from %s (%d samples).\n', raw_file, numel(ecg_clean));
else
    % -------- Synthesise a clean ECG -----------------------------------
    % Each heartbeat is modelled as a sum of five Gaussian bumps, one per
    % wave (P, Q, R, S, T):   A_i * exp(-(t - t_beat - mu_i)^2 / (2 s_i^2))
    % (the same idea as the McSharry dynamical ECG model, in closed form).
    t_tmp = (0:round(dur_synth*fs) - 1).' / fs;

    %           P       Q       R      S       T
    A_w   = [ 0.15   -0.10    1.20  -0.25   0.30 ];   % amplitude [mV]
    mu_w  = [-0.20   -0.035   0.00   0.035  0.27 ];   % offset from R [s]
    sig_w = [ 0.025   0.010   0.010  0.010  0.050];   % width [s]

    % Beat (R-peak) times: 72 bpm with +-3 % random RR variability (HRV).
    RR0 = 60/72;
    r_times = 0.5;
    while r_times(end) < dur_synth
        r_times(end+1) = r_times(end) + RR0 * (1 + 0.03*randn); %#ok<SAGROW>
    end

    ecg_clean = zeros(size(t_tmp));
    for b = 1:numel(r_times)
        for w = 1:numel(A_w)
            ecg_clean = ecg_clean + A_w(w) * ...
                exp(-(t_tmp - r_times(b) - mu_w(w)).^2 / (2*sig_w(w)^2));
        end
    end
    fprintf('No %s found -> synthesised %g s clean ECG.\n', raw_file, dur_synth);
end

% Remove the DC offset: the high-pass stage removes DC by design, so the
% reference signal must be zero-mean for a fair SNR comparison.
ecg_clean = ecg_clean - mean(ecg_clean);

Nx = numel(ecg_clean);
t  = (0:Nx-1).' / fs;                 % time axis [s]
A_ref = max(ecg_clean) - min(ecg_clean);   % peak-to-peak reference [mV]

%% ======================= 2. Add noise =================================
% (a) Baseline wander: sum of slow sinusoids, all below 0.5 Hz.
baseline = zeros(Nx, 1);
for i = 1:numel(bw_freqs)
    baseline = baseline + bw_amps(i)*A_ref * sin(2*pi*bw_freqs(i)*t + 2*pi*rand);
end

% (b) Power-line interference: a pure 50 Hz sinusoid.
powerline = pl_amp*A_ref * sin(2*pi*pl_freq*t);

% (c) EMG noise: white Gaussian noise band-limited to 20-150 Hz with our
%     OWN band-pass FIR. A band-pass is the difference of two low-passes:
%         h_bp[n] = h_lp(150 Hz)[n] - h_lp(20 Hz)[n]
N_bp  = 201;
h_bp  = lowpass_sinc_hamming(emg_band(2), fs, N_bp) ...
      - lowpass_sinc_hamming(emg_band(1), fs, N_bp);
white = randn(Nx + N_bp - 1, 1);
emg   = fir_filter(h_bp, white);
emg   = emg(N_bp:end);                      % drop the FIR start-up transient
emg   = emg / sqrt(mean(emg.^2)) * emg_rms*A_ref;   % set RMS

ecg_noisy = ecg_clean + baseline + powerline + emg;

% Share the exact same dataset with Member 2.
data_dir = fullfile('..', 'data');
if ~exist(data_dir, 'dir'), mkdir(data_dir); end
save(fullfile(data_dir, 'ecg_noisy.mat'), 'ecg_clean', 'ecg_noisy', 'fs', 't');
fprintf('Saved ../data/ecg_noisy.mat\n');

%% ======================= 3. Filter design =============================
% ---------------------------------------------------------------------
% 3a) FIR HIGH-PASS, fc = 0.5 Hz  (windowed sinc + spectral inversion)
% ---------------------------------------------------------------------
% Ideal low-pass impulse response (cut-off fc, normalised Fc = fc/fs):
%       h_lp[n] = 2Fc * sinc(2Fc * (n - M)),   M = (N-1)/2
% truncated to N taps and multiplied by a Hamming window to suppress the
% Gibbs ripple. Spectral inversion then gives the complementary high-pass:
%       h_hp[n] = delta[n - M] - h_lp[n]   <=>   H_hp = e^{-jwM} - H_lp
% which is valid because h_lp is linear phase with the SAME delay M, so
% both terms are aligned and H_hp = e^{-jwM} (1 - |H_lp|).
%
% Why N_hp is so long: a Hamming window's transition width is roughly
%       df ~ 3.3 * fs / N   ->   N = 2881 gives df ~ 0.41 Hz,
% so the transition band (~0.3-0.7 Hz) sits between the wander (<= 0.3 Hz)
% and the ECG fundamental (heart rate ~1.2 Hz).
h_lp_proto = lowpass_sinc_hamming(fc_hp, fs, N_hp);
M_hp       = (N_hp - 1) / 2;
h_hp       = -h_lp_proto;
h_hp(M_hp + 1) = h_hp(M_hp + 1) + 1;       % + delta[n - M]
D_hp       = M_hp;                         % group delay [samples]

% ---------------------------------------------------------------------
% 3b) IIR NOTCH, f0 = 50 Hz, BW = 4 Hz  (pole-zero placement)
% ---------------------------------------------------------------------
%   Zeros ON the unit circle at e^{+-jw0}  -> exact null at f0
%   Poles just INSIDE, at r e^{+-jw0}      -> narrows the notch: away
%   from f0 each pole cancels the effect of its nearby zero.
%
%          (1 - e^{jw0} z^-1)(1 - e^{-jw0} z^-1)     1 - 2cos(w0) z^-1 + z^-2
%   H(z) = ------------------------------------ = K --------------------------
%          (1 - r e^{jw0} z^-1)(1 - r e^{-jw0}z^-1)  1 - 2r cos(w0) z^-1 + r^2 z^-2
%
%   3-dB bandwidth (narrow-notch approximation): BW_rad ~ 2(1 - r)
%   => r = 1 - pi * BW_Hz / fs        (BW_rad = 2*pi*BW_Hz/fs)
%   K is chosen so that the DC gain H(z=1) = 1.
w0 = 2*pi*f0/fs;
r  = 1 - pi*bw_notch/fs;

b_notch = [1, -2*cos(w0),   1   ];
a_notch = [1, -2*r*cos(w0), r^2 ];
K       = sum(a_notch) / sum(b_notch);     % H(1) = sum(b)/sum(a) -> make it 1
b_notch = K * b_notch;

% The poles have radius r < 1 -> the filter is stable. Its impulse response
% decays like r^n, i.e. time constant tau = 1/(1-r) samples.
tau_notch = 1 / (1 - r);

% ---------------------------------------------------------------------
% 3c) FIR LOW-PASS, fc = 45 Hz  (Hamming windowed sinc)
% ---------------------------------------------------------------------
% Same windowed-sinc formula as above. N = 241 -> df ~ 3.3*360/241 ~ 4.9 Hz,
% so the stop-band starts near ~47.5 Hz (Hamming stop-band ~ -53 dB): it
% also gives extra attenuation of the 50 Hz hum on top of the notch.
h_lp = lowpass_sinc_hamming(fc_lp, fs, N_lp);
D_lp = (N_lp - 1) / 2;

fprintf('\nFilter design\n');
fprintf('  HP FIR : N = %d, fc = %.2f Hz, delay = %d samples (%.2f s)\n', ...
        N_hp, fc_hp, D_hp, D_hp/fs);
fprintf('  Notch  : f0 = %g Hz, r = %.4f, K = %.4f\n', f0, r, K);
fprintf('  LP FIR : N = %d, fc = %.2f Hz, delay = %d samples (%.3f s)\n', ...
        N_lp, fc_lp, D_lp, D_lp/fs);

%% ======================= 4. Filtering =================================
% A causal linear-phase FIR of length N delays EVERY frequency by exactly
% D = (N-1)/2 samples. Total delay of the cascade = D_hp + D_lp (the notch
% is IIR: its phase is non-linear only in a narrow band around 50 Hz and
% close to zero elsewhere, so it is not compensated).
%
% Compensation: append D_tot zeros to the input, filter, then drop the
% first D_tot output samples. The result is time-aligned with the input
% and has the same length.
D_tot = D_hp + D_lp;
x_pad = [ecg_noisy; zeros(D_tot, 1)];

y1 = fir_filter(h_hp, x_pad);                 % stage 1: baseline wander
y2 = iir_filter(b_notch, a_notch, y1);        % stage 2: 50 Hz hum
y3 = fir_filter(h_lp, y2);                    % stage 3: EMG

ecg_denoised = y3(D_tot+1 : D_tot+Nx);

%% ======================= 5. SNR =======================================
% SNR = 10 log10( sum(s^2) / sum((x - s)^2) ),  s = clean reference.
% Steady-state region: near each end the filters see the zero-padding
% instead of real data (FIR edges: D_hp + D_lp samples; notch start-up:
% ~5 time constants), so those samples are excluded.
guard = D_hp + D_lp + ceil(5*tau_notch);
ss    = (guard+1 : Nx-guard).';

if numel(ss) < fs
    error('Record too short for the steady-state region (need > %.1f s).', ...
          (2*guard + fs)/fs);
end

snr_db = @(s, x) 10*log10( sum(s.^2) / sum((x - s).^2) );
SNR_in  = snr_db(ecg_clean(ss), ecg_noisy(ss));
SNR_out = snr_db(ecg_clean(ss), ecg_denoised(ss));

fprintf('\nSNR over steady state (t = %.2f ... %.2f s)\n', t(ss(1)), t(ss(end)));
fprintf('  Input  SNR : %7.2f dB\n', SNR_in);
fprintf('  Output SNR : %7.2f dB\n', SNR_out);
fprintf('  Gain       : %7.2f dB\n', SNR_out - SNR_in);

%% ======================= 6. Plots =====================================
% Single-sided amplitude spectrum (display only):
%   X[k] = FFT{x}/N,  P1[k] = |X[k]| for k = 0..N/2, doubled except DC/Nyquist
Nss = numel(ss);
if mod(Nss, 2), ss = ss(1:end-1); Nss = Nss - 1; end   % even length
f_ax = (0:Nss/2).' * fs / Nss;

spec = @(x) single_sided(x, Nss);
P_noisy    = spec(ecg_noisy(ss));
P_denoised = spec(ecg_denoised(ss));
P_clean    = spec(ecg_clean(ss));

% 5-second zoom window starting at the beginning of the steady state.
zw = ss(1) : min(ss(1) + 5*fs - 1, ss(end));

fig = figure('Color', 'w', 'Position', [100 100 1200 750]);

subplot(2,2,1);
plot(t(zw), ecg_noisy(zw), 'Color', [0.80 0.30 0.20], 'LineWidth', 0.8); hold on;
plot(t(zw), ecg_clean(zw), 'k--', 'LineWidth', 0.8);
grid on; xlim(t(zw([1 end])));
xlabel('Time (s)'); ylabel('Amplitude (mV)');
title(sprintf('Noisy ECG  (SNR = %.1f dB)', SNR_in));
legend('Noisy', 'Clean reference', 'Location', 'best');

subplot(2,2,2);
plot(t(zw), ecg_denoised(zw), 'Color', [0.10 0.40 0.75], 'LineWidth', 1.0); hold on;
plot(t(zw), ecg_clean(zw), 'k--', 'LineWidth', 0.8);
grid on; xlim(t(zw([1 end])));
xlabel('Time (s)'); ylabel('Amplitude (mV)');
title(sprintf('Denoised ECG  (SNR = %.1f dB)', SNR_out));
legend('Denoised', 'Clean reference', 'Location', 'best');

subplot(2,2,3);
plot(f_ax, 20*log10(P_noisy + eps), 'Color', [0.80 0.30 0.20], 'LineWidth', 0.8); hold on;
plot(f_ax, 20*log10(P_clean + eps), 'Color', [0.5 0.5 0.5], 'LineWidth', 0.6);
grid on; xlim([0 fs/2]); ylim([-120 0]);
xlabel('Frequency (Hz)'); ylabel('|X(f)| (dB)');
title('Spectrum before filtering');
legend('Noisy', 'Clean', 'Location', 'northeast');

subplot(2,2,4);
plot(f_ax, 20*log10(P_denoised + eps), 'Color', [0.10 0.40 0.75], 'LineWidth', 0.8); hold on;
plot(f_ax, 20*log10(P_clean + eps), 'Color', [0.5 0.5 0.5], 'LineWidth', 0.6);
grid on; xlim([0 fs/2]); ylim([-120 0]);
xlabel('Frequency (Hz)'); ylabel('|X(f)| (dB)');
title('Spectrum after HP 0.5 Hz \rightarrow notch 50 Hz \rightarrow LP 45 Hz');
legend('Denoised', 'Clean', 'Location', 'northeast');

out_png = fullfile('..', 'ecg', 'm1_baseline_results.png');
print(fig, out_png, '-dpng', '-r300');
fprintf('\nSaved %s\n', out_png);


%% ======================= Local functions ==============================
function h = lowpass_sinc_hamming(fc, fs, N)
%LOWPASS_SINC_HAMMING  Linear-phase low-pass FIR by the window method.
%   h[n] = 2Fc sinc(2Fc (n-M)) * w_hamming[n],  n = 0..N-1,  M = (N-1)/2
%   Fc = fc/fs. Normalised to unity DC gain (sum(h) = 1).
%   N must be odd so the delay M is an integer (Type-I FIR), which is also
%   required for the spectral-inversion high-pass.
    if mod(N, 2) == 0
        error('lowpass_sinc_hamming: N must be odd.');
    end
    M  = (N - 1) / 2;
    n  = (0:N-1).';
    m  = n - M;                     % symmetric index -M..M
    Fc = fc / fs;

    % Ideal (infinite) low-pass impulse response, truncated.
    % sinc(x) = sin(pi x)/(pi x), with the limit value 1 at x = 0.
    % (Written out by hand: MATLAB's sinc() is a toolbox function.)
    h      = zeros(N, 1);
    nz     = (m ~= 0);
    h(nz)  = sin(2*pi*Fc*m(nz)) ./ (pi*m(nz));   % = 2Fc sinc(2Fc m)
    h(~nz) = 2*Fc;

    % Hamming window: w[n] = 0.54 - 0.46 cos(2 pi n / (N-1))
    % (hand-written: hamming() is also a toolbox function)
    w = 0.54 - 0.46*cos(2*pi*n/(N-1));
    h = h .* w;

    % Exact unity DC gain: H(e^{j0}) = sum(h) -> 1.
    h = h / sum(h);
end

function P1 = single_sided(x, N)
%SINGLE_SIDED  Single-sided amplitude spectrum of a length-N real signal.
    X  = fft(x(:), N) / N;
    P1 = abs(X(1:N/2+1));
    P1(2:end-1) = 2*P1(2:end-1);
end