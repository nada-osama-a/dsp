clear; clc; close all;

%% Load original ECG (Record 100)
load('../data/ecg_raw.mat');

ecg_original = ecg;
fs_original = fs;

%% Load second ECG (Record 106)
load('../data/ecg_noisy.mat');

ecg_noisy = ecg;
fs_noisy = fs;

%% Plot original ECG
t1 = (0:length(ecg_original)-1) / fs_original;

figure;
plot(t1, ecg_original);
xlabel('Time (seconds)');
ylabel('Amplitude (mV)');
title('Original ECG Signal - Record 100');
grid on;

%% Plot second ECG
t2 = (0:length(ecg_noisy)-1) / fs_noisy;

figure;
plot(t2, ecg_noisy);
xlabel('Time (seconds)');
ylabel('Amplitude (mV)');
title('ECG Signal - Record 106');
grid on;



%% Analyze original ECG
fprintf('\n===== Record 100 =====\n');

fprintf('Sampling Frequency: %d Hz\n', fs_original);
fprintf('Number of Samples: %d\n', length(ecg_original));
fprintf('Duration: %.2f seconds\n', length(ecg_original)/fs_original);
fprintf('Minimum: %.4f mV\n', min(ecg_original));
fprintf('Maximum: %.4f mV\n', max(ecg_original));
fprintf('Mean: %.4f mV\n', mean(ecg_original));
fprintf('Standard Deviation: %.4f mV\n', std(ecg_original));

%% Analyze second ECG
fprintf('\n===== Record 106 =====\n');

fprintf('Sampling Frequency: %d Hz\n', fs_noisy);
fprintf('Number of Samples: %d\n', length(ecg_noisy));
fprintf('Duration: %.2f seconds\n', length(ecg_noisy)/fs_noisy);
fprintf('Minimum: %.4f mV\n', min(ecg_noisy));
fprintf('Maximum: %.4f mV\n', max(ecg_noisy));
fprintf('Mean: %.4f mV\n', mean(ecg_noisy));
fprintf('Standard Deviation: %.4f mV\n', std(ecg_noisy));

%% Frequency Analysis of Record 100

N1 = length(ecg_original);

X1 = fft(ecg_original);

f1 = (0:floor(N1/2)-1) * (fs_original/N1);

figure;
plot(f1, abs(X1(1:floor(N1/2)))/N1);

xlabel('Frequency (Hz)');
ylabel('Magnitude');
title('Frequency Spectrum - Record 100');
grid on;


%% Frequency Analysis of Record 106

N2 = length(ecg_noisy);

X2 = fft(ecg_noisy);

f2 = (0:floor(N2/2)-1) * (fs_noisy/N2);

figure;
plot(f2, abs(X2(1:floor(N2/2)))/N2);

xlabel('Frequency (Hz)');
ylabel('Magnitude');
title('Frequency Spectrum - Record 106');
grid on;