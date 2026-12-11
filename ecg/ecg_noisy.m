
clear; clc;

%% Settings
record = '106';
channel = 1;
t_start = 0;
seg_len = 60;

data_dir = fullfile(fileparts(mfilename('fullpath')), '..', 'data');

%% Read header
fid = fopen(fullfile(data_dir, [record '.hea']), 'r');

header = fgetl(fid);
info = strsplit(header);

nsig = str2double(info{2});
fs = str2double(info{3});

sig = fgetl(fid);
for i = 2:channel
    sig = fgetl(fid);
end

sig = strsplit(sig);

dat_file = sig{1};
gain = str2double(sig{3});
baseline = 0;

if contains(sig{3}, '(')
    values = regexp(sig{3}, '[\d.-]+', 'match');
    gain = str2double(values{1});
    baseline = str2double(values{2});
end

if gain == 0
    gain = 200;
end

fclose(fid);

%% Read DAT file (Format 212)
fid = fopen(fullfile(data_dir, dat_file), 'r');
B = fread(fid, inf, 'uint8=>double');
fclose(fid);

B = reshape(B(1:3*floor(length(B)/3)), 3, []);

s1 = B(1,:) + mod(B(2,:),16)*256;
s2 = B(3,:) + floor(B(2,:)/16)*256;

s = reshape([s1; s2], 1, []);
s(s > 2047) = s(s > 2047) - 4096;

%% Extract selected channel
s = s(1:nsig*floor(length(s)/nsig));
adc = s(channel:nsig:end);

%% Convert to mV
ecg_full = (adc - baseline) / gain;

%% Select segment
i0 = round(t_start*fs) + 1;
i1 = min(i0 + round(seg_len*fs) - 1, length(ecg_full));

ecg = ecg_full(i0:i1);

%% Save
save(fullfile(data_dir, 'ecg_noisy.mat'), 'ecg', 'fs');

fprintf('ECG noisy saved successfully!\n');
fprintf('Sampling frequency: %g Hz\n', fs);
fprintf('Duration: %.1f seconds\n', length(ecg)/fs);
