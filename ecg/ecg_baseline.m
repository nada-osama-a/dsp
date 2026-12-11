clear; clc;
record = '100';
channel = 1;
t_start = 0;
seg_len = 60;
data_dir = fullfile(fileparts(mfilename('fullpath')), '..', 'data');
% Read header
fid = fopen(fullfile(data_dir, [record '.hea']), 'r');
header = strsplit(fgetl(fid));
nsig = str2double(header{2});
fs = str2double(header{3});
sig = {};
for i = 1:channel
    sig = strsplit(fgetl(fid));
end
fclose(fid);
dat_file = sig{1};
% Gain field: "200" or "200(baseline)/mV" -> leading number = ADC units per mV
gain = sscanf(sig{3}, '%f', 1);
% Baseline (WFDB rule): the value in parentheses after the gain if given,
% otherwise the ADC zero (5th field; 1024 for MIT-BIH records 100 and 106)
tok = regexp(sig{3}, '\((-?\d+)\)', 'tokens', 'once');
if ~isempty(tok)
    baseline = str2double(tok{1});
else
    baseline = str2double(sig{5});
end
% Read data
fid = fopen(fullfile(data_dir, dat_file), 'r');
B = fread(fid, inf, 'uint8=>double');
fclose(fid);
B = reshape(B(1:3*floor(length(B)/3)), 3, []);
s1 = B(1,:) + mod(B(2,:),16)*256;
s2 = B(3,:) + floor(B(2,:)/16)*256;
s = reshape([s1; s2], 1, []);
s(s > 2047) = s(s > 2047) - 4096;
% Select channel
s = s(1:nsig*floor(length(s)/nsig));
adc = s(channel:nsig:end);
% Convert to mV
ecg = (adc - baseline) / gain;
% Select segment
i0 = round(t_start*fs) + 1;
i1 = min(i0 + round(seg_len*fs) - 1, length(ecg));
ecg = ecg(i0:i1);
% Save
save(fullfile(data_dir, 'ecg_raw.mat'), 'ecg', 'fs');
disp('ECG saved successfully');