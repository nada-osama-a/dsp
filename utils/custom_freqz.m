function [H, f] = custom_freqz(b, a, Npts, fs)
%CUSTOM_FREQZ  Frequency response H(e^jw) of a digital filter (no freqz).
%
%   [H, f] = custom_freqz(b, a, Npts, fs)
%   [H, w] = custom_freqz(b, a, Npts)          % fs omitted -> w in rad/sample
%
%   Evaluates the transfer function on the unit circle, z = e^{jw}:
%
%                    M                       N
%                   SUM b[k] e^{-jwk}       SUM a[m] e^{-jwm}
%       H(e^jw) =   k=0                  /  m=0
%
%   at Npts equally spaced frequencies covering [0, pi] rad/sample,
%   i.e. [0, fs/2] Hz -- both end points (DC and Nyquist) are included.
%
%   Inputs
%     b    : numerator coefficients b[0..M]
%     a    : denominator coefficients a[0..N]   (use 1 for an FIR filter)
%     Npts : number of frequency points          (default 1024)
%     fs   : sampling frequency in Hz            (optional)
%
%   Outputs
%     H : complex frequency response, column vector (Npts x 1)
%         magnitude in dB  -> 20*log10(abs(H))
%         phase in rad     -> angle(H)
%     f : frequency axis, column vector -- in Hz if fs is given,
%         otherwise in rad/sample (0 .. pi)

    if nargin < 2 || isempty(a),    a = 1;       end
    if nargin < 3 || isempty(Npts), Npts = 1024; end

    % Coefficients as row vectors.
    b = b(:).';
    a = a(:).';

    % ---- Digital frequency grid: w = 0 ... pi (rad/sample) ------------
    w = linspace(0, pi, Npts).';                  % Npts x 1

    % ---- Polynomial evaluation on the unit circle ---------------------
    % Build the matrix E(i,k) = e^{-j w_i k}. Then the polynomial
    % B(e^{jw_i}) = SUM_k b[k] e^{-j w_i k} for ALL frequencies at once is
    % simply the matrix-vector product E * b.'  (same for A).
    kb = 0:numel(b) - 1;                          % numerator powers
    ka = 0:numel(a) - 1;                          % denominator powers

    B = exp(-1j * w * kb) * b.';                  % Npts x 1
    A = exp(-1j * w * ka) * a.';                  % Npts x 1

    H = B ./ A;

    % ---- Frequency axis ----------------------------------------------
    if nargin >= 4 && ~isempty(fs)
        f = w * fs / (2*pi);                      % rad/sample -> Hz
    else
        f = w;                                    % rad/sample
    end
end