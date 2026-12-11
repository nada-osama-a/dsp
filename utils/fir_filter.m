function y = fir_filter(b, x)
%FIR_FILTER  Causal FIR filtering by direct linear convolution (no built-ins).
%
%   y = fir_filter(b, x)
%
%   Computes the convolution sum
%
%               Nb-1
%       y[n] =  SUM  b[k] * x[n-k],      n = 0, 1, ..., Nx-1
%               k=0
%
%   with zero initial conditions (x[n] = 0 for n < 0). The output has the
%   SAME length and the SAME orientation (row/column) as x, i.e. it is the
%   first Nx samples of the full linear convolution -- the same convention
%   as MATLAB's filter(b, 1, x), so it is a drop-in replacement.
%
%   Inputs
%     b : FIR impulse response / coefficients b[0..Nb-1] (row or column)
%     x : input signal (row or column vector)
%
%   Output
%     y : filtered signal, same size as x
%
%   Implementation note (for the oral discussion)
%   ----------------------------------------------
%   The textbook form is a double loop: for each output sample n, sum over
%   all taps k. Here the loops are swapped: for each tap k we add the whole
%   input, delayed by k samples and scaled by b[k], to the output:
%
%       y = b[0]*x[n] + b[1]*x[n-1] + ... + b[Nb-1]*x[n-Nb+1]
%
%   This is mathematically identical (it is the "superposition of shifted,
%   scaled copies of the input" view of convolution), but the inner loop
%   becomes one vector operation, so the cost is Nb vector additions
%   instead of Nx*Nb scalar MATLAB operations.

    % ---- Input checks -------------------------------------------------
    if ~isvector(b) || ~isvector(x)
        error('fir_filter:input', 'b and x must be vectors.');
    end

    % Remember the input shape so the output can be returned the same way.
    in_size = size(x);

    % Work internally with column vectors.
    b  = b(:);
    xc = x(:);
    Nb = numel(b);
    Nx = numel(xc);

    % ---- Convolution sum ----------------------------------------------
    y = zeros(Nx, 1);
    for k = 0:min(Nb, Nx) - 1
        % Term b[k]*x[n-k] for n = k..Nx-1  (MATLAB is 1-based, hence +1).
        % For n < k, x[n-k] is a pre-signal sample, which is zero, so those
        % output samples receive no contribution from tap k.
        y(k+1:Nx) = y(k+1:Nx) + b(k+1) * xc(1:Nx-k);
    end
    % Taps with k >= Nx can never touch an output sample inside [0, Nx-1],
    % so they are skipped by the loop bound above.

    % ---- Restore original orientation ---------------------------------
    y = reshape(y, in_size);
end