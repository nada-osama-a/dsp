function y = iir_filter(b, a, x)
%IIR_FILTER  Causal IIR filtering via the Direct-Form I difference equation.
%
%   y = iir_filter(b, a, x)
%
%   Implements the linear constant-coefficient difference equation
%
%                    1   /  M                  N               \
%       y[n] =  ---- * |  SUM b[k] x[n-k]  -  SUM a[m] y[n-m]  |
%                a[0]   \ k=0                 m=1              /
%
%   which corresponds to the rational transfer function
%
%                 b[0] + b[1] z^-1 + ... + b[M] z^-M
%       H(z) =  --------------------------------------
%                 a[0] + a[1] z^-1 + ... + a[N] z^-N
%
%   Zero initial conditions are assumed (x[n] = y[n] = 0 for n < 0). The
%   output has the same length and orientation as x (same convention as
%   MATLAB's filter(b, a, x)).
%
%   Direct-Form I means the feed-forward part (b, operating on past INPUTS)
%   and the feedback part (a, operating on past OUTPUTS) each keep their
%   own delay line -- here those delay lines are simply the already
%   available samples of x and y.
%
%   Inputs
%     b : numerator (feed-forward) coefficients  b[0..M]
%     a : denominator (feedback) coefficients    a[0..N], a[0] ~= 0
%     x : input signal (row or column vector)
%
%   Output
%     y : filtered signal, same size as x

    % ---- Input checks -------------------------------------------------
    if ~isvector(b) || ~isvector(a) || ~isvector(x)
        error('iir_filter:input', 'b, a and x must be vectors.');
    end
    if a(1) == 0
        error('iir_filter:a0', 'a(1) must be non-zero.');
    end

    in_size = size(x);

    % ---- Normalise by a[0] --------------------------------------------
    % Dividing every coefficient by a[0] makes the leading feedback
    % coefficient equal to 1, so the 1/a[0] factor disappears from the loop.
    % Row vectors are used so that b_seg * x_seg below is a dot product.
    b  = b(:).' / a(1);
    a  = a(:).' / a(1);
    xc = x(:);
    Nb = numel(b);
    Na = numel(a);
    Nx = numel(xc);

    y = zeros(Nx, 1);

    % ---- Sample-by-sample recursion -----------------------------------
    % An IIR filter cannot be vectorised over n: y[n] depends on y[n-1],
    % y[n-2], ..., which must be computed first. Only the inner sums over
    % the coefficients are vectorised (as dot products).
    for n = 1:Nx
        % Feed-forward part: SUM_{k=0}^{M} b[k] x[n-k]
        % Only the taps that reach back to n >= 1 exist (zero ICs).
        kmax = min(Nb, n);
        ff   = b(1:kmax) * xc(n:-1:n-kmax+1);

        % Feedback part: SUM_{m=1}^{N} a[m] y[n-m]
        mmax = min(Na, n);
        if mmax > 1
            fb = a(2:mmax) * y(n-1:-1:n-mmax+1);
        else
            fb = 0;
        end

        y(n) = ff - fb;   % a[0] = 1 after normalisation
    end

    % ---- Restore original orientation ---------------------------------
    y = reshape(y, in_size);
end