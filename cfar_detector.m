function [detect_mask, thresh] = cfar_detector(S, Ng, Nr, alpha)
%CFAR_DETECTOR Cell-Averaging Constant False Alarm Rate detector.
%
%   [DETECT_MASK, THRESH] = CFAR_DETECTOR(S, NG, NR, ALPHA) applies a 1-D
%   CA-CFAR detector to the power spectrum S (a column vector). For each
%   cell under test, the local noise power is estimated by averaging
%   2*NR reference cells (NR leading, NR lagging), separated from the
%   cell under test by NG guard cells on each side. The spectrum is
%   treated as circular (wrap-around), which is appropriate for an FFT
%   bin index. The detection threshold is THRESH = ALPHA .* Pn_hat, and
%   DETECT_MASK(k) is true when S(k) exceeds THRESH(k).
%
%   The threshold multiplier ALPHA that gives a desired per-cell false
%   alarm probability Pfa, for N = 2*NR total reference cells and
%   exponentially distributed power samples, is
%
%       alpha = N * (Pfa^(-1/N) - 1)
%
%   For N = 32 and Pfa = 1e-6, alpha ~= 17.2776 (see cfar_alpha.m).

    S = S(:);
    N = length(S);
    P = Ng + Nr;                 % half-width of the full reference+guard window
    W_big   = 2*P + 1;           % full window including CUT, guards, and refs
    W_guard = 2*Ng + 1;          % guard window including CUT

    % Circular padding so that reference cells wrap around the spectrum.
    Spad = [S(end-P+1:end); S; S(1:P)];
    csum = cumsum([0; Spad]);

    % Sum over the full window (CUT + guards + references), for each k.
    bigsum = csum((1:N).' + W_big) - csum((1:N).');

    % Sum over the guard window (CUT + guards only), for each k.
    % Guard window starts at padded index (k + P - Ng).
    guardStart = (1:N).' + P - Ng;
    guardsum = csum(guardStart + W_guard) - csum(guardStart);

    ref_sum = bigsum - guardsum;
    Pn_hat  = ref_sum / (2*Nr);

    thresh = alpha * Pn_hat;
    detect_mask = S > thresh;

end
