function [detect_ch, channel_power_db, det_channel] = channelized_receiver(r)
%CHANNELIZED_RECEIVER 32-channel Polyphase Filter Bank (PFB) receiver.
%
%   [DETECT_CH, CHANNEL_POWER_DB, DET_CHANNEL] = CHANNELIZED_RECEIVER(R)
%   channelizes the received signal R into M = 32 uniformly spaced
%   sub-bands using a 256-tap Parks-McClellan prototype low-pass filter
%   and its polyphase decomposition, computes a 256-point FFT and power
%   spectrum in each sub-band, and applies an independent CA-CFAR
%   detector (Ng = 2, Nr = 16, Pfa = 1e-6) per channel.
%
%   DETECT_CH   - true if any channel declares a detection.
%   DET_CHANNEL - index (0-based) of the first channel that detects, or
%                 -1 if no channel detects.
%   CHANNEL_POWER_DB - [NFFT_CH x M] matrix of per-channel power spectra
%                 (dB), useful for the channel/waterfall plots.

    persistent h M L
    if isempty(h)
        M = 32;      % number of channels
        L = 256;     % prototype filter length (taps)

        % Parks-McClellan prototype low-pass filter, cutoff 0.9/M.
        fc = 0.9 / M;                 % 0.028125 (normalised to Nyquist = 1)
        f  = [0, fc, fc + 1/M, 1];
        a  = [1, 1, 0, 0];
        try
            h = firpm(L-1, f, a);
        catch
            h = fir1(L-1, fc);        % fallback if firpm unavailable
        end
    end

    Ng    = 8;   % see note in non_channelized_receiver.m
    Nr    = 16;
    alpha = cfar_alpha(2*Nr, 1e-6);
    NFFT_ch = 256;

    % Only NFFT_ch*M raw samples are needed to produce NFFT_ch decimated
    % samples per channel; truncating here (rather than processing the
    % full received-signal buffer) avoids a large amount of unnecessary
    % computation with no effect on the result.
    Nneeded = NFFT_ch * M;
    N = min(Nneeded, length(r));
    r = r(1:N);
    n = (0:N-1).';

    detect_ch   = false;
    det_channel = -1;
    channel_power_db = zeros(NFFT_ch, M);

    for k = 0:M-1
        % Down-convert channel k to baseband, apply the prototype
        % low-pass filter, then decimate by M. By the Equivalency
        % Theorem this reproduces exactly the same per-channel signal
        % that the polyphase/DFT structure computes, but is expressed
        % directly (mix -> filter -> decimate) rather than via the
        % commutator + branch-filter + DFT factorisation.
        mixed    = r .* exp(-1j*2*pi*k*n/M);
        filtered = filter(h, 1, mixed);
        decimated = filtered(1:M:end);

        nAvail = min(NFFT_ch, length(decimated));
        zk = decimated(1:nAvail);
        if nAvail < NFFT_ch
            zk(end+1:NFFT_ch, 1) = 0;
        end

        Xk = fft(zk, NFFT_ch);
        Sk = abs(Xk).^2 / NFFT_ch;

        [dmask, ~] = cfar_detector(Sk, Ng, Nr, alpha);
        channel_power_db(:, k+1) = 10*log10(Sk + eps);

        if any(dmask)
            detect_ch = true;
            if det_channel == -1
                det_channel = k;   % 0-indexed channel
            end
        end
    end

end
