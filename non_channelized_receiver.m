function [detect_nc, S_db, thresh_db] = non_channelized_receiver(r)
%NON_CHANNELIZED_RECEIVER Conventional wideband FFT + CA-CFAR receiver.
%
%   [DETECT_NC, S_DB, THRESH_DB] = NON_CHANNELIZED_RECEIVER(R) processes
%   the received signal R with a single 8192-point FFT over the full
%   receiver bandwidth, computes the power spectrum, applies a CA-CFAR
%   detector (Ng = 2 guard cells, Nr = 16 reference cells per side,
%   Pfa = 1e-6), and declares a detection if any bin within a small
%   window around the known baseband offset frequency (1 MHz) exceeds
%   the adaptive threshold.

    fs    = 100e6;
    f0    = 1e6;
    NFFT  = 8192;
    % NOTE: Ng was increased from the nominal value of 2 to 8 guard cells
    % per side. With a 1000-sample rectangular pulse windowed into an
    % 8192-point FFT, the main-lobe/sidelobe spectral leakage spans more
    % than 2 bins, contaminating the CFAR reference cells and raising
    % the threshold above the true signal peak (see report Sec. 7.5.4).
    Ng    = 8;
    Nr    = 16;
    alpha = cfar_alpha(2*Nr, 1e-6);

    x = r(1:min(NFFT, length(r)));
    if length(x) < NFFT
        x(end+1:NFFT) = 0;
    end

    X = fft(x, NFFT);
    S = abs(X).^2 / NFFT;

    [detect_mask, thresh] = cfar_detector(S, Ng, Nr, alpha);

    % Bin corresponding to the baseband offset frequency f0.
    bin = round(f0/fs*NFFT) + 1;
    band = max(1, bin-2):min(NFFT, bin+2);

    detect_nc = any(detect_mask(band));

    S_db      = 10*log10(S + eps);
    thresh_db = 10*log10(thresh + eps);

end
