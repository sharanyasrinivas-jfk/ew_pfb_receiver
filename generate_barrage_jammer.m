function r = generate_barrage_jammer(r_in, jnr_db, fs, N, sigma2)
%GENERATE_BARRAGE_JAMMER Add a band-limited barrage (noise) jammer.
%
%   R = GENERATE_BARRAGE_JAMMER(R_IN, JNR_DB, FS, N) adds a wideband
%   barrage jammer occupying Bj = 50 MHz (half of the 100 MHz receiver
%   bandwidth), centred at baseband, to the noisy received signal R_IN
%   of length N sampled at FS. The jammer power is scaled to hit the
%   requested jammer-to-noise ratio JNR_DB relative to the thermal noise
%   floor.
%
%   R = GENERATE_BARRAGE_JAMMER(R_IN, JNR_DB, FS, N, SIGMA2) uses the
%   supplied noise variance SIGMA2 (from ADD_AWGN) directly, which is the
%   exact behaviour used internally by the Monte Carlo engine. When
%   SIGMA2 is omitted it is robustly estimated from R_IN using the median
%   power (valid because the radar pulse train has only a 10% duty
%   cycle, so the median sample is dominated by the noise floor).

    if nargin < 5 || isempty(sigma2)
        sigma2 = median(abs(r_in).^2);
    end

    Bj = 50e6;   % barrage jammer bandwidth (Hz) - half of the 100 MHz receiver band
    fc = 25e6;   % jammer band centre ("passband 25 +/- 25 MHz" -> spans 0 to 50 MHz)

    % Full-band complex circular Gaussian noise.
    j_full = randn(N, 1) + 1j*randn(N, 1);

    % Band-limit to +/- Bj/2 about DC with a real FIR lowpass filter, then
    % frequency-shift the result up by fc so the occupied band becomes
    % [0, Bj] (one-sided), matching the report's "passband 25 +/- 25 MHz"
    % description. This places the jammer over 16 of the 32 PFB channels
    % (Channels 0-15), with the signal (f0 = 1 MHz, Channel 0) inside the
    % jammed region but receiving only 1/16 of the total jammer power.
    Wn = (Bj/2) / (fs/2);
    Wn = min(max(Wn, 1e-3), 0.999);
    h  = fir1(128, Wn, 'low');
    n  = (0:N-1).';
    j_filtered = filter(h, 1, j_full) .* exp(1j*2*pi*fc*n/fs);

    % Raw jammer power after filtering.
    Pj_raw = mean(abs(j_filtered).^2);

    % Target jammer power to achieve the requested JNR relative to sigma2.
    Pj_target = sigma2 * 10^(jnr_db/10);

    j_scaled = j_filtered * sqrt(Pj_target / Pj_raw);

    r = r_in + j_scaled;

end
