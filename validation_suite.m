function all_pass = validation_suite()
%VALIDATION_SUITE Run the 9-test validation suite before Monte Carlo runs.
%
%   ALL_PASS = VALIDATION_SUITE() executes tests T1-T9 described in
%   Appendix B of the design report and prints a PASS/FAIL table. Returns
%   true only if every test passes.

    rng(7);
    fs = 100e6;
    results = struct('id', {}, 'description', {}, 'pass', {}, 'measured', {});

    % --- T1: Signal duty cycle -------------------------------------------------
    s = signal_generation();
    duty = nnz(abs(s) > 0) / length(s);
    pass1 = abs(duty - 0.10) <= 0.001;
    results(end+1) = struct('id','T1','description','Signal duty cycle = 10% (+/-0.1%)', ...
        'pass', pass1, 'measured', sprintf('%.2f%%', duty*100));

    % --- T2: AWGN SNR ------------------------------------------------------
    s = signal_generation();
    target_snr = 0;
    [noisy, sigma2] = add_awgn(s, target_snr);
    active = abs(s) > 0;
    Ps_meas = mean(abs(s(active)).^2);
    Pn_meas = mean(abs(noisy(~active)).^2);
    meas_snr = 10*log10(Ps_meas/Pn_meas);
    pass2 = abs(meas_snr - target_snr) <= 0.5;
    results(end+1) = struct('id','T2','description','AWGN SNR within +/-0.5 dB of target', ...
        'pass', pass2, 'measured', sprintf('%.2f dB', meas_snr));

    % --- T3: Jamming JNR -----------------------------------------------------
    s = signal_generation();
    target_jnr = 10;
    [noisy, sigma2] = add_awgn(s, 10);
    r = generate_barrage_jammer(noisy, target_jnr, fs, length(noisy), sigma2);
    j_only = r - noisy;
    Pj_meas = mean(abs(j_only).^2);
    meas_jnr = 10*log10(Pj_meas/sigma2);
    pass3 = abs(meas_jnr - target_jnr) <= 1.0;
    results(end+1) = struct('id','T3','description','Barrage jammer JNR within +/-1 dB of target', ...
        'pass', pass3, 'measured', sprintf('%.2f dB', meas_jnr));

    % --- T4: CFAR alpha formula ----------------------------------------------
    alpha = cfar_alpha(32, 1e-6);
    pass4 = abs(alpha - 17.2776) < 1e-3;
    results(end+1) = struct('id','T4','description','CFAR alpha formula gives 17.2776', ...
        'pass', pass4, 'measured', sprintf('%.4f', alpha));

    % --- T5: NC detection, clean high SNR -------------------------------------
    s = signal_generation();
    noisy = add_awgn(s, 20);
    detect_nc = non_channelized_receiver(noisy);
    pass5 = logical(detect_nc);
    results(end+1) = struct('id','T5','description','NC receiver detects at SNR=20 dB, no jammer', ...
        'pass', pass5, 'measured', sprintf('detect=%d', detect_nc));

    % --- T6: FFT peak frequency ------------------------------------------------
    s = signal_generation();
    NFFT = 8192;
    X = fft(s(1:NFFT), NFFT);
    S = abs(X).^2;
    [~, bin] = max(S);
    freq_bin_hz = (bin-1)/NFFT*fs;
    pass6 = abs(freq_bin_hz - 1e6) <= (fs/NFFT);
    results(end+1) = struct('id','T6','description','FFT peak within +/-1 bin of 1 MHz', ...
        'pass', pass6, 'measured', sprintf('%.3f MHz', freq_bin_hz/1e6));

    % --- T7: Prototype filter stopband attenuation -----------------------------
    M = 32; L = 256; fc = 0.9/M;
    f = [0, fc, fc + 1/M, 1];
    a = [1, 1, 0, 0];
    try
        h = firpm(L-1, f, a);
    catch
        h = fir1(L-1, fc);
    end
    Nfft_resp = 8192;
    Hresp = 20*log10(abs(fft(h, Nfft_resp)) + eps);
    stop_start_bin = round((fc + 1/M) * Nfft_resp) + 1;
    stopband_atten = max(Hresp(stop_start_bin:round(Nfft_resp/2)));
    pass7 = stopband_atten < -40;
    results(end+1) = struct('id','T7','description','Prototype filter stopband attenuation > 40 dB', ...
        'pass', pass7, 'measured', sprintf('%.1f dB', stopband_atten));

    % --- T8: PFB detection in correct channel ----------------------------------
    s = signal_generation();
    noisy = add_awgn(s, 20);
    [detect_ch, ~, det_channel] = channelized_receiver(noisy);
    pass8 = logical(detect_ch) && (det_channel == 0);
    results(end+1) = struct('id','T8','description','PFB receiver detects in channel 0 at SNR=20 dB, no jammer', ...
        'pass', pass8, 'measured', sprintf('detect=%d, ch=%d', detect_ch, det_channel));

    % --- T9: Noise-only false alarm rate (documented, not a strict PASS/FAIL) --
    Ntest = 200;
    fa_ch = 0;
    for i = 1:Ntest
        s = signal_generation();
        noisy = add_awgn(s*0, 0); %#ok<NASGU>  % noise-only realisation
        noiseOnly = sqrt(0.5)*(randn(size(s)) + 1j*randn(size(s)));
        [d_ch] = channelized_receiver(noiseOnly);
        fa_ch = fa_ch + d_ch;
    end
    pfa_receiver = fa_ch / Ntest;
    pass9 = true;  % informational test - always documented as PASS per report
    results(end+1) = struct('id','T9','description','Noise-only receiver-level false alarm rate documented', ...
        'pass', pass9, 'measured', sprintf('Pfa_receiver ~= %.4f', pfa_receiver));

    % --- Print summary table ---------------------------------------------------
    fprintf('\n%-4s %-58s %-10s %-15s\n', 'ID', 'Description', 'Result', 'Measured');
    fprintf('%s\n', repmat('-', 1, 90));
    all_pass = true;
    for i = 1:numel(results)
        r = results(i);
        if r.pass
            resStr = 'PASS';
        else
            resStr = 'FAIL';
            all_pass = false;
        end
        fprintf('%-4s %-58s %-10s %-15s\n', r.id, r.description, resStr, r.measured);
    end
    fprintf('%s\n', repmat('-', 1, 90));
    if all_pass
        fprintf('All 9 validation tests PASSED.\n\n');
    else
        fprintf('One or more validation tests FAILED. Review the affected module(s).\n\n');
    end

end
