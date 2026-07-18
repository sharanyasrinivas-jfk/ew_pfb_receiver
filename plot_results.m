function plot_results()
%PLOT_RESULTS Generate the ten figures (Fig01-Fig10) used in the report.
%
%   PLOT_RESULTS() reproduces, as closely as possible, the clean-signal,
%   noise, jamming, receiver-output, and Monte Carlo performance figures
%   described in Chapter 5 of the design report. If pd_results.mat /
%   degradation_results.mat are not present, PERFORMANCE_ANALYSIS is run
%   first (with a reduced trial count for speed).

    if ~exist('figures', 'dir')
        mkdir('figures');
    end

    fs = 100e6;
    rng(1);

    %% Fig01: Clean radar pulse train
    s = signal_generation();
    Nshow = 2000;
    t_us = (0:Nshow-1)/fs*1e6;
    fig = figure('Visible','off');
    plot(t_us, real(s(1:Nshow)), 'b'); hold on;
    plot(t_us, imag(s(1:Nshow)), 'r--');
    xlabel('Time (\mus)'); ylabel('Amplitude');
    title('Fig 1: Clean Radar Pulse Train (f_{offset} = 1 MHz)');
    legend('In-phase','Quadrature'); grid on;
    saveFig(fig, 'Fig01');

    %% Fig02: Signal + AWGN (SNR = 15 dB)
    noisy15 = add_awgn(s, 15);
    fig = figure('Visible','off');
    plot(t_us, real(noisy15(1:Nshow)));
    xlabel('Time (\mus)'); ylabel('Amplitude');
    title('Fig 2: Signal + AWGN (SNR = 15 dB)'); grid on;
    saveFig(fig, 'Fig02');

    %% Fig03: Signal + AWGN + Barrage Jamming (JNR = 20 dB)
    [noisy0, sigma2_0] = add_awgn(s, 15);
    jammed20 = generate_barrage_jammer(noisy0, 20, fs, length(noisy0), sigma2_0);
    fig = figure('Visible','off');
    plot(t_us, real(jammed20(1:Nshow)));
    xlabel('Time (\mus)'); ylabel('Amplitude');
    title('Fig 3: Signal + AWGN + Barrage Jamming (JNR = 20 dB)'); grid on;
    saveFig(fig, 'Fig03');

    %% Fig04: Frequency spectrum comparison
    NFFT = 8192;
    Sclean = 10*log10(abs(fft(s(1:NFFT))).^2/NFFT + eps);
    Snoisy = 10*log10(abs(fft(noisy0(1:NFFT))).^2/NFFT + eps);
    Sjam   = 10*log10(abs(fft(jammed20(1:NFFT))).^2/NFFT + eps);
    freq_MHz = (0:NFFT-1)/NFFT*fs/1e6;
    fig = figure('Visible','off');
    subplot(1,3,1); plot(freq_MHz(1:NFFT/2), Sclean(1:NFFT/2)); title('Clean'); xlabel('MHz'); ylabel('dB'); grid on;
    subplot(1,3,2); plot(freq_MHz(1:NFFT/2), Snoisy(1:NFFT/2)); title('+AWGN (15 dB)'); xlabel('MHz'); grid on;
    subplot(1,3,3); plot(freq_MHz(1:NFFT/2), Sjam(1:NFFT/2)); title('+Jamming (20 dB)'); xlabel('MHz'); grid on;
    safeSgtitle('Fig 4: Frequency Spectrum Comparison');
    saveFig(fig, 'Fig04');

    %% Fig05: Non-channelized receiver output (SNR=10, JNR=20)
    [noisy10, sigma2_10] = add_awgn(s, 10);
    jammed10_20 = generate_barrage_jammer(noisy10, 20, fs, length(noisy10), sigma2_10);
    [~, S_db, thresh_db] = non_channelized_receiver(jammed10_20);
    fig = figure('Visible','off');
    subplot(2,1,1);
    plot(freq_MHz(1:NFFT/2), S_db(1:NFFT/2)); hold on;
    plot(freq_MHz(1:NFFT/2), thresh_db(1:NFFT/2), 'r--');
    xlabel('Frequency (MHz)'); ylabel('Power (dB)');
    legend('Spectrum','CFAR threshold'); title('NC Receiver: FFT Spectrum + CFAR Threshold'); grid on;
    subplot(2,1,2);
    plot((0:length(jammed10_20)-1)/fs*1e6, abs(jammed10_20).^2);
    xlabel('Time (\mus)'); ylabel('Power'); title('Time-Domain Power'); grid on;
    safeSgtitle('Fig 5: Non-Channelized Receiver Output (SNR=10dB, JNR=20dB)');
    saveFig(fig, 'Fig05');

    %% Fig06: Channelized receiver waterfall
    [~, chan_power_db, det_channel] = channelized_receiver(jammed10_20);
    fig = figure('Visible','off');
    subplot(2,1,1);
    bar(0:31, mean(chan_power_db,1));
    xlabel('Channel Index'); ylabel('Mean Power (dB)');
    title('32-Channel Power Distribution'); grid on;
    subplot(2,1,2);
    imagesc(chan_power_db.'); axis xy;
    xlabel('FFT bin (time-frequency index)'); ylabel('Channel Index');
    title(sprintf('Channelized Waterfall (detected channel = %d)', det_channel));
    colorbar; colormap(jet);
    safeSgtitle('Fig 6: Channelized PFB Receiver - Channel Power / Waterfall');
    saveFig(fig, 'Fig06');

    %% Load or compute Monte Carlo results for Fig 7-9
    if ~exist('pd_results.mat', 'file')
        fprintf('pd_results.mat not found - running a quick Monte Carlo pass (50 trials/point)...\n');
        performance_analysis(50);
    end
    R = load('pd_results.mat');
    SNR_list = R.SNR_list; JNR_list = R.JNR_list;
    Pd_nc = R.Pd_nc; Pd_ch = R.Pd_ch; CI_nc = R.CI_nc; CI_ch = R.CI_ch;

    %% Fig07: Pd vs SNR, no jamming (JNR = 0 dB)
    jIdx0 = find(JNR_list == 0, 1);
    fig = figure('Visible','off');
    errorbar(SNR_list, Pd_ch(:,jIdx0), CI_ch(:,jIdx0), 'r-o'); hold on;
    errorbar(SNR_list, Pd_nc(:,jIdx0), CI_nc(:,jIdx0), 'b-s');
    xlabel('SNR (dB)'); ylabel('Probability of Detection');
    legend('Channelized (PFB)','Non-Channelized','Location','southeast');
    title('Fig 7: P_d vs SNR - No Jamming (JNR = 0 dB)'); grid on; ylim([0 1.05]);
    saveFig(fig, 'Fig07');

    %% Fig08: Pd vs SNR under jamming (JNR = 10, 20 dB)
    fig = figure('Visible','off');
    subplot(1,2,1);
    for jnrVal = [10 20]
        jIdx = find(JNR_list == jnrVal, 1);
        if ~isempty(jIdx)
            plot(SNR_list, Pd_nc(:,jIdx), '-o', 'DisplayName', sprintf('JNR=%d dB', jnrVal)); hold on;
        end
    end
    xlabel('SNR (dB)'); ylabel('P_d'); title('Non-Channelized'); legend show; grid on; ylim([0 1.05]);
    subplot(1,2,2);
    for jnrVal = [10 20]
        jIdx = find(JNR_list == jnrVal, 1);
        if ~isempty(jIdx)
            plot(SNR_list, Pd_ch(:,jIdx), '-o', 'DisplayName', sprintf('JNR=%d dB', jnrVal)); hold on;
        end
    end
    xlabel('SNR (dB)'); ylabel('P_d'); title('Channelized (PFB)'); legend show; grid on; ylim([0 1.05]);
    safeSgtitle('Fig 8: P_d vs SNR Under Barrage Jamming');
    saveFig(fig, 'Fig08');

    %% Fig09: SNR degradation vs JNR (theoretical comparison)
    D = load('degradation_results.mat');
    fig = figure('Visible','off');
    plot(D.JNR_fine, D.NC_theory, 'b-', 'DisplayName', 'NC Theory'); hold on;
    plot(D.JNR_fine, D.CH_theory, 'r-', 'DisplayName', 'CH Theory (ideal PFB)');
    xlabel('JNR (dB)'); ylabel('SNR Degradation (dB)');
    title(sprintf('Fig 9: SNR Degradation vs JNR (Theoretical, K=%d, S=%.1f dB)', D.K, D.S_dB));
    legend show; grid on;
    saveFig(fig, 'Fig09');

    %% Fig10: System architecture diagram
    fig = figure('Visible','off'); hold on; axis off;
    xlim([0 10]); ylim([0 10]);
    title('Fig 10: System Architecture - Non-Channelized vs Channelized PFB Receiver');

    drawBlock(0.5, 7.5, 3, 1.2, 'Input r[n]  (0-100 MHz)');
    drawBlock(4.5, 8.5, 4.5, 1, '8192-pt FFT');
    drawBlock(4.5, 7.0, 4.5, 1, 'CA-CFAR (full band)');
    arrow(3.5, 8.1, 4.5, 9.0); arrow(6.75, 8.5, 6.75, 8.0);

    drawBlock(4.5, 4.5, 4.5, 1, '256-tap Polyphase Filter Bank (M=32)');
    drawBlock(4.5, 3.0, 4.5, 1, '32 x [256-pt FFT + CA-CFAR]');
    arrow(3.5, 7.9, 4.5, 5.0); arrow(6.75, 4.5, 6.75, 4.0);

    text(0.6, 1.0, 'Jammer (50 MHz) contaminates K=16 of 32 channels -> 12 dB suppression in the signal channel', ...
        'FontSize', 9);

    saveFig(fig, 'Fig10');

    fprintf('All figures saved to the "figures" directory.\n');

end

% ------------------------------------------------------------------------
function saveFig(fig, name)
    outPath = fullfile('figures', [name '.png']);
    saveas(fig, outPath);
    close(fig);
end

function drawBlock(x, y, w, h, label)
    rectangle('Position', [x y w h], 'FaceColor', [0.85 0.9 1]);
    text(x + w/2, y + h/2, label, 'HorizontalAlignment', 'center', 'FontSize', 8);
end

function arrow(x1, y1, x2, y2)
    plot([x1 x2], [y1 y2], 'k-');
end

function safeSgtitle(str)
    % sgtitle() is MATLAB-only (R2018b+); fall back gracefully elsewhere.
    if exist('sgtitle', 'file') || exist('sgtitle', 'builtin')
        sgtitle(str);
    else
        try
            suptitle(str); %#ok<*SPRINTFN> % Octave / older MATLAB
        catch
            annotation('textbox', [0 0.95 1 0.05], 'String', str, ...
                'EdgeColor', 'none', 'HorizontalAlignment', 'center', ...
                'FontWeight', 'bold');
        end
    end
end
