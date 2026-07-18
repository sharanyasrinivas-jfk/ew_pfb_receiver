function performance_analysis(Ntrials)
%PERFORMANCE_ANALYSIS Monte Carlo comparison of the NC and PFB receivers.
%
%   PERFORMANCE_ANALYSIS(NTRIALS) runs NTRIALS independent trials (default
%   300) at every combination of SNR in {-10,-5,0,5,10,15,20} dB and JNR
%   in {0,10,20} dB, records the detection outcome of both the
%   non-channelized (NC) and channelized PFB (CH) receivers, and
%   estimates the probability of detection Pd and its 95% binomial
%   confidence interval at each operating point. Results are saved to
%   pd_results.mat and degradation_results.mat in the current folder.

    if nargin < 1 || isempty(Ntrials)
        Ntrials = 300;
    end

    rng(42);   % fixed seed for reproducibility

    SNR_list = -10:5:20;      % dB
    JNR_list = [0, 10, 20];   % dB

    nS = length(SNR_list);
    nJ = length(JNR_list);

    Pd_nc  = zeros(nS, nJ);
    Pd_ch  = zeros(nS, nJ);
    CI_nc  = zeros(nS, nJ);
    CI_ch  = zeros(nS, nJ);

    fs = 100e6;

    for jIdx = 1:nJ
        jnr = JNR_list(jIdx);
        for sIdx = 1:nS
            snr = SNR_list(sIdx);

            det_nc_count = 0;
            det_ch_count = 0;

            for trial = 1:Ntrials
                s = signal_generation();
                [noisy, sigma2] = add_awgn(s, snr);
                if jnr == 0
                    r = noisy;   % no jammer (still passes through the pipeline unchanged)
                else
                    r = generate_barrage_jammer(noisy, jnr, fs, length(noisy), sigma2);
                end

                detect_nc = non_channelized_receiver(r);
                detect_ch = channelized_receiver(r);

                det_nc_count = det_nc_count + detect_nc;
                det_ch_count = det_ch_count + detect_ch;
            end

            Pd_nc(sIdx, jIdx) = det_nc_count / Ntrials;
            Pd_ch(sIdx, jIdx) = det_ch_count / Ntrials;

            CI_nc(sIdx, jIdx) = 1.96*sqrt(Pd_nc(sIdx,jIdx)*(1-Pd_nc(sIdx,jIdx))/Ntrials);
            CI_ch(sIdx, jIdx) = 1.96*sqrt(Pd_ch(sIdx,jIdx)*(1-Pd_ch(sIdx,jIdx))/Ntrials);

            fprintf('SNR=%3d dB, JNR=%2d dB: NC Pd=%.4f, CH Pd=%.4f\n', ...
                snr, jnr, Pd_nc(sIdx,jIdx), Pd_ch(sIdx,jIdx));
        end
    end

    save('pd_results.mat', 'SNR_list', 'JNR_list', 'Pd_nc', 'Pd_ch', 'CI_nc', 'CI_ch', 'Ntrials');

    % Theoretical / measured SNR degradation vs JNR (for Figure 9).
    M  = 32;
    Br = 100e6;
    Bj = 50e6;
    K  = Bj / (Br/M);          % channels affected by the jammer (16)
    S_dB = 10*log10(K);        % theoretical channelized suppression (~12 dB)

    JNR_fine   = 0:1:30;
    NC_theory  = JNR_fine;                       % 1 dB SNR loss per 1 dB JNR
    CH_theory  = max(JNR_fine - S_dB, 0);        % suppressed by S_dB, floored at 0

    save('degradation_results.mat', 'JNR_fine', 'NC_theory', 'CH_theory', 'S_dB', 'K');

    fprintf('\nMonte Carlo simulation complete. Results saved to pd_results.mat and degradation_results.mat.\n');

end
