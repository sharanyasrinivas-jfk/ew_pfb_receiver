function [r, sigma2] = add_awgn(s, snr_db)
%ADD_AWGN Add complex circular AWGN to a signal at a specified SNR.
%
%   [R, SIGMA2] = ADD_AWGN(S, SNR_DB) computes the average power of the
%   active (non-zero) samples of S, derives the noise variance SIGMA2
%   required to hit the target SNR (in dB), generates complex Gaussian
%   noise, and returns the noisy signal R = S + W.

    active = abs(s) > 0;
    if ~any(active)
        Ps = mean(abs(s).^2);
    else
        Ps = mean(abs(s(active)).^2);
    end

    sigma2 = Ps / 10^(snr_db/10);

    w = sqrt(sigma2/2) * (randn(size(s)) + 1j*randn(size(s)));
    r = s + w;

end
