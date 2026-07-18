function [s, fs] = signal_generation()
%SIGNAL_GENERATION Generate a complex-baseband pulsed radar signal.
%
%   [S, FS] = SIGNAL_GENERATION() returns the complex baseband pulse
%   train S sampled at FS = 100 MHz, comprising Np = 10 pulses of width
%   tau = 10 us, pulse repetition interval Tr = 100 us, and a baseband
%   offset frequency f0 = 1 MHz. The active (in-pulse) samples are
%   normalised to unit average power, matching the system parameters in
%   Appendix A of the design report.
%
%   Duty cycle D = tau/Tr = 10%.

    fs      = 100e6;    % sampling frequency (Hz)
    tau     = 10e-6;    % pulse width (s)
    Tr      = 100e-6;   % pulse repetition interval (s)
    Np      = 10;       % number of pulses per CPI
    f0      = 1e6;      % baseband offset frequency (Hz)

    Npri = round(Tr * fs);   % samples per PRI  (10,000)
    Ntau = round(tau * fs);  % samples per pulse (1,000)
    NCPI = Np * Npri;        % total samples in the CPI

    n = (0:NCPI-1).';

    % Pulse mask: first Ntau samples of every PRI are "on".
    pulse_mask = zeros(NCPI, 1);
    for k = 0:Np-1
        idx = k*Npri + (1:Ntau);
        pulse_mask(idx) = 1;
    end

    carrier = exp(1j*2*pi*f0*n/fs);
    s = pulse_mask .* carrier;

    % Normalise to unit average power over the active (pulse) samples.
    active_power = mean(abs(s(pulse_mask == 1)).^2);
    s = s / sqrt(active_power);

end
