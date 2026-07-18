%MAIN Top-level script for the Channelized PFB EW Receiver simulation.
%
%   Design and Performance Analysis of a Channelized Polyphase Filter
%   Bank Based Electronic Warfare Receiver Under Barrage Jamming.
%
%   Running this script will:
%     1. Run the 9-test validation suite and abort if any test fails.
%     2. Run the full Monte Carlo simulation (300 trials/operating point,
%        7 SNR values x 3 JNR values = 12,600 total trials).
%     3. Generate all ten figures (Fig01-Fig10) into the figures/ folder.
%
%   For a quick smoke test instead of the full run, call:
%       performance_analysis(20)
%       plot_results
%
%   System parameters (see Appendix A of the design report):
%     fs = 100 MHz, NCPI = 100,000 samples (Np=10 pulses x Npri=10,000),
%     tau = 10 us, Tr = 100 us, f0 = 1 MHz, M = 32 channels,
%     NFFT_NC = 8192, NFFT_CH = 256, Pfa = 1e-6.

clear; clc;
addpath(genpath(pwd));

fprintf('=== Channelized PFB EW Receiver Simulation ===\n\n');

fprintf('Step 1: Running validation suite...\n');
ok = validation_suite();
if ~ok
    error('main:validationFailed', ...
        'Validation suite failed. Fix the failing module(s) before running the simulation.');
end

fprintf('Step 2: Running Monte Carlo performance analysis (this may take a while)...\n');
Ntrials = 300;
performance_analysis(Ntrials);

fprintf('Step 3: Generating figures...\n');
plot_results();

fprintf('\nDone. See pd_results.mat, degradation_results.mat, and figures/Fig01.png - Fig10.png.\n');
