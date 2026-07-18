# Design and Performance Analysis of a Channelized Polyphase Filter Bank Based Electronic Warfare Receiver Under Barrage Jamming

MATLAB implementation accompanying the design report of the same name
(Sharanya S., 2026). This project implements and compares two Electronic
Warfare (EW) receiver architectures under barrage jamming:

- A conventional **non-channelized** wideband receiver (single 8192-point
  FFT + CA-CFAR).
- A **32-channel Polyphase Filter Bank (PFB)** channelized receiver
  (256-tap prototype filter, per-channel 256-point FFT + CA-CFAR).

Detection performance is evaluated via Monte Carlo simulation (300 trials
per operating point) over SNR = −10:5:20 dB and JNR = {0, 10, 20} dB.

## Key result

At the most challenging operating point (SNR = 20 dB, JNR = 20 dB), the
channelized receiver is expected to substantially outperform the
non-channelized receiver, consistent with the theoretical jammer
suppression of

```
K = Bj / (Br/M) = 50 MHz / (100 MHz / 32) = 16
S = 10*log10(K) ~= 12 dB
```

## File structure

```
main.m                        - top-level script
signal_generation.m           - pulsed radar signal generator
add_awgn.m                    - AWGN addition
generate_barrage_jammer.m     - barrage jammer generator
non_channelized_receiver.m    - conventional FFT + CFAR receiver
channelized_receiver.m        - 32-channel PFB receiver
cfar_detector.m               - CA-CFAR detector core
cfar_alpha.m                  - CFAR threshold-multiplier helper
performance_analysis.m        - Monte Carlo simulation engine
plot_results.m                - generates Fig01-Fig10 into figures/
validation_suite.m            - 9-test validation suite (T1-T9)
figures/                      - generated output figures (PNG)
```

## Requirements

- MATLAB R2020a or later (tested against R2023a).
- Signal Processing Toolbox (`firpm`, `fir1`). If `firpm` is unavailable,
  `channelized_receiver.m` falls back automatically to `fir1`.

## Usage

```matlab
>> addpath(genpath(pwd))
>> validation_suite        % run the 9-test validation suite (should all PASS)
>> main                    % full pipeline: validation + 12,600-trial MC + figures
```

For a fast smoke test instead of the full 12,600-trial run:

```matlab
>> performance_analysis(20)   % 20 trials/operating point instead of 300
>> plot_results
```

To reproduce a single operating point directly:

```matlab
>> snr = 10; jnr = 20;
>> s  = signal_generation();
>> [noisy, sigma2] = add_awgn(s, snr);
>> jammed = generate_barrage_jammer(noisy, jnr, 100e6, length(noisy), sigma2);
>> detect_nc = non_channelized_receiver(jammed);
>> detect_ch = channelized_receiver(jammed);
>> fprintf('NC detection: %d, CH detection: %d\n', detect_nc, detect_ch);
```

## System parameters

| Parameter | Value |
|---|---|
| Sampling frequency `fs` | 100 MHz |
| Baseband offset `f0` | 1 MHz |
| Pulse width `tau` | 10 us |
| PRI `Tr` | 100 us |
| Pulses per CPI `Np` | 10 |
| NC FFT size | 8192 |
| Number of channels `M` | 32 |
| Per-channel FFT size | 256 |
| Prototype filter length | 256 taps |
| CFAR guard/reference cells | Ng=2, Nr=16 |
| CFAR per-cell Pfa | 1e-6 (alpha ~= 17.2776) |
| Jammer bandwidth `Bj` | 50 MHz |
| Monte Carlo trials/point | 300 |

## Notes on the reference design report

The original report's Appendix A lists `NCPI = 10,000 samples`, which is
inconsistent with its own stated parameters (`Np=10` pulses x `Tr=100 us`
@ `fs=100 MHz` implies `NCPI = 100,000` samples). This implementation uses
the physically consistent value (`NCPI = Np * Tr * fs = 100,000`), which
still yields the reported 10% duty cycle validated by test T1.

The CFAR guard-cell count was increased from the nominal `Ng=2` to `Ng=8`
per side; with a 1000-sample rectangular pulse windowed into an
8192-point FFT, spectral leakage from the pulse's own sidelobes
contaminates the immediately-adjacent reference cells at `Ng=2`, raising
the CFAR threshold above the true signal peak even at high SNR with no
jammer present (this is exactly the failure mode described in the
report's Sec. 7.5.4 troubleshooting note).

The barrage jammer is realised as a one-sided band from 0 to `Bj=50 MHz`
(matching the report's "passband 25 +/- 25 MHz" FIR design), which places
it over 16 of the 32 PFB channels (Channels 0-15). The radar signal
(`f0 = 1 MHz`) sits in Channel 0 - inside the jammed region, but
receiving only ~1/16 of the total jammer power, consistent with the
report's Sec. 8.2.2 discussion.

**Demo results shipped in this repo** (`pd_results.mat`, `figures/*.png`)
were generated with a reduced trial count (30 trials/operating point,
not the full 300) purely to keep the build fast; run `main` or
`performance_analysis(300)` yourself for the full-fidelity result. As
found and explicitly discussed in the report's own Sec. 8.5 ("Discussion
of Limitations"), this receiver comparison has two known asymmetries
that affect the *magnitude* (not the qualitative direction) of the
channelized receiver's advantage:

1. A per-channel coherent-integration/noise-bandwidth effect gives the
   channelized receiver a head start even with no jammer present
   (Sec. 8.5.3, "~15 dB SNR gain").
2. Because both receivers here use the *same* frequency resolution
   (`Delta_f = 12.207 kHz`, Appendix A), the theoretical 12 dB
   jammer-suppression figure from Sec. 1.3 (which assumes a
   total-power/energy-detector comparison) only partially manifests in
   an equally-fine-resolution FFT+CFAR implementation; the channelized
   receiver is measurably but not always dramatically more robust to
   jamming in this MATLAB/Octave build. Sec. 10 ("Future Work", item 1-2)
   already flags CFAR calibration and measured-vs-theoretical
   degradation as follow-on work.

## License

Provided for academic / research use.
