# Sample Results (Demo Run)

This folder contains example output from a demonstration run (30 Monte
Carlo trials/operating point, instead of the full 300) so you can see
what the pipeline produces without waiting for the full run. Regenerate
with:

```matlab
>> performance_analysis(30)   % or 300 for the full report-fidelity run
>> plot_results
```

Files:
- `figures/Fig01.png` ... `Fig10.png` - the ten report figures.
- `pd_results.mat` - probability-of-detection matrices + confidence intervals.
- `degradation_results.mat` - theoretical SNR degradation vs JNR data.
