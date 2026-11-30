| Test | Reference | Calibration | A | B | F1 diff (A-B) | 95% CI | p | Cells | Criterion | Outcome |
|---|---|---|---|---|---|---|---|---|---|---|
| P1 | stream baseline (B=10) | validation | Z-MEWMA multi n=1 | QAE L=1 | +0.006 | [-0.020, +0.033] | 7.1e-01 | 55 | lower CI bound > 0 | NOT SUPPORTED |
| P1b | stream baseline (B=10) | validation | Z-MEWMA multi n=1 | QAE L=3 | +0.018 | [-0.010, +0.045] | 1.0e-01 | 55 | lower CI bound > 0 | NOT SUPPORTED |
| P2 | stream baseline (B=10) | validation | Z-MEWMA multi n=16 | Classical MEWMA multi | +0.004 | [-0.007, +0.015] | 4.1e-01 | 55 | lower CI bound > -0.02 | SUPPORTED |
| P3 | stream baseline (B=10) | validation | Z-MEWMA multi n=1 | Z-T2->CUSUM n=1 | +0.555 | [+0.461, +0.646] | 5.9e-10 | 55 | mean > 0.10 and lower CI bound > 0 | SUPPORTED |
| P5 | stream baseline (B=10) | validation | Z-MEWMA multi n=16 | Classical T2->CUSUM | -0.002 | [-0.020, +0.017] | 6.6e-01 | 55 | lower CI bound > -0.02 | SUPPORTED |
| T1 | stream baseline (B=10) | validation | ZX-MEWMA multi n=8+8 | Z-MEWMA multi n=16 | +0.006 | [-0.006, +0.020] | 4.5e-01 | 55 | lower CI bound > 0 | NOT SUPPORTED |
| T2 | stream baseline (B=10) | validation | ZX-MEWMA multi n=8+8 | Classical two-moment MEWMA multi | -0.010 | [-0.022, +0.001] | 8.8e-02 | 55 | lower CI bound > -0.02 | NOT SUPPORTED |
| T3 | stream baseline (B=10) | validation | ZX-MEWMA multi n=8+8 | Classical T2->CUSUM | +0.005 | [-0.014, +0.026] | 9.0e-01 | 55 | lower CI bound > -0.02 | SUPPORTED |
| T4 | stream baseline (B=10) | validation | ZX-MEWMA multi n=1+1 | ZX-T2->CUSUM n=1+1 | -0.001 | [-0.015, +0.015] | 6.4e-01 | 55 | mean > 0.10 and lower CI bound > 0 | NOT SUPPORTED |
| E1 (confirmatory on PAMAP2 only) | stream baseline (B=10) | validation | ZX-T2->CUSUM n=1+1 | QAE L=1 | +0.014 | [-0.014, +0.046] | 6.4e-01 | 55 | lower CI bound > -0.02 | SUPPORTED |
| E2 (confirmatory on PAMAP2 only) | stream baseline (B=10) | validation | ZX-T2->CUSUM n=1+1 | ZX-MEWMA multi n=1+1 | +0.001 | [-0.015, +0.015] | 6.4e-01 | 55 | lower CI bound > 0 | NOT SUPPORTED |
| Z+X per-window 2 shots vs classical per-window score | stream baseline (B=10) | validation | ZX-T2->CUSUM n=1+1 | Classical T2->CUSUM | -0.017 | [-0.032, -0.002] | 4.5e-02 | 55 | reported | - |
| Z+X per-window 2 shots vs classical AE | stream baseline (B=10) | validation | ZX-T2->CUSUM n=1+1 | AE h=1 | -0.037 | [-0.060, -0.017] | 2.8e-03 | 55 | reported | - |
| Z+X per-window 2 shots vs QAE L=1 at 16 shots | stream baseline (B=10) | validation | ZX-T2->CUSUM n=1+1 | QAE L=1 shots=16 | +0.018 | [-0.009, +0.051] | 7.1e-01 | 55 | reported | - |
| Z+X per-window 2 shots vs QAE L=3 at infinite shots | stream baseline (B=10) | validation | ZX-T2->CUSUM n=1+1 | QAE L=3 | +0.026 | [-0.005, +0.059] | 6.8e-02 | 55 | reported | - |
| Z 1 shot vs QAE L=1 at 1 shot | stream baseline (B=10) | validation | Z-MEWMA multi n=1 | QAE L=1 shots=1 | +0.148 | [+0.114, +0.183] | 4.2e-10 | 55 | reported | - |
| Z 1 shot vs QAE L=3 at 1 shot | stream baseline (B=10) | validation | Z-MEWMA multi n=1 | QAE L=3 shots=1 | +0.106 | [+0.075, +0.139] | 1.3e-07 | 55 | reported | - |
| Z 16 shots vs QAE L=1 at 16 shots | stream baseline (B=10) | validation | Z-MEWMA multi n=16 | QAE L=1 shots=16 | +0.034 | [+0.002, +0.069] | 4.1e-01 | 55 | reported | - |
| Z 16 shots vs QAE L=3 at 16 shots | stream baseline (B=10) | validation | Z-MEWMA multi n=16 | QAE L=3 shots=16 | +0.039 | [+0.007, +0.075] | 5.6e-02 | 55 | reported | - |
| Z+X 16 shots vs QAE L=1 at 16 shots | stream baseline (B=10) | validation | ZX-MEWMA multi n=8+8 | QAE L=1 shots=16 | +0.040 | [+0.008, +0.077] | 7.8e-02 | 55 | reported | - |
| Z+X 16 shots vs QAE L=3 at 16 shots | stream baseline (B=10) | validation | ZX-MEWMA multi n=8+8 | QAE L=3 shots=16 | +0.045 | [+0.014, +0.079] | 1.4e-02 | 55 | reported | - |
| Z+X 16 shots vs QAE L=1 at infinite shots | stream baseline (B=10) | validation | ZX-MEWMA multi n=8+8 | QAE L=1 | +0.036 | [+0.005, +0.069] | 1.4e-01 | 55 | reported | - |
| Z+X 16 shots vs QAE L=3 at infinite shots | stream baseline (B=10) | validation | ZX-MEWMA multi n=8+8 | QAE L=3 | +0.048 | [+0.015, +0.083] | 2.7e-02 | 55 | reported | - |
| Z+X 2 shots vs QAE L=1 at infinite shots | stream baseline (B=10) | validation | ZX-MEWMA multi n=1+1 | QAE L=1 | +0.013 | [-0.010, +0.040] | 6.1e-01 | 55 | reported | - |
| Z+X 2 shots vs Z 2 shots | stream baseline (B=10) | validation | ZX-MEWMA multi n=1+1 | Z-MEWMA multi n=2 | -0.026 | [-0.061, +0.002] | 2.4e-01 | 55 | reported | - |
| Z+X readout error, 16 shots | stream baseline (B=10) | validation | ZX-MEWMA multi n=8+8 + readout error | ZX-MEWMA multi n=8+8 | +0.009 | [-0.003, +0.022] | 1.9e-01 | 55 | reported | - |
| Z readout error, 16 shots | stream baseline (B=10) | validation | Z-MEWMA multi n=16 + readout error | Z-MEWMA multi n=16 | +0.007 | [-0.001, +0.014] | 1.1e-01 | 55 | reported | - |
| classical two-moment chart vs classical chart | stream baseline (B=10) | validation | Classical two-moment MEWMA multi | Classical MEWMA multi | +0.021 | [+0.004, +0.041] | 1.7e-02 | 55 | reported | - |
| classical chart vs per-window score | stream baseline (B=10) | validation | Classical MEWMA multi | Classical T2->CUSUM | -0.006 | [-0.021, +0.010] | 4.8e-01 | 55 | reported | - |
| Z+X 16 shots vs classical AE | stream baseline (B=10) | validation | ZX-MEWMA multi n=8+8 | AE h=1 | -0.015 | [-0.032, +0.000] | 1.2e-01 | 55 | reported | - |
| QAE L=1 vs matched AE | stream baseline (B=10) | validation | QAE L=1 | AE h=1 | -0.051 | [-0.093, -0.014] | 8.2e-02 | 55 | reported | - |
| P1 | stream baseline (B=10) | matched false alarms (test units) | Z-MEWMA multi n=1 | QAE L=1 | +0.052 | [+0.014, +0.092] | 3.8e-02 | 55 | lower CI bound > 0 | SUPPORTED (secondary) |
| P1b | stream baseline (B=10) | matched false alarms (test units) | Z-MEWMA multi n=1 | QAE L=3 | +0.115 | [+0.057, +0.175] | 1.6e-03 | 55 | lower CI bound > 0 | SUPPORTED (secondary) |
| P2 | stream baseline (B=10) | matched false alarms (test units) | Z-MEWMA multi n=16 | Classical MEWMA multi | -0.018 | [-0.030, -0.006] | 8.1e-03 | 55 | lower CI bound > -0.02 | NOT SUPPORTED (secondary) |
| P3 | stream baseline (B=10) | matched false alarms (test units) | Z-MEWMA multi n=1 | Z-T2->CUSUM n=1 | +0.572 | [+0.474, +0.669] | 8.2e-10 | 55 | mean > 0.10 and lower CI bound > 0 | SUPPORTED (secondary) |
| P5 | stream baseline (B=10) | matched false alarms (test units) | Z-MEWMA multi n=16 | Classical T2->CUSUM | -0.016 | [-0.030, -0.002] | 5.4e-02 | 55 | lower CI bound > -0.02 | NOT SUPPORTED (secondary) |
| T1 | stream baseline (B=10) | matched false alarms (test units) | ZX-MEWMA multi n=8+8 | Z-MEWMA multi n=16 | +0.026 | [+0.013, +0.041] | 2.9e-04 | 55 | lower CI bound > 0 | SUPPORTED (secondary) |
| T2 | stream baseline (B=10) | matched false alarms (test units) | ZX-MEWMA multi n=8+8 | Classical two-moment MEWMA multi | +0.007 | [-0.000, +0.014] | 1.2e-01 | 55 | lower CI bound > -0.02 | SUPPORTED (secondary) |
| T3 | stream baseline (B=10) | matched false alarms (test units) | ZX-MEWMA multi n=8+8 | Classical T2->CUSUM | +0.011 | [-0.000, +0.023] | 1.2e-01 | 55 | lower CI bound > -0.02 | SUPPORTED (secondary) |
| T4 | stream baseline (B=10) | matched false alarms (test units) | ZX-MEWMA multi n=1+1 | ZX-T2->CUSUM n=1+1 | +0.003 | [-0.012, +0.017] | 1.9e-01 | 55 | mean > 0.10 and lower CI bound > 0 | NOT SUPPORTED (secondary) |
| E1 (confirmatory on PAMAP2 only) | stream baseline (B=10) | matched false alarms (test units) | ZX-T2->CUSUM n=1+1 | QAE L=1 | +0.056 | [+0.018, +0.099] | 1.6e-02 | 55 | lower CI bound > -0.02 | SUPPORTED (secondary) |
| E2 (confirmatory on PAMAP2 only) | stream baseline (B=10) | matched false alarms (test units) | ZX-T2->CUSUM n=1+1 | ZX-MEWMA multi n=1+1 | -0.003 | [-0.016, +0.011] | 1.9e-01 | 55 | lower CI bound > 0 | NOT SUPPORTED (secondary) |
| Z+X per-window 2 shots vs classical per-window score | stream baseline (B=10) | matched false alarms (test units) | ZX-T2->CUSUM n=1+1 | Classical T2->CUSUM | -0.034 | [-0.058, -0.014] | 2.1e-03 | 55 | reported | - |
| Z+X per-window 2 shots vs classical AE | stream baseline (B=10) | matched false alarms (test units) | ZX-T2->CUSUM n=1+1 | AE h=1 | -0.048 | [-0.072, -0.028] | 2.4e-05 | 55 | reported | - |
| Z+X per-window 2 shots vs QAE L=1 at 16 shots | stream baseline (B=10) | matched false alarms (test units) | ZX-T2->CUSUM n=1+1 | QAE L=1 shots=16 | +0.061 | [+0.014, +0.114] | 3.3e-02 | 55 | reported | - |
| Z+X per-window 2 shots vs QAE L=3 at infinite shots | stream baseline (B=10) | matched false alarms (test units) | ZX-T2->CUSUM n=1+1 | QAE L=3 | +0.120 | [+0.060, +0.185] | 1.3e-03 | 55 | reported | - |
| Z 1 shot vs QAE L=1 at 1 shot | stream baseline (B=10) | matched false alarms (test units) | Z-MEWMA multi n=1 | QAE L=1 shots=1 | +0.210 | [+0.165, +0.260] | 2.5e-10 | 55 | reported | - |
| Z 1 shot vs QAE L=3 at 1 shot | stream baseline (B=10) | matched false alarms (test units) | Z-MEWMA multi n=1 | QAE L=3 shots=1 | +0.207 | [+0.155, +0.262] | 9.3e-10 | 55 | reported | - |
| Z 16 shots vs QAE L=1 at 16 shots | stream baseline (B=10) | matched false alarms (test units) | Z-MEWMA multi n=16 | QAE L=1 shots=16 | +0.079 | [+0.041, +0.125] | 9.8e-05 | 55 | reported | - |
| Z 16 shots vs QAE L=3 at 16 shots | stream baseline (B=10) | matched false alarms (test units) | Z-MEWMA multi n=16 | QAE L=3 shots=16 | +0.122 | [+0.068, +0.180] | 6.1e-05 | 55 | reported | - |
| Z+X 16 shots vs QAE L=1 at 16 shots | stream baseline (B=10) | matched false alarms (test units) | ZX-MEWMA multi n=8+8 | QAE L=1 shots=16 | +0.106 | [+0.062, +0.156] | 4.9e-06 | 55 | reported | - |
| Z+X 16 shots vs QAE L=3 at 16 shots | stream baseline (B=10) | matched false alarms (test units) | ZX-MEWMA multi n=8+8 | QAE L=3 shots=16 | +0.148 | [+0.091, +0.212] | 1.9e-06 | 55 | reported | - |
| Z+X 16 shots vs QAE L=1 at infinite shots | stream baseline (B=10) | matched false alarms (test units) | ZX-MEWMA multi n=8+8 | QAE L=1 | +0.101 | [+0.063, +0.144] | 5.5e-06 | 55 | reported | - |
| Z+X 16 shots vs QAE L=3 at infinite shots | stream baseline (B=10) | matched false alarms (test units) | ZX-MEWMA multi n=8+8 | QAE L=3 | +0.164 | [+0.101, +0.236] | 5.2e-06 | 55 | reported | - |
| Z+X 2 shots vs QAE L=1 at infinite shots | stream baseline (B=10) | matched false alarms (test units) | ZX-MEWMA multi n=1+1 | QAE L=1 | +0.060 | [+0.025, +0.100] | 4.9e-03 | 55 | reported | - |
| Z+X 2 shots vs Z 2 shots | stream baseline (B=10) | matched false alarms (test units) | ZX-MEWMA multi n=1+1 | Z-MEWMA multi n=2 | -0.011 | [-0.033, +0.007] | 6.4e-01 | 55 | reported | - |
| Z+X readout error, 16 shots | stream baseline (B=10) | matched false alarms (test units) | ZX-MEWMA multi n=8+8 + readout error | ZX-MEWMA multi n=8+8 | -0.010 | [-0.019, -0.002] | 4.8e-02 | 55 | reported | - |
| Z readout error, 16 shots | stream baseline (B=10) | matched false alarms (test units) | Z-MEWMA multi n=16 + readout error | Z-MEWMA multi n=16 | +0.004 | [-0.004, +0.013] | 4.1e-01 | 55 | reported | - |
| classical two-moment chart vs classical chart | stream baseline (B=10) | matched false alarms (test units) | Classical two-moment MEWMA multi | Classical MEWMA multi | +0.002 | [-0.006, +0.011] | 1.0e+00 | 55 | reported | - |
| classical chart vs per-window score | stream baseline (B=10) | matched false alarms (test units) | Classical MEWMA multi | Classical T2->CUSUM | +0.002 | [-0.012, +0.016] | 7.3e-01 | 55 | reported | - |
| Z+X 16 shots vs classical AE | stream baseline (B=10) | matched false alarms (test units) | ZX-MEWMA multi n=8+8 | AE h=1 | -0.003 | [-0.011, +0.004] | 4.7e-01 | 55 | reported | - |
| QAE L=1 vs matched AE | stream baseline (B=10) | matched false alarms (test units) | QAE L=1 | AE h=1 | -0.105 | [-0.147, -0.066] | 5.6e-06 | 55 | reported | - |
| P1 | population reference (B=0) | validation | Z-MEWMA multi n=1 | QAE L=1 | +0.032 | [-0.033, +0.098] | 5.2e-01 | 55 | lower CI bound > 0 | NOT SUPPORTED (secondary) |
| P1b | population reference (B=0) | validation | Z-MEWMA multi n=1 | QAE L=3 | +0.108 | [+0.045, +0.176] | 3.4e-04 | 55 | lower CI bound > 0 | SUPPORTED (secondary) |
| P2 | population reference (B=0) | validation | Z-MEWMA multi n=16 | Classical MEWMA multi | -0.042 | [-0.070, -0.015] | 2.0e-03 | 55 | lower CI bound > -0.02 | NOT SUPPORTED (secondary) |
| P3 | population reference (B=0) | validation | Z-MEWMA multi n=1 | Z-T2->CUSUM n=1 | +0.123 | [+0.049, +0.204] | 5.8e-03 | 55 | mean > 0.10 and lower CI bound > 0 | SUPPORTED (secondary) |
| P5 | population reference (B=0) | validation | Z-MEWMA multi n=16 | Classical T2->CUSUM | -0.002 | [-0.032, +0.030] | 5.0e-01 | 55 | lower CI bound > -0.02 | NOT SUPPORTED (secondary) |
| T1 | population reference (B=0) | validation | ZX-MEWMA multi n=8+8 | Z-MEWMA multi n=16 | -0.022 | [-0.065, +0.015] | 4.8e-01 | 55 | lower CI bound > 0 | NOT SUPPORTED (secondary) |
| T2 | population reference (B=0) | validation | ZX-MEWMA multi n=8+8 | Classical two-moment MEWMA multi | +0.030 | [-0.002, +0.060] | 2.4e-02 | 55 | lower CI bound > -0.02 | SUPPORTED (secondary) |
| T3 | population reference (B=0) | validation | ZX-MEWMA multi n=8+8 | Classical T2->CUSUM | -0.024 | [-0.066, +0.016] | 1.7e-01 | 55 | lower CI bound > -0.02 | NOT SUPPORTED (secondary) |
| T4 | population reference (B=0) | validation | ZX-MEWMA multi n=1+1 | ZX-T2->CUSUM n=1+1 | +0.001 | [-0.023, +0.026] | 6.8e-01 | 55 | mean > 0.10 and lower CI bound > 0 | NOT SUPPORTED (secondary) |
| E1 (confirmatory on PAMAP2 only) | population reference (B=0) | validation | ZX-T2->CUSUM n=1+1 | QAE L=1 | +0.020 | [-0.032, +0.076] | 6.7e-01 | 55 | lower CI bound > -0.02 | NOT SUPPORTED (secondary) |
| E2 (confirmatory on PAMAP2 only) | population reference (B=0) | validation | ZX-T2->CUSUM n=1+1 | ZX-MEWMA multi n=1+1 | -0.001 | [-0.026, +0.022] | 6.8e-01 | 55 | lower CI bound > 0 | NOT SUPPORTED (secondary) |
| Z+X per-window 2 shots vs classical per-window score | population reference (B=0) | validation | ZX-T2->CUSUM n=1+1 | Classical T2->CUSUM | -0.055 | [-0.096, -0.016] | 2.7e-02 | 55 | reported | - |
| Z+X per-window 2 shots vs classical AE | population reference (B=0) | validation | ZX-T2->CUSUM n=1+1 | AE h=1 | -0.021 | [-0.074, +0.032] | 6.0e-01 | 55 | reported | - |
| Z+X per-window 2 shots vs QAE L=1 at 16 shots | population reference (B=0) | validation | ZX-T2->CUSUM n=1+1 | QAE L=1 shots=16 | +0.036 | [-0.012, +0.086] | 1.2e-01 | 55 | reported | - |
| Z+X per-window 2 shots vs QAE L=3 at infinite shots | population reference (B=0) | validation | ZX-T2->CUSUM n=1+1 | QAE L=3 | +0.097 | [+0.028, +0.167] | 5.2e-03 | 55 | reported | - |
| Z 1 shot vs QAE L=1 at 1 shot | population reference (B=0) | validation | Z-MEWMA multi n=1 | QAE L=1 shots=1 | +0.228 | [+0.162, +0.297] | 2.7e-07 | 55 | reported | - |
| Z 1 shot vs QAE L=3 at 1 shot | population reference (B=0) | validation | Z-MEWMA multi n=1 | QAE L=3 shots=1 | +0.078 | [+0.040, +0.116] | 1.6e-04 | 55 | reported | - |
| Z 16 shots vs QAE L=1 at 16 shots | population reference (B=0) | validation | Z-MEWMA multi n=16 | QAE L=1 shots=16 | +0.089 | [+0.027, +0.161] | 7.0e-02 | 55 | reported | - |
| Z 16 shots vs QAE L=3 at 16 shots | population reference (B=0) | validation | Z-MEWMA multi n=16 | QAE L=3 shots=16 | +0.120 | [+0.059, +0.185] | 8.9e-04 | 55 | reported | - |
| Z+X 16 shots vs QAE L=1 at 16 shots | population reference (B=0) | validation | ZX-MEWMA multi n=8+8 | QAE L=1 shots=16 | +0.067 | [+0.010, +0.127] | 3.4e-02 | 55 | reported | - |
| Z+X 16 shots vs QAE L=3 at 16 shots | population reference (B=0) | validation | ZX-MEWMA multi n=8+8 | QAE L=3 shots=16 | +0.098 | [+0.034, +0.161] | 2.1e-03 | 55 | reported | - |
| Z+X 16 shots vs QAE L=1 at infinite shots | population reference (B=0) | validation | ZX-MEWMA multi n=8+8 | QAE L=1 | +0.051 | [-0.000, +0.109] | 2.4e-01 | 55 | reported | - |
| Z+X 16 shots vs QAE L=3 at infinite shots | population reference (B=0) | validation | ZX-MEWMA multi n=8+8 | QAE L=3 | +0.128 | [+0.063, +0.191] | 1.2e-04 | 55 | reported | - |
| Z+X 2 shots vs QAE L=1 at infinite shots | population reference (B=0) | validation | ZX-MEWMA multi n=1+1 | QAE L=1 | +0.021 | [-0.024, +0.067] | 4.0e-01 | 55 | reported | - |
| Z+X 2 shots vs Z 2 shots | population reference (B=0) | validation | ZX-MEWMA multi n=1+1 | Z-MEWMA multi n=2 | -0.016 | [-0.054, +0.023] | 4.9e-01 | 55 | reported | - |
| Z+X readout error, 16 shots | population reference (B=0) | validation | ZX-MEWMA multi n=8+8 + readout error | ZX-MEWMA multi n=8+8 | +0.002 | [-0.014, +0.020] | 9.7e-01 | 55 | reported | - |
| Z readout error, 16 shots | population reference (B=0) | validation | Z-MEWMA multi n=16 + readout error | Z-MEWMA multi n=16 | -0.011 | [-0.034, +0.009] | 8.5e-01 | 55 | reported | - |
| classical two-moment chart vs classical chart | population reference (B=0) | validation | Classical two-moment MEWMA multi | Classical MEWMA multi | -0.095 | [-0.136, -0.055] | 8.7e-06 | 55 | reported | - |
| classical chart vs per-window score | population reference (B=0) | validation | Classical MEWMA multi | Classical T2->CUSUM | +0.041 | [+0.007, +0.078] | 1.8e-01 | 55 | reported | - |
| Z+X 16 shots vs classical AE | population reference (B=0) | validation | ZX-MEWMA multi n=8+8 | AE h=1 | +0.010 | [-0.034, +0.056] | 9.6e-01 | 55 | reported | - |
| QAE L=1 vs matched AE | population reference (B=0) | validation | QAE L=1 | AE h=1 | -0.041 | [-0.120, +0.028] | 8.4e-01 | 55 | reported | - |
| P4 | stream baseline vs population reference | validation | Z-MEWMA multi n=16 (B=10) | Z-MEWMA multi n=16 (B=0) | +0.229 | [+0.163, +0.298] | 1.8e-07 | 55 | lower CI bound > 0 | SUPPORTED |
| baseline effect | stream baseline vs population reference | validation | ZX-MEWMA multi n=8+8 (B=10) | ZX-MEWMA multi n=8+8 (B=0) | +0.257 | [+0.187, +0.333] | 1.3e-08 | 55 | reported | - |
| baseline effect | stream baseline vs population reference | validation | Z-MEWMA multi n=1 (B=10) | Z-MEWMA multi n=1 (B=0) | +0.247 | [+0.175, +0.326] | 1.7e-08 | 55 | reported | - |
| baseline effect | stream baseline vs population reference | validation | Classical MEWMA multi (B=10) | Classical MEWMA multi (B=0) | +0.182 | [+0.121, +0.248] | 2.5e-06 | 55 | reported | - |
| baseline effect | stream baseline vs population reference | validation | Classical T2->CUSUM (B=10) | Classical T2->CUSUM (B=0) | +0.229 | [+0.153, +0.311] | 6.8e-07 | 55 | reported | - |