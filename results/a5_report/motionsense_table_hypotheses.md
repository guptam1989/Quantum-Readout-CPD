| Test | Reference | Calibration | A | B | F1 diff (A-B) | 95% CI | p | Cells | Criterion | Outcome |
|---|---|---|---|---|---|---|---|---|---|---|
| P1 | stream baseline (B=10) | validation | Z-MEWMA multi n=1 | QAE L=1 | -0.139 | [-0.211, -0.072] | 1.3e-04 | 25 | lower CI bound > 0 | NOT SUPPORTED |
| P1b | stream baseline (B=10) | validation | Z-MEWMA multi n=1 | QAE L=3 | -0.073 | [-0.162, -0.001] | 4.2e-02 | 25 | lower CI bound > 0 | NOT SUPPORTED |
| P2 | stream baseline (B=10) | validation | Z-MEWMA multi n=16 | Classical MEWMA multi | -0.014 | [-0.034, +0.002] | 3.6e-01 | 25 | lower CI bound > -0.02 | NOT SUPPORTED |
| P3 | stream baseline (B=10) | validation | Z-MEWMA multi n=1 | Z-T2->CUSUM n=1 | +0.567 | [+0.454, +0.679] | 6.0e-08 | 25 | mean > 0.10 and lower CI bound > 0 | SUPPORTED |
| P5 | stream baseline (B=10) | validation | Z-MEWMA multi n=16 | Classical T2->CUSUM | -0.068 | [-0.117, -0.026] | 6.5e-03 | 25 | lower CI bound > -0.02 | NOT SUPPORTED |
| T1 | stream baseline (B=10) | validation | ZX-MEWMA multi n=8+8 | Z-MEWMA multi n=16 | +0.046 | [+0.013, +0.084] | 3.0e-02 | 25 | lower CI bound > 0 | SUPPORTED |
| T2 | stream baseline (B=10) | validation | ZX-MEWMA multi n=8+8 | Classical two-moment MEWMA multi | +0.007 | [-0.009, +0.025] | 3.7e-01 | 25 | lower CI bound > -0.02 | SUPPORTED |
| T3 | stream baseline (B=10) | validation | ZX-MEWMA multi n=8+8 | Classical T2->CUSUM | -0.021 | [-0.040, -0.007] | 4.5e-03 | 25 | lower CI bound > -0.02 | NOT SUPPORTED |
| T4 | stream baseline (B=10) | validation | ZX-MEWMA multi n=1+1 | ZX-T2->CUSUM n=1+1 | -0.033 | [-0.057, -0.012] | 9.7e-03 | 25 | mean > 0.10 and lower CI bound > 0 | NOT SUPPORTED |
| E1 (confirmatory on PAMAP2 only) | stream baseline (B=10) | validation | ZX-T2->CUSUM n=1+1 | QAE L=1 | +0.001 | [-0.019, +0.022] | 6.9e-01 | 25 | lower CI bound > -0.02 | SUPPORTED |
| E2 (confirmatory on PAMAP2 only) | stream baseline (B=10) | validation | ZX-T2->CUSUM n=1+1 | ZX-MEWMA multi n=1+1 | +0.033 | [+0.012, +0.057] | 9.7e-03 | 25 | lower CI bound > 0 | SUPPORTED |
| Z+X per-window 2 shots vs classical per-window score | stream baseline (B=10) | validation | ZX-T2->CUSUM n=1+1 | Classical T2->CUSUM | -0.023 | [-0.046, -0.004] | 7.3e-02 | 25 | reported | - |
| Z+X per-window 2 shots vs classical AE | stream baseline (B=10) | validation | ZX-T2->CUSUM n=1+1 | AE h=1 | -0.012 | [-0.036, +0.013] | 9.9e-02 | 25 | reported | - |
| Z+X per-window 2 shots vs QAE L=1 at 16 shots | stream baseline (B=10) | validation | ZX-T2->CUSUM n=1+1 | QAE L=1 shots=16 | -0.005 | [-0.022, +0.014] | 3.0e-01 | 25 | reported | - |
| Z+X per-window 2 shots vs QAE L=3 at infinite shots | stream baseline (B=10) | validation | ZX-T2->CUSUM n=1+1 | QAE L=3 | +0.066 | [+0.016, +0.125] | 1.8e-01 | 25 | reported | - |
| Z 1 shot vs QAE L=1 at 1 shot | stream baseline (B=10) | validation | Z-MEWMA multi n=1 | QAE L=1 shots=1 | +0.101 | [+0.050, +0.150] | 1.3e-03 | 25 | reported | - |
| Z 1 shot vs QAE L=3 at 1 shot | stream baseline (B=10) | validation | Z-MEWMA multi n=1 | QAE L=3 shots=1 | -0.007 | [-0.082, +0.059] | 6.6e-01 | 25 | reported | - |
| Z 16 shots vs QAE L=1 at 16 shots | stream baseline (B=10) | validation | Z-MEWMA multi n=16 | QAE L=1 shots=16 | -0.050 | [-0.087, -0.020] | 2.7e-03 | 25 | reported | - |
| Z 16 shots vs QAE L=3 at 16 shots | stream baseline (B=10) | validation | Z-MEWMA multi n=16 | QAE L=3 shots=16 | +0.023 | [-0.025, +0.083] | 7.9e-01 | 25 | reported | - |
| Z+X 16 shots vs QAE L=1 at 16 shots | stream baseline (B=10) | validation | ZX-MEWMA multi n=8+8 | QAE L=1 shots=16 | -0.004 | [-0.023, +0.018] | 2.7e-01 | 25 | reported | - |
| Z+X 16 shots vs QAE L=3 at 16 shots | stream baseline (B=10) | validation | ZX-MEWMA multi n=8+8 | QAE L=3 shots=16 | +0.070 | [+0.016, +0.132] | 1.2e-01 | 25 | reported | - |
| Z+X 16 shots vs QAE L=1 at infinite shots | stream baseline (B=10) | validation | ZX-MEWMA multi n=8+8 | QAE L=1 | +0.002 | [-0.018, +0.027] | 5.7e-01 | 25 | reported | - |
| Z+X 16 shots vs QAE L=3 at infinite shots | stream baseline (B=10) | validation | ZX-MEWMA multi n=8+8 | QAE L=3 | +0.068 | [+0.014, +0.136] | 1.5e-01 | 25 | reported | - |
| Z+X 2 shots vs QAE L=1 at infinite shots | stream baseline (B=10) | validation | ZX-MEWMA multi n=1+1 | QAE L=1 | -0.032 | [-0.051, -0.016] | 2.3e-03 | 25 | reported | - |
| Z+X 2 shots vs Z 2 shots | stream baseline (B=10) | validation | ZX-MEWMA multi n=1+1 | Z-MEWMA multi n=2 | +0.069 | [+0.026, +0.120] | 1.3e-02 | 25 | reported | - |
| Z+X readout error, 16 shots | stream baseline (B=10) | validation | ZX-MEWMA multi n=8+8 + readout error | ZX-MEWMA multi n=8+8 | -0.007 | [-0.025, +0.009] | 5.9e-01 | 25 | reported | - |
| Z readout error, 16 shots | stream baseline (B=10) | validation | Z-MEWMA multi n=16 + readout error | Z-MEWMA multi n=16 | -0.008 | [-0.033, +0.014] | 9.3e-01 | 25 | reported | - |
| classical two-moment chart vs classical chart | stream baseline (B=10) | validation | Classical two-moment MEWMA multi | Classical MEWMA multi | +0.026 | [+0.000, +0.057] | 1.2e-01 | 25 | reported | - |
| classical chart vs per-window score | stream baseline (B=10) | validation | Classical MEWMA multi | Classical T2->CUSUM | -0.054 | [-0.089, -0.024] | 4.2e-03 | 25 | reported | - |
| Z+X 16 shots vs classical AE | stream baseline (B=10) | validation | ZX-MEWMA multi n=8+8 | AE h=1 | -0.010 | [-0.032, +0.016] | 1.0e-01 | 25 | reported | - |
| QAE L=1 vs matched AE | stream baseline (B=10) | validation | QAE L=1 | AE h=1 | -0.013 | [-0.035, +0.008] | 3.3e-01 | 25 | reported | - |
| P1 | stream baseline (B=10) | matched false alarms (test units) | Z-MEWMA multi n=1 | QAE L=1 | -0.115 | [-0.187, -0.047] | 1.9e-03 | 25 | lower CI bound > 0 | NOT SUPPORTED (secondary) |
| P1b | stream baseline (B=10) | matched false alarms (test units) | Z-MEWMA multi n=1 | QAE L=3 | -0.064 | [-0.157, +0.032] | 5.3e-02 | 25 | lower CI bound > 0 | NOT SUPPORTED (secondary) |
| P2 | stream baseline (B=10) | matched false alarms (test units) | Z-MEWMA multi n=16 | Classical MEWMA multi | -0.039 | [-0.071, -0.011] | 1.7e-02 | 25 | lower CI bound > -0.02 | NOT SUPPORTED (secondary) |
| P3 | stream baseline (B=10) | matched false alarms (test units) | Z-MEWMA multi n=1 | Z-T2->CUSUM n=1 | +0.557 | [+0.439, +0.680] | 1.8e-05 | 25 | mean > 0.10 and lower CI bound > 0 | SUPPORTED (secondary) |
| P5 | stream baseline (B=10) | matched false alarms (test units) | Z-MEWMA multi n=16 | Classical T2->CUSUM | -0.058 | [-0.104, -0.018] | 1.5e-02 | 25 | lower CI bound > -0.02 | NOT SUPPORTED (secondary) |
| T1 | stream baseline (B=10) | matched false alarms (test units) | ZX-MEWMA multi n=8+8 | Z-MEWMA multi n=16 | +0.096 | [+0.042, +0.156] | 8.5e-04 | 25 | lower CI bound > 0 | SUPPORTED (secondary) |
| T2 | stream baseline (B=10) | matched false alarms (test units) | ZX-MEWMA multi n=8+8 | Classical two-moment MEWMA multi | -0.018 | [-0.032, -0.006] | 9.1e-03 | 25 | lower CI bound > -0.02 | NOT SUPPORTED (secondary) |
| T3 | stream baseline (B=10) | matched false alarms (test units) | ZX-MEWMA multi n=8+8 | Classical T2->CUSUM | +0.038 | [-0.012, +0.097] | 7.5e-01 | 25 | lower CI bound > -0.02 | SUPPORTED (secondary) |
| T4 | stream baseline (B=10) | matched false alarms (test units) | ZX-MEWMA multi n=1+1 | ZX-T2->CUSUM n=1+1 | -0.051 | [-0.080, -0.025] | 3.8e-03 | 25 | mean > 0.10 and lower CI bound > 0 | NOT SUPPORTED (secondary) |
| E1 (confirmatory on PAMAP2 only) | stream baseline (B=10) | matched false alarms (test units) | ZX-T2->CUSUM n=1+1 | QAE L=1 | +0.047 | [-0.009, +0.120] | 3.0e-01 | 25 | lower CI bound > -0.02 | SUPPORTED (secondary) |
| E2 (confirmatory on PAMAP2 only) | stream baseline (B=10) | matched false alarms (test units) | ZX-T2->CUSUM n=1+1 | ZX-MEWMA multi n=1+1 | +0.051 | [+0.024, +0.080] | 3.8e-03 | 25 | lower CI bound > 0 | SUPPORTED (secondary) |
| Z+X per-window 2 shots vs classical per-window score | stream baseline (B=10) | matched false alarms (test units) | ZX-T2->CUSUM n=1+1 | Classical T2->CUSUM | +0.031 | [-0.012, +0.081] | 7.1e-01 | 25 | reported | - |
| Z+X per-window 2 shots vs classical AE | stream baseline (B=10) | matched false alarms (test units) | ZX-T2->CUSUM n=1+1 | AE h=1 | +0.048 | [+0.002, +0.099] | 1.5e-01 | 25 | reported | - |
| Z+X per-window 2 shots vs QAE L=1 at 16 shots | stream baseline (B=10) | matched false alarms (test units) | ZX-T2->CUSUM n=1+1 | QAE L=1 shots=16 | +0.044 | [-0.003, +0.102] | 1.1e-01 | 25 | reported | - |
| Z+X per-window 2 shots vs QAE L=3 at infinite shots | stream baseline (B=10) | matched false alarms (test units) | ZX-T2->CUSUM n=1+1 | QAE L=3 | +0.098 | [+0.022, +0.183] | 3.9e-02 | 25 | reported | - |
| Z 1 shot vs QAE L=1 at 1 shot | stream baseline (B=10) | matched false alarms (test units) | Z-MEWMA multi n=1 | QAE L=1 shots=1 | +0.092 | [+0.047, +0.136] | 1.7e-03 | 25 | reported | - |
| Z 1 shot vs QAE L=3 at 1 shot | stream baseline (B=10) | matched false alarms (test units) | Z-MEWMA multi n=1 | QAE L=3 shots=1 | -0.002 | [-0.066, +0.056] | 8.2e-01 | 25 | reported | - |
| Z 16 shots vs QAE L=1 at 16 shots | stream baseline (B=10) | matched false alarms (test units) | Z-MEWMA multi n=16 | QAE L=1 shots=16 | -0.044 | [-0.103, +0.010] | 1.8e-01 | 25 | reported | - |
| Z 16 shots vs QAE L=3 at 16 shots | stream baseline (B=10) | matched false alarms (test units) | Z-MEWMA multi n=16 | QAE L=3 shots=16 | +0.038 | [-0.054, +0.134] | 3.3e-01 | 25 | reported | - |
| Z+X 16 shots vs QAE L=1 at 16 shots | stream baseline (B=10) | matched false alarms (test units) | ZX-MEWMA multi n=8+8 | QAE L=1 shots=16 | +0.051 | [-0.003, +0.113] | 1.5e-01 | 25 | reported | - |
| Z+X 16 shots vs QAE L=3 at 16 shots | stream baseline (B=10) | matched false alarms (test units) | ZX-MEWMA multi n=8+8 | QAE L=3 shots=16 | +0.134 | [+0.053, +0.229] | 9.2e-03 | 25 | reported | - |
| Z+X 16 shots vs QAE L=1 at infinite shots | stream baseline (B=10) | matched false alarms (test units) | ZX-MEWMA multi n=8+8 | QAE L=1 | +0.055 | [-0.007, +0.139] | 2.6e-01 | 25 | reported | - |
| Z+X 16 shots vs QAE L=3 at infinite shots | stream baseline (B=10) | matched false alarms (test units) | ZX-MEWMA multi n=8+8 | QAE L=3 | +0.106 | [+0.035, +0.194] | 1.2e-02 | 25 | reported | - |
| Z+X 2 shots vs QAE L=1 at infinite shots | stream baseline (B=10) | matched false alarms (test units) | ZX-MEWMA multi n=1+1 | QAE L=1 | -0.004 | [-0.053, +0.052] | 6.3e-02 | 25 | reported | - |
| Z+X 2 shots vs Z 2 shots | stream baseline (B=10) | matched false alarms (test units) | ZX-MEWMA multi n=1+1 | Z-MEWMA multi n=2 | +0.081 | [+0.042, +0.124] | 2.8e-04 | 25 | reported | - |
| Z+X readout error, 16 shots | stream baseline (B=10) | matched false alarms (test units) | ZX-MEWMA multi n=8+8 + readout error | ZX-MEWMA multi n=8+8 | -0.011 | [-0.030, +0.007] | 2.6e-01 | 25 | reported | - |
| Z readout error, 16 shots | stream baseline (B=10) | matched false alarms (test units) | Z-MEWMA multi n=16 + readout error | Z-MEWMA multi n=16 | +0.001 | [-0.010, +0.014] | 8.8e-01 | 25 | reported | - |
| classical two-moment chart vs classical chart | stream baseline (B=10) | matched false alarms (test units) | Classical two-moment MEWMA multi | Classical MEWMA multi | +0.074 | [+0.029, +0.130] | 1.2e-03 | 25 | reported | - |
| classical chart vs per-window score | stream baseline (B=10) | matched false alarms (test units) | Classical MEWMA multi | Classical T2->CUSUM | -0.019 | [-0.054, +0.016] | 1.8e-01 | 25 | reported | - |
| Z+X 16 shots vs classical AE | stream baseline (B=10) | matched false alarms (test units) | ZX-MEWMA multi n=8+8 | AE h=1 | +0.055 | [+0.004, +0.115] | 1.5e-01 | 25 | reported | - |
| QAE L=1 vs matched AE | stream baseline (B=10) | matched false alarms (test units) | QAE L=1 | AE h=1 | +0.000 | [-0.078, +0.076] | 9.5e-01 | 25 | reported | - |
| P2 | population reference (B=0) | validation | Z-MEWMA multi n=16 | Classical MEWMA multi | -0.014 | [-0.048, +0.015] | 4.4e-01 | 25 | lower CI bound > -0.02 | NOT SUPPORTED (secondary) |
| P3 | population reference (B=0) | validation | Z-MEWMA multi n=1 | Z-T2->CUSUM n=1 | +0.197 | [+0.060, +0.344] | 2.9e-02 | 25 | mean > 0.10 and lower CI bound > 0 | SUPPORTED (secondary) |
| P5 | population reference (B=0) | validation | Z-MEWMA multi n=16 | Classical T2->CUSUM | -0.003 | [-0.044, +0.044] | 4.9e-01 | 25 | lower CI bound > -0.02 | NOT SUPPORTED (secondary) |
| T1 | population reference (B=0) | validation | ZX-MEWMA multi n=8+8 | Z-MEWMA multi n=16 | -0.012 | [-0.054, +0.022] | 7.7e-01 | 25 | lower CI bound > 0 | NOT SUPPORTED (secondary) |
| T2 | population reference (B=0) | validation | ZX-MEWMA multi n=8+8 | Classical two-moment MEWMA multi | +0.015 | [-0.029, +0.060] | 4.2e-01 | 25 | lower CI bound > -0.02 | NOT SUPPORTED (secondary) |
| T3 | population reference (B=0) | validation | ZX-MEWMA multi n=8+8 | Classical T2->CUSUM | -0.015 | [-0.041, +0.008] | 3.0e-01 | 25 | lower CI bound > -0.02 | NOT SUPPORTED (secondary) |
| T4 | population reference (B=0) | validation | ZX-MEWMA multi n=1+1 | ZX-T2->CUSUM n=1+1 | -0.022 | [-0.043, -0.002] | 7.4e-02 | 25 | mean > 0.10 and lower CI bound > 0 | NOT SUPPORTED (secondary) |
| E2 (confirmatory on PAMAP2 only) | population reference (B=0) | validation | ZX-T2->CUSUM n=1+1 | ZX-MEWMA multi n=1+1 | +0.022 | [+0.002, +0.042] | 7.4e-02 | 25 | lower CI bound > 0 | SUPPORTED (secondary) |
| Z+X per-window 2 shots vs classical per-window score | population reference (B=0) | validation | ZX-T2->CUSUM n=1+1 | Classical T2->CUSUM | -0.033 | [-0.072, -0.001] | 2.0e-01 | 25 | reported | - |
| Z+X per-window 2 shots vs classical AE | population reference (B=0) | validation | ZX-T2->CUSUM n=1+1 | AE h=1 | -0.050 | [-0.103, +0.007] | 2.7e-02 | 25 | reported | - |
| Z+X 2 shots vs Z 2 shots | population reference (B=0) | validation | ZX-MEWMA multi n=1+1 | Z-MEWMA multi n=2 | -0.025 | [-0.059, +0.005] | 2.8e-01 | 25 | reported | - |
| Z+X readout error, 16 shots | population reference (B=0) | validation | ZX-MEWMA multi n=8+8 + readout error | ZX-MEWMA multi n=8+8 | -0.014 | [-0.039, +0.008] | 4.2e-01 | 25 | reported | - |
| Z readout error, 16 shots | population reference (B=0) | validation | Z-MEWMA multi n=16 + readout error | Z-MEWMA multi n=16 | -0.000 | [-0.025, +0.025] | 8.4e-01 | 25 | reported | - |
| classical two-moment chart vs classical chart | population reference (B=0) | validation | Classical two-moment MEWMA multi | Classical MEWMA multi | -0.042 | [-0.098, +0.008] | 3.2e-01 | 25 | reported | - |
| classical chart vs per-window score | population reference (B=0) | validation | Classical MEWMA multi | Classical T2->CUSUM | +0.011 | [-0.040, +0.068] | 8.8e-01 | 25 | reported | - |
| Z+X 16 shots vs classical AE | population reference (B=0) | validation | ZX-MEWMA multi n=8+8 | AE h=1 | -0.033 | [-0.084, +0.024] | 7.9e-02 | 25 | reported | - |
| P4 | stream baseline vs population reference | validation | Z-MEWMA multi n=16 (B=10) | Z-MEWMA multi n=16 (B=0) | +0.351 | [+0.239, +0.467] | 4.0e-05 | 25 | lower CI bound > 0 | SUPPORTED |
| baseline effect | stream baseline vs population reference | validation | ZX-MEWMA multi n=8+8 (B=10) | ZX-MEWMA multi n=8+8 (B=0) | +0.410 | [+0.264, +0.555] | 3.9e-04 | 25 | reported | - |
| baseline effect | stream baseline vs population reference | validation | Z-MEWMA multi n=1 (B=10) | Z-MEWMA multi n=1 (B=0) | +0.317 | [+0.213, +0.426] | 4.0e-05 | 25 | reported | - |
| baseline effect | stream baseline vs population reference | validation | Classical MEWMA multi (B=10) | Classical MEWMA multi (B=0) | +0.351 | [+0.246, +0.457] | 4.0e-05 | 25 | reported | - |
| baseline effect | stream baseline vs population reference | validation | Classical T2->CUSUM (B=10) | Classical T2->CUSUM (B=0) | +0.417 | [+0.272, +0.566] | 6.1e-05 | 25 | reported | - |