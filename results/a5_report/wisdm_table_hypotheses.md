| Test | Reference | Calibration | A | B | F1 diff (A-B) | 95% CI | p | Cells | Criterion | Outcome |
|---|---|---|---|---|---|---|---|---|---|---|
| P1 | stream baseline (B=10) | validation | Z-MEWMA multi n=1 | QAE L=1 | -0.087 | [-0.134, -0.047] | 3.3e-04 | 25 | lower CI bound > 0 | NOT SUPPORTED |
| P1b | stream baseline (B=10) | validation | Z-MEWMA multi n=1 | QAE L=3 | -0.107 | [-0.166, -0.053] | 1.7e-03 | 25 | lower CI bound > 0 | NOT SUPPORTED |
| P2 | stream baseline (B=10) | validation | Z-MEWMA multi n=16 | Classical MEWMA multi | -0.024 | [-0.051, -0.000] | 1.5e-01 | 25 | lower CI bound > -0.02 | NOT SUPPORTED |
| P3 | stream baseline (B=10) | validation | Z-MEWMA multi n=1 | Z-T2->CUSUM n=1 | +0.681 | [+0.568, +0.791] | 1.2e-05 | 25 | mean > 0.10 and lower CI bound > 0 | SUPPORTED |
| P5 | stream baseline (B=10) | validation | Z-MEWMA multi n=16 | Classical T2->CUSUM | -0.038 | [-0.085, +0.014] | 7.3e-02 | 25 | lower CI bound > -0.02 | NOT SUPPORTED |
| T1 | stream baseline (B=10) | validation | ZX-MEWMA multi n=8+8 | Z-MEWMA multi n=16 | +0.055 | [+0.028, +0.083] | 1.8e-03 | 25 | lower CI bound > 0 | SUPPORTED |
| T2 | stream baseline (B=10) | validation | ZX-MEWMA multi n=8+8 | Classical two-moment MEWMA multi | +0.004 | [-0.013, +0.024] | 8.2e-01 | 25 | lower CI bound > -0.02 | SUPPORTED |
| T3 | stream baseline (B=10) | validation | ZX-MEWMA multi n=8+8 | Classical T2->CUSUM | +0.018 | [-0.025, +0.068] | 9.1e-01 | 25 | lower CI bound > -0.02 | NOT SUPPORTED |
| T4 | stream baseline (B=10) | validation | ZX-MEWMA multi n=1+1 | ZX-T2->CUSUM n=1+1 | -0.045 | [-0.081, -0.016] | 1.2e-02 | 25 | mean > 0.10 and lower CI bound > 0 | NOT SUPPORTED |
| E1 (confirmatory on PAMAP2 only) | stream baseline (B=10) | validation | ZX-T2->CUSUM n=1+1 | QAE L=1 | -0.006 | [-0.034, +0.023] | 3.8e-01 | 25 | lower CI bound > -0.02 | NOT SUPPORTED |
| E2 (confirmatory on PAMAP2 only) | stream baseline (B=10) | validation | ZX-T2->CUSUM n=1+1 | ZX-MEWMA multi n=1+1 | +0.045 | [+0.015, +0.080] | 1.2e-02 | 25 | lower CI bound > 0 | SUPPORTED |
| Z+X per-window 2 shots vs classical per-window score | stream baseline (B=10) | validation | ZX-T2->CUSUM n=1+1 | Classical T2->CUSUM | +0.082 | [+0.036, +0.136] | 2.4e-03 | 25 | reported | - |
| Z+X per-window 2 shots vs classical AE | stream baseline (B=10) | validation | ZX-T2->CUSUM n=1+1 | AE h=1 | -0.035 | [-0.059, -0.011] | 1.2e-02 | 25 | reported | - |
| Z+X per-window 2 shots vs QAE L=1 at 16 shots | stream baseline (B=10) | validation | ZX-T2->CUSUM n=1+1 | QAE L=1 shots=16 | -0.014 | [-0.049, +0.019] | 4.8e-01 | 25 | reported | - |
| Z+X per-window 2 shots vs QAE L=3 at infinite shots | stream baseline (B=10) | validation | ZX-T2->CUSUM n=1+1 | QAE L=3 | -0.026 | [-0.060, +0.002] | 1.5e-01 | 25 | reported | - |
| Z 1 shot vs QAE L=1 at 1 shot | stream baseline (B=10) | validation | Z-MEWMA multi n=1 | QAE L=1 shots=1 | +0.294 | [+0.242, +0.342] | 1.2e-05 | 25 | reported | - |
| Z 1 shot vs QAE L=3 at 1 shot | stream baseline (B=10) | validation | Z-MEWMA multi n=1 | QAE L=3 shots=1 | +0.067 | [+0.010, +0.124] | 5.2e-02 | 25 | reported | - |
| Z 16 shots vs QAE L=1 at 16 shots | stream baseline (B=10) | validation | Z-MEWMA multi n=16 | QAE L=1 shots=16 | -0.134 | [-0.197, -0.074] | 9.8e-04 | 25 | reported | - |
| Z 16 shots vs QAE L=3 at 16 shots | stream baseline (B=10) | validation | Z-MEWMA multi n=16 | QAE L=3 shots=16 | -0.147 | [-0.216, -0.081] | 6.2e-04 | 25 | reported | - |
| Z+X 16 shots vs QAE L=1 at 16 shots | stream baseline (B=10) | validation | ZX-MEWMA multi n=8+8 | QAE L=1 shots=16 | -0.078 | [-0.135, -0.031] | 2.2e-02 | 25 | reported | - |
| Z+X 16 shots vs QAE L=3 at 16 shots | stream baseline (B=10) | validation | ZX-MEWMA multi n=8+8 | QAE L=3 shots=16 | -0.092 | [-0.162, -0.031] | 1.5e-02 | 25 | reported | - |
| Z+X 16 shots vs QAE L=1 at infinite shots | stream baseline (B=10) | validation | ZX-MEWMA multi n=8+8 | QAE L=1 | -0.070 | [-0.113, -0.032] | 5.5e-03 | 25 | reported | - |
| Z+X 16 shots vs QAE L=3 at infinite shots | stream baseline (B=10) | validation | ZX-MEWMA multi n=8+8 | QAE L=3 | -0.090 | [-0.153, -0.032] | 1.1e-02 | 25 | reported | - |
| Z+X 2 shots vs QAE L=1 at infinite shots | stream baseline (B=10) | validation | ZX-MEWMA multi n=1+1 | QAE L=1 | -0.051 | [-0.079, -0.026] | 1.3e-03 | 25 | reported | - |
| Z+X 2 shots vs Z 2 shots | stream baseline (B=10) | validation | ZX-MEWMA multi n=1+1 | Z-MEWMA multi n=2 | +0.013 | [-0.010, +0.039] | 5.5e-01 | 25 | reported | - |
| Z+X readout error, 16 shots | stream baseline (B=10) | validation | ZX-MEWMA multi n=8+8 + readout error | ZX-MEWMA multi n=8+8 | +0.019 | [+0.000, +0.041] | 8.8e-02 | 25 | reported | - |
| Z readout error, 16 shots | stream baseline (B=10) | validation | Z-MEWMA multi n=16 + readout error | Z-MEWMA multi n=16 | -0.013 | [-0.030, +0.000] | 7.9e-02 | 25 | reported | - |
| classical two-moment chart vs classical chart | stream baseline (B=10) | validation | Classical two-moment MEWMA multi | Classical MEWMA multi | +0.027 | [+0.009, +0.047] | 2.0e-02 | 25 | reported | - |
| classical chart vs per-window score | stream baseline (B=10) | validation | Classical MEWMA multi | Classical T2->CUSUM | -0.013 | [-0.048, +0.024] | 2.1e-01 | 25 | reported | - |
| Z+X 16 shots vs classical AE | stream baseline (B=10) | validation | ZX-MEWMA multi n=8+8 | AE h=1 | -0.099 | [-0.155, -0.051] | 7.4e-04 | 25 | reported | - |
| QAE L=1 vs matched AE | stream baseline (B=10) | validation | QAE L=1 | AE h=1 | -0.028 | [-0.065, +0.004] | 3.5e-01 | 25 | reported | - |
| P1 | stream baseline (B=10) | matched false alarms (test units) | Z-MEWMA multi n=1 | QAE L=1 | -0.045 | [-0.086, -0.008] | 2.1e-02 | 25 | lower CI bound > 0 | NOT SUPPORTED (secondary) |
| P1b | stream baseline (B=10) | matched false alarms (test units) | Z-MEWMA multi n=1 | QAE L=3 | -0.095 | [-0.146, -0.043] | 3.7e-03 | 25 | lower CI bound > 0 | NOT SUPPORTED (secondary) |
| P2 | stream baseline (B=10) | matched false alarms (test units) | Z-MEWMA multi n=16 | Classical MEWMA multi | +0.006 | [-0.012, +0.025] | 5.9e-01 | 25 | lower CI bound > -0.02 | SUPPORTED (secondary) |
| P3 | stream baseline (B=10) | matched false alarms (test units) | Z-MEWMA multi n=1 | Z-T2->CUSUM n=1 | +0.657 | [+0.547, +0.763] | 1.2e-05 | 25 | mean > 0.10 and lower CI bound > 0 | SUPPORTED (secondary) |
| P5 | stream baseline (B=10) | matched false alarms (test units) | Z-MEWMA multi n=16 | Classical T2->CUSUM | +0.034 | [-0.016, +0.093] | 7.6e-01 | 25 | lower CI bound > -0.02 | SUPPORTED (secondary) |
| T1 | stream baseline (B=10) | matched false alarms (test units) | ZX-MEWMA multi n=8+8 | Z-MEWMA multi n=16 | +0.027 | [+0.002, +0.053] | 3.5e-02 | 25 | lower CI bound > 0 | SUPPORTED (secondary) |
| T2 | stream baseline (B=10) | matched false alarms (test units) | ZX-MEWMA multi n=8+8 | Classical two-moment MEWMA multi | +0.019 | [+0.002, +0.038] | 1.6e-01 | 25 | lower CI bound > -0.02 | SUPPORTED (secondary) |
| T3 | stream baseline (B=10) | matched false alarms (test units) | ZX-MEWMA multi n=8+8 | Classical T2->CUSUM | +0.061 | [+0.007, +0.122] | 2.2e-01 | 25 | lower CI bound > -0.02 | SUPPORTED (secondary) |
| T4 | stream baseline (B=10) | matched false alarms (test units) | ZX-MEWMA multi n=1+1 | ZX-T2->CUSUM n=1+1 | -0.027 | [-0.056, -0.004] | 7.0e-02 | 25 | mean > 0.10 and lower CI bound > 0 | NOT SUPPORTED (secondary) |
| E1 (confirmatory on PAMAP2 only) | stream baseline (B=10) | matched false alarms (test units) | ZX-T2->CUSUM n=1+1 | QAE L=1 | +0.029 | [-0.008, +0.070] | 2.6e-01 | 25 | lower CI bound > -0.02 | SUPPORTED (secondary) |
| E2 (confirmatory on PAMAP2 only) | stream baseline (B=10) | matched false alarms (test units) | ZX-T2->CUSUM n=1+1 | ZX-MEWMA multi n=1+1 | +0.027 | [+0.004, +0.056] | 7.0e-02 | 25 | lower CI bound > 0 | SUPPORTED (secondary) |
| Z+X per-window 2 shots vs classical per-window score | stream baseline (B=10) | matched false alarms (test units) | ZX-T2->CUSUM n=1+1 | Classical T2->CUSUM | +0.088 | [+0.024, +0.161] | 1.2e-01 | 25 | reported | - |
| Z+X per-window 2 shots vs classical AE | stream baseline (B=10) | matched false alarms (test units) | ZX-T2->CUSUM n=1+1 | AE h=1 | -0.017 | [-0.035, +0.002] | 8.1e-02 | 25 | reported | - |
| Z+X per-window 2 shots vs QAE L=1 at 16 shots | stream baseline (B=10) | matched false alarms (test units) | ZX-T2->CUSUM n=1+1 | QAE L=1 shots=16 | +0.006 | [-0.033, +0.043] | 7.9e-01 | 25 | reported | - |
| Z+X per-window 2 shots vs QAE L=3 at infinite shots | stream baseline (B=10) | matched false alarms (test units) | ZX-T2->CUSUM n=1+1 | QAE L=3 | -0.021 | [-0.069, +0.024] | 6.7e-01 | 25 | reported | - |
| Z 1 shot vs QAE L=1 at 1 shot | stream baseline (B=10) | matched false alarms (test units) | Z-MEWMA multi n=1 | QAE L=1 shots=1 | +0.304 | [+0.252, +0.356] | 1.8e-05 | 25 | reported | - |
| Z 1 shot vs QAE L=3 at 1 shot | stream baseline (B=10) | matched false alarms (test units) | Z-MEWMA multi n=1 | QAE L=3 shots=1 | +0.041 | [-0.023, +0.106] | 1.8e-01 | 25 | reported | - |
| Z 16 shots vs QAE L=1 at 16 shots | stream baseline (B=10) | matched false alarms (test units) | Z-MEWMA multi n=16 | QAE L=1 shots=16 | -0.048 | [-0.113, +0.014] | 1.2e-01 | 25 | reported | - |
| Z 16 shots vs QAE L=3 at 16 shots | stream baseline (B=10) | matched false alarms (test units) | Z-MEWMA multi n=16 | QAE L=3 shots=16 | -0.068 | [-0.136, -0.009] | 1.1e-01 | 25 | reported | - |
| Z+X 16 shots vs QAE L=1 at 16 shots | stream baseline (B=10) | matched false alarms (test units) | ZX-MEWMA multi n=8+8 | QAE L=1 shots=16 | -0.021 | [-0.071, +0.026] | 4.8e-01 | 25 | reported | - |
| Z+X 16 shots vs QAE L=3 at 16 shots | stream baseline (B=10) | matched false alarms (test units) | ZX-MEWMA multi n=8+8 | QAE L=3 shots=16 | -0.042 | [-0.103, +0.010] | 3.0e-01 | 25 | reported | - |
| Z+X 16 shots vs QAE L=1 at infinite shots | stream baseline (B=10) | matched false alarms (test units) | ZX-MEWMA multi n=8+8 | QAE L=1 | +0.002 | [-0.044, +0.050] | 8.1e-01 | 25 | reported | - |
| Z+X 16 shots vs QAE L=3 at infinite shots | stream baseline (B=10) | matched false alarms (test units) | ZX-MEWMA multi n=8+8 | QAE L=3 | -0.048 | [-0.111, +0.006] | 1.3e-01 | 25 | reported | - |
| Z+X 2 shots vs QAE L=1 at infinite shots | stream baseline (B=10) | matched false alarms (test units) | ZX-MEWMA multi n=1+1 | QAE L=1 | +0.002 | [-0.044, +0.050] | 9.7e-01 | 25 | reported | - |
| Z+X 2 shots vs Z 2 shots | stream baseline (B=10) | matched false alarms (test units) | ZX-MEWMA multi n=1+1 | Z-MEWMA multi n=2 | +0.003 | [-0.026, +0.031] | 9.2e-01 | 25 | reported | - |
| Z+X readout error, 16 shots | stream baseline (B=10) | matched false alarms (test units) | ZX-MEWMA multi n=8+8 + readout error | ZX-MEWMA multi n=8+8 | +0.013 | [-0.004, +0.031] | 2.8e-01 | 25 | reported | - |
| Z readout error, 16 shots | stream baseline (B=10) | matched false alarms (test units) | Z-MEWMA multi n=16 + readout error | Z-MEWMA multi n=16 | -0.023 | [-0.044, -0.004] | 4.0e-02 | 25 | reported | - |
| classical two-moment chart vs classical chart | stream baseline (B=10) | matched false alarms (test units) | Classical two-moment MEWMA multi | Classical MEWMA multi | +0.014 | [-0.018, +0.043] | 7.3e-02 | 25 | reported | - |
| classical chart vs per-window score | stream baseline (B=10) | matched false alarms (test units) | Classical MEWMA multi | Classical T2->CUSUM | +0.028 | [-0.024, +0.088] | 6.2e-01 | 25 | reported | - |
| Z+X 16 shots vs classical AE | stream baseline (B=10) | matched false alarms (test units) | ZX-MEWMA multi n=8+8 | AE h=1 | -0.044 | [-0.078, -0.012] | 1.4e-02 | 25 | reported | - |
| QAE L=1 vs matched AE | stream baseline (B=10) | matched false alarms (test units) | QAE L=1 | AE h=1 | -0.046 | [-0.083, -0.012] | 2.7e-02 | 25 | reported | - |
| P2 | population reference (B=0) | validation | Z-MEWMA multi n=16 | Classical MEWMA multi | -0.004 | [-0.025, +0.020] | 6.5e-01 | 25 | lower CI bound > -0.02 | NOT SUPPORTED (secondary) |
| P3 | population reference (B=0) | validation | Z-MEWMA multi n=1 | Z-T2->CUSUM n=1 | +0.171 | [+0.025, +0.329] | 8.1e-02 | 25 | mean > 0.10 and lower CI bound > 0 | SUPPORTED (secondary) |
| P5 | population reference (B=0) | validation | Z-MEWMA multi n=16 | Classical T2->CUSUM | +0.021 | [-0.043, +0.090] | 1.0e+00 | 25 | lower CI bound > -0.02 | NOT SUPPORTED (secondary) |
| T1 | population reference (B=0) | validation | ZX-MEWMA multi n=8+8 | Z-MEWMA multi n=16 | -0.010 | [-0.043, +0.023] | 3.5e-01 | 25 | lower CI bound > 0 | NOT SUPPORTED (secondary) |
| T2 | population reference (B=0) | validation | ZX-MEWMA multi n=8+8 | Classical two-moment MEWMA multi | -0.026 | [-0.066, +0.024] | 4.4e-02 | 25 | lower CI bound > -0.02 | NOT SUPPORTED (secondary) |
| T3 | population reference (B=0) | validation | ZX-MEWMA multi n=8+8 | Classical T2->CUSUM | +0.011 | [-0.050, +0.074] | 6.9e-01 | 25 | lower CI bound > -0.02 | NOT SUPPORTED (secondary) |
| T4 | population reference (B=0) | validation | ZX-MEWMA multi n=1+1 | ZX-T2->CUSUM n=1+1 | -0.030 | [-0.058, -0.006] | 4.1e-02 | 25 | mean > 0.10 and lower CI bound > 0 | NOT SUPPORTED (secondary) |
| E2 (confirmatory on PAMAP2 only) | population reference (B=0) | validation | ZX-T2->CUSUM n=1+1 | ZX-MEWMA multi n=1+1 | +0.030 | [+0.006, +0.059] | 4.1e-02 | 25 | lower CI bound > 0 | SUPPORTED (secondary) |
| Z+X per-window 2 shots vs classical per-window score | population reference (B=0) | validation | ZX-T2->CUSUM n=1+1 | Classical T2->CUSUM | +0.011 | [-0.045, +0.076] | 3.2e-01 | 25 | reported | - |
| Z+X per-window 2 shots vs classical AE | population reference (B=0) | validation | ZX-T2->CUSUM n=1+1 | AE h=1 | +0.014 | [-0.053, +0.087] | 9.3e-01 | 25 | reported | - |
| Z+X 2 shots vs Z 2 shots | population reference (B=0) | validation | ZX-MEWMA multi n=1+1 | Z-MEWMA multi n=2 | -0.002 | [-0.028, +0.026] | 6.7e-01 | 25 | reported | - |
| Z+X readout error, 16 shots | population reference (B=0) | validation | ZX-MEWMA multi n=8+8 + readout error | ZX-MEWMA multi n=8+8 | +0.031 | [+0.005, +0.059] | 3.5e-02 | 25 | reported | - |
| Z readout error, 16 shots | population reference (B=0) | validation | Z-MEWMA multi n=16 + readout error | Z-MEWMA multi n=16 | -0.004 | [-0.021, +0.013] | 6.1e-01 | 25 | reported | - |
| classical two-moment chart vs classical chart | population reference (B=0) | validation | Classical two-moment MEWMA multi | Classical MEWMA multi | +0.012 | [-0.035, +0.061] | 2.7e-01 | 25 | reported | - |
| classical chart vs per-window score | population reference (B=0) | validation | Classical MEWMA multi | Classical T2->CUSUM | +0.024 | [-0.026, +0.082] | 8.4e-01 | 25 | reported | - |
| Z+X 16 shots vs classical AE | population reference (B=0) | validation | ZX-MEWMA multi n=8+8 | AE h=1 | +0.014 | [-0.055, +0.092] | 7.9e-01 | 25 | reported | - |
| P4 | stream baseline vs population reference | validation | Z-MEWMA multi n=16 (B=10) | Z-MEWMA multi n=16 (B=0) | +0.145 | [+0.069, +0.225] | 2.2e-03 | 25 | lower CI bound > 0 | SUPPORTED |
| baseline effect | stream baseline vs population reference | validation | ZX-MEWMA multi n=8+8 (B=10) | ZX-MEWMA multi n=8+8 (B=0) | +0.210 | [+0.133, +0.291] | 1.1e-04 | 25 | reported | - |
| baseline effect | stream baseline vs population reference | validation | Z-MEWMA multi n=1 (B=10) | Z-MEWMA multi n=1 (B=0) | +0.280 | [+0.191, +0.373] | 3.9e-05 | 25 | reported | - |
| baseline effect | stream baseline vs population reference | validation | Classical MEWMA multi (B=10) | Classical MEWMA multi (B=0) | +0.166 | [+0.093, +0.251] | 3.4e-04 | 25 | reported | - |
| baseline effect | stream baseline vs population reference | validation | Classical T2->CUSUM (B=10) | Classical T2->CUSUM (B=0) | +0.203 | [+0.118, +0.298] | 2.1e-04 | 25 | reported | - |