| Test | Reference | Calibration | A | B | F1 diff (A-B) | 95% CI | p | Cells | Criterion | Outcome |
|---|---|---|---|---|---|---|---|---|---|---|
| P1 | stream baseline (B=10) | validation | Z-MEWMA multi n=1 | QAE L=1 | -0.301 | [-0.370, -0.236] | 1.2e-08 | 55 | lower CI bound > 0 | NOT SUPPORTED |
| P1b | stream baseline (B=10) | validation | Z-MEWMA multi n=1 | QAE L=3 | -0.222 | [-0.295, -0.150] | 4.5e-06 | 55 | lower CI bound > 0 | NOT SUPPORTED |
| P2 | stream baseline (B=10) | validation | Z-MEWMA multi n=16 | Classical MEWMA multi | -0.095 | [-0.129, -0.064] | 2.3e-06 | 55 | lower CI bound > -0.02 | NOT SUPPORTED |
| P3 | stream baseline (B=10) | validation | Z-MEWMA multi n=1 | Z-T2->CUSUM n=1 | +0.340 | [+0.257, +0.421] | 5.2e-08 | 55 | mean > 0.10 and lower CI bound > 0 | SUPPORTED |
| P5 | stream baseline (B=10) | validation | Z-MEWMA multi n=16 | Classical T2->CUSUM | -0.214 | [-0.271, -0.163] | 2.4e-08 | 55 | lower CI bound > -0.02 | NOT SUPPORTED |
| T1 | stream baseline (B=10) | validation | ZX-MEWMA multi n=8+8 | Z-MEWMA multi n=16 | +0.225 | [+0.170, +0.285] | 2.8e-08 | 55 | lower CI bound > 0 | SUPPORTED |
| T2 | stream baseline (B=10) | validation | ZX-MEWMA multi n=8+8 | Classical two-moment MEWMA multi | -0.002 | [-0.027, +0.023] | 9.8e-01 | 55 | lower CI bound > -0.02 | NOT SUPPORTED |
| T3 | stream baseline (B=10) | validation | ZX-MEWMA multi n=8+8 | Classical T2->CUSUM | +0.011 | [-0.035, +0.059] | 8.3e-01 | 55 | lower CI bound > -0.02 | NOT SUPPORTED |
| T4 | stream baseline (B=10) | validation | ZX-MEWMA multi n=1+1 | ZX-T2->CUSUM n=1+1 | -0.160 | [-0.204, -0.120] | 2.4e-08 | 55 | mean > 0.10 and lower CI bound > 0 | NOT SUPPORTED |
| E1 (confirmatory on PAMAP2 only) | stream baseline (B=10) | validation | ZX-T2->CUSUM n=1+1 | QAE L=1 | +0.064 | [+0.017, +0.112] | 9.1e-03 | 55 | lower CI bound > -0.02 | SUPPORTED |
| E2 (confirmatory on PAMAP2 only) | stream baseline (B=10) | validation | ZX-T2->CUSUM n=1+1 | ZX-MEWMA multi n=1+1 | +0.160 | [+0.121, +0.204] | 2.4e-08 | 55 | lower CI bound > 0 | SUPPORTED |
| Z+X per-window 2 shots vs classical per-window score | stream baseline (B=10) | validation | ZX-T2->CUSUM n=1+1 | Classical T2->CUSUM | +0.102 | [+0.060, +0.147] | 5.7e-05 | 55 | reported | - |
| Z+X per-window 2 shots vs classical AE | stream baseline (B=10) | validation | ZX-T2->CUSUM n=1+1 | AE h=1 | +0.014 | [-0.024, +0.058] | 9.8e-01 | 55 | reported | - |
| Z+X per-window 2 shots vs QAE L=1 at 16 shots | stream baseline (B=10) | validation | ZX-T2->CUSUM n=1+1 | QAE L=1 shots=16 | +0.056 | [+0.007, +0.107] | 3.0e-02 | 55 | reported | - |
| Z+X per-window 2 shots vs QAE L=3 at infinite shots | stream baseline (B=10) | validation | ZX-T2->CUSUM n=1+1 | QAE L=3 | +0.144 | [+0.089, +0.204] | 1.1e-05 | 55 | reported | - |
| Z 1 shot vs QAE L=1 at 1 shot | stream baseline (B=10) | validation | Z-MEWMA multi n=1 | QAE L=1 shots=1 | -0.117 | [-0.180, -0.052] | 2.1e-03 | 55 | reported | - |
| Z 1 shot vs QAE L=3 at 1 shot | stream baseline (B=10) | validation | Z-MEWMA multi n=1 | QAE L=3 shots=1 | -0.181 | [-0.253, -0.110] | 1.9e-05 | 55 | reported | - |
| Z 16 shots vs QAE L=1 at 16 shots | stream baseline (B=10) | validation | Z-MEWMA multi n=16 | QAE L=1 shots=16 | -0.259 | [-0.330, -0.190] | 1.1e-07 | 55 | reported | - |
| Z 16 shots vs QAE L=3 at 16 shots | stream baseline (B=10) | validation | Z-MEWMA multi n=16 | QAE L=3 shots=16 | -0.167 | [-0.240, -0.096] | 5.9e-05 | 55 | reported | - |
| Z+X 16 shots vs QAE L=1 at 16 shots | stream baseline (B=10) | validation | ZX-MEWMA multi n=8+8 | QAE L=1 shots=16 | -0.034 | [-0.094, +0.026] | 1.3e-01 | 55 | reported | - |
| Z+X 16 shots vs QAE L=3 at 16 shots | stream baseline (B=10) | validation | ZX-MEWMA multi n=8+8 | QAE L=3 shots=16 | +0.058 | [-0.005, +0.124] | 5.8e-02 | 55 | reported | - |
| Z+X 16 shots vs QAE L=1 at infinite shots | stream baseline (B=10) | validation | ZX-MEWMA multi n=8+8 | QAE L=1 | -0.027 | [-0.087, +0.031] | 3.1e-01 | 55 | reported | - |
| Z+X 16 shots vs QAE L=3 at infinite shots | stream baseline (B=10) | validation | ZX-MEWMA multi n=8+8 | QAE L=3 | +0.053 | [-0.008, +0.115] | 5.0e-02 | 55 | reported | - |
| Z+X 2 shots vs QAE L=1 at infinite shots | stream baseline (B=10) | validation | ZX-MEWMA multi n=1+1 | QAE L=1 | -0.096 | [-0.151, -0.044] | 2.4e-03 | 55 | reported | - |
| Z+X 2 shots vs Z 2 shots | stream baseline (B=10) | validation | ZX-MEWMA multi n=1+1 | Z-MEWMA multi n=2 | +0.187 | [+0.131, +0.246] | 6.1e-07 | 55 | reported | - |
| Z+X readout error, 16 shots | stream baseline (B=10) | validation | ZX-MEWMA multi n=8+8 + readout error | ZX-MEWMA multi n=8+8 | +0.010 | [-0.035, +0.048] | 2.3e-01 | 55 | reported | - |
| Z readout error, 16 shots | stream baseline (B=10) | validation | Z-MEWMA multi n=16 + readout error | Z-MEWMA multi n=16 | -0.010 | [-0.032, +0.012] | 4.6e-01 | 55 | reported | - |
| classical two-moment chart vs classical chart | stream baseline (B=10) | validation | Classical two-moment MEWMA multi | Classical MEWMA multi | +0.132 | [+0.092, +0.175] | 2.5e-07 | 55 | reported | - |
| classical chart vs per-window score | stream baseline (B=10) | validation | Classical MEWMA multi | Classical T2->CUSUM | -0.119 | [-0.156, -0.084] | 1.7e-06 | 55 | reported | - |
| Z+X 16 shots vs classical AE | stream baseline (B=10) | validation | ZX-MEWMA multi n=8+8 | AE h=1 | -0.076 | [-0.126, -0.028] | 2.9e-03 | 55 | reported | - |
| QAE L=1 vs matched AE | stream baseline (B=10) | validation | QAE L=1 | AE h=1 | -0.049 | [-0.110, +0.014] | 5.2e-02 | 55 | reported | - |
| P1 | stream baseline (B=10) | matched false alarms (test units) | Z-MEWMA multi n=1 | QAE L=1 | -0.152 | [-0.215, -0.094] | 1.8e-05 | 55 | lower CI bound > 0 | NOT SUPPORTED (secondary) |
| P1b | stream baseline (B=10) | matched false alarms (test units) | Z-MEWMA multi n=1 | QAE L=3 | -0.174 | [-0.247, -0.103] | 4.6e-05 | 55 | lower CI bound > 0 | NOT SUPPORTED (secondary) |
| P2 | stream baseline (B=10) | matched false alarms (test units) | Z-MEWMA multi n=16 | Classical MEWMA multi | -0.080 | [-0.115, -0.044] | 2.4e-04 | 55 | lower CI bound > -0.02 | NOT SUPPORTED (secondary) |
| P3 | stream baseline (B=10) | matched false alarms (test units) | Z-MEWMA multi n=1 | Z-T2->CUSUM n=1 | +0.352 | [+0.268, +0.437] | 9.3e-08 | 55 | mean > 0.10 and lower CI bound > 0 | SUPPORTED (secondary) |
| P5 | stream baseline (B=10) | matched false alarms (test units) | Z-MEWMA multi n=16 | Classical T2->CUSUM | -0.222 | [-0.272, -0.174] | 3.4e-09 | 55 | lower CI bound > -0.02 | NOT SUPPORTED (secondary) |
| T1 | stream baseline (B=10) | matched false alarms (test units) | ZX-MEWMA multi n=8+8 | Z-MEWMA multi n=16 | +0.202 | [+0.152, +0.259] | 3.1e-08 | 55 | lower CI bound > 0 | SUPPORTED (secondary) |
| T2 | stream baseline (B=10) | matched false alarms (test units) | ZX-MEWMA multi n=8+8 | Classical two-moment MEWMA multi | +0.004 | [-0.030, +0.039] | 9.3e-01 | 55 | lower CI bound > -0.02 | NOT SUPPORTED (secondary) |
| T3 | stream baseline (B=10) | matched false alarms (test units) | ZX-MEWMA multi n=8+8 | Classical T2->CUSUM | -0.020 | [-0.050, +0.012] | 2.1e-01 | 55 | lower CI bound > -0.02 | NOT SUPPORTED (secondary) |
| T4 | stream baseline (B=10) | matched false alarms (test units) | ZX-MEWMA multi n=1+1 | ZX-T2->CUSUM n=1+1 | -0.110 | [-0.150, -0.073] | 4.4e-06 | 55 | mean > 0.10 and lower CI bound > 0 | NOT SUPPORTED (secondary) |
| E1 (confirmatory on PAMAP2 only) | stream baseline (B=10) | matched false alarms (test units) | ZX-T2->CUSUM n=1+1 | QAE L=1 | +0.185 | [+0.139, +0.237] | 5.2e-08 | 55 | lower CI bound > -0.02 | SUPPORTED (secondary) |
| E2 (confirmatory on PAMAP2 only) | stream baseline (B=10) | matched false alarms (test units) | ZX-T2->CUSUM n=1+1 | ZX-MEWMA multi n=1+1 | +0.110 | [+0.073, +0.151] | 4.4e-06 | 55 | lower CI bound > 0 | SUPPORTED (secondary) |
| Z+X per-window 2 shots vs classical per-window score | stream baseline (B=10) | matched false alarms (test units) | ZX-T2->CUSUM n=1+1 | Classical T2->CUSUM | +0.037 | [+0.004, +0.073] | 1.0e-01 | 55 | reported | - |
| Z+X per-window 2 shots vs classical AE | stream baseline (B=10) | matched false alarms (test units) | ZX-T2->CUSUM n=1+1 | AE h=1 | +0.051 | [+0.001, +0.108] | 2.5e-01 | 55 | reported | - |
| Z+X per-window 2 shots vs QAE L=1 at 16 shots | stream baseline (B=10) | matched false alarms (test units) | ZX-T2->CUSUM n=1+1 | QAE L=1 shots=16 | +0.155 | [+0.104, +0.209] | 7.2e-07 | 55 | reported | - |
| Z+X per-window 2 shots vs QAE L=3 at infinite shots | stream baseline (B=10) | matched false alarms (test units) | ZX-T2->CUSUM n=1+1 | QAE L=3 | +0.163 | [+0.099, +0.234] | 6.6e-06 | 55 | reported | - |
| Z 1 shot vs QAE L=1 at 1 shot | stream baseline (B=10) | matched false alarms (test units) | Z-MEWMA multi n=1 | QAE L=1 shots=1 | -0.053 | [-0.117, +0.011] | 1.1e-01 | 55 | reported | - |
| Z 1 shot vs QAE L=3 at 1 shot | stream baseline (B=10) | matched false alarms (test units) | Z-MEWMA multi n=1 | QAE L=3 shots=1 | -0.154 | [-0.228, -0.081] | 3.9e-04 | 55 | reported | - |
| Z 16 shots vs QAE L=1 at 16 shots | stream baseline (B=10) | matched false alarms (test units) | Z-MEWMA multi n=16 | QAE L=1 shots=16 | -0.105 | [-0.171, -0.037] | 1.3e-03 | 55 | reported | - |
| Z 16 shots vs QAE L=3 at 16 shots | stream baseline (B=10) | matched false alarms (test units) | Z-MEWMA multi n=16 | QAE L=3 shots=16 | -0.107 | [-0.193, -0.015] | 6.8e-03 | 55 | reported | - |
| Z+X 16 shots vs QAE L=1 at 16 shots | stream baseline (B=10) | matched false alarms (test units) | ZX-MEWMA multi n=8+8 | QAE L=1 shots=16 | +0.097 | [+0.056, +0.143] | 9.3e-05 | 55 | reported | - |
| Z+X 16 shots vs QAE L=3 at 16 shots | stream baseline (B=10) | matched false alarms (test units) | ZX-MEWMA multi n=8+8 | QAE L=3 shots=16 | +0.095 | [+0.021, +0.176] | 4.8e-02 | 55 | reported | - |
| Z+X 16 shots vs QAE L=1 at infinite shots | stream baseline (B=10) | matched false alarms (test units) | ZX-MEWMA multi n=8+8 | QAE L=1 | +0.128 | [+0.083, +0.173] | 5.6e-06 | 55 | reported | - |
| Z+X 16 shots vs QAE L=3 at infinite shots | stream baseline (B=10) | matched false alarms (test units) | ZX-MEWMA multi n=8+8 | QAE L=3 | +0.105 | [+0.036, +0.180] | 1.0e-02 | 55 | reported | - |
| Z+X 2 shots vs QAE L=1 at infinite shots | stream baseline (B=10) | matched false alarms (test units) | ZX-MEWMA multi n=1+1 | QAE L=1 | +0.075 | [+0.032, +0.122] | 3.9e-03 | 55 | reported | - |
| Z+X 2 shots vs Z 2 shots | stream baseline (B=10) | matched false alarms (test units) | ZX-MEWMA multi n=1+1 | Z-MEWMA multi n=2 | +0.179 | [+0.129, +0.236] | 1.6e-07 | 55 | reported | - |
| Z+X readout error, 16 shots | stream baseline (B=10) | matched false alarms (test units) | ZX-MEWMA multi n=8+8 + readout error | ZX-MEWMA multi n=8+8 | -0.002 | [-0.031, +0.027] | 9.4e-01 | 55 | reported | - |
| Z readout error, 16 shots | stream baseline (B=10) | matched false alarms (test units) | Z-MEWMA multi n=16 + readout error | Z-MEWMA multi n=16 | -0.010 | [-0.033, +0.012] | 4.7e-01 | 55 | reported | - |
| classical two-moment chart vs classical chart | stream baseline (B=10) | matched false alarms (test units) | Classical two-moment MEWMA multi | Classical MEWMA multi | +0.118 | [+0.077, +0.165] | 4.8e-06 | 55 | reported | - |
| classical chart vs per-window score | stream baseline (B=10) | matched false alarms (test units) | Classical MEWMA multi | Classical T2->CUSUM | -0.142 | [-0.188, -0.101] | 1.1e-07 | 55 | reported | - |
| Z+X 16 shots vs classical AE | stream baseline (B=10) | matched false alarms (test units) | ZX-MEWMA multi n=8+8 | AE h=1 | -0.007 | [-0.061, +0.055] | 2.9e-01 | 55 | reported | - |
| QAE L=1 vs matched AE | stream baseline (B=10) | matched false alarms (test units) | QAE L=1 | AE h=1 | -0.134 | [-0.198, -0.066] | 5.5e-05 | 55 | reported | - |
| P2 | population reference (B=0) | validation | Z-MEWMA multi n=16 | Classical MEWMA multi | +0.017 | [-0.009, +0.044] | 2.5e-01 | 55 | lower CI bound > -0.02 | SUPPORTED (secondary) |
| P3 | population reference (B=0) | validation | Z-MEWMA multi n=1 | Z-T2->CUSUM n=1 | +0.089 | [-0.010, +0.183] | 2.8e-01 | 55 | mean > 0.10 and lower CI bound > 0 | NOT SUPPORTED (secondary) |
| P5 | population reference (B=0) | validation | Z-MEWMA multi n=16 | Classical T2->CUSUM | -0.055 | [-0.085, -0.027] | 8.8e-04 | 55 | lower CI bound > -0.02 | NOT SUPPORTED (secondary) |
| T1 | population reference (B=0) | validation | ZX-MEWMA multi n=8+8 | Z-MEWMA multi n=16 | -0.148 | [-0.193, -0.105] | 4.3e-08 | 55 | lower CI bound > 0 | NOT SUPPORTED (secondary) |
| T2 | population reference (B=0) | validation | ZX-MEWMA multi n=8+8 | Classical two-moment MEWMA multi | +0.031 | [-0.003, +0.063] | 3.7e-02 | 55 | lower CI bound > -0.02 | SUPPORTED (secondary) |
| T3 | population reference (B=0) | validation | ZX-MEWMA multi n=8+8 | Classical T2->CUSUM | -0.203 | [-0.252, -0.159] | 1.6e-09 | 55 | lower CI bound > -0.02 | NOT SUPPORTED (secondary) |
| T4 | population reference (B=0) | validation | ZX-MEWMA multi n=1+1 | ZX-T2->CUSUM n=1+1 | -0.038 | [-0.076, +0.000] | 2.9e-02 | 55 | mean > 0.10 and lower CI bound > 0 | NOT SUPPORTED (secondary) |
| E2 (confirmatory on PAMAP2 only) | population reference (B=0) | validation | ZX-T2->CUSUM n=1+1 | ZX-MEWMA multi n=1+1 | +0.038 | [-0.000, +0.076] | 2.9e-02 | 55 | lower CI bound > 0 | NOT SUPPORTED (secondary) |
| Z+X per-window 2 shots vs classical per-window score | population reference (B=0) | validation | ZX-T2->CUSUM n=1+1 | Classical T2->CUSUM | -0.241 | [-0.303, -0.182] | 5.4e-09 | 55 | reported | - |
| Z+X per-window 2 shots vs classical AE | population reference (B=0) | validation | ZX-T2->CUSUM n=1+1 | AE h=1 | -0.226 | [-0.307, -0.150] | 1.0e-06 | 55 | reported | - |
| Z+X 2 shots vs Z 2 shots | population reference (B=0) | validation | ZX-MEWMA multi n=1+1 | Z-MEWMA multi n=2 | -0.169 | [-0.234, -0.104] | 1.8e-05 | 55 | reported | - |
| Z+X readout error, 16 shots | population reference (B=0) | validation | ZX-MEWMA multi n=8+8 + readout error | ZX-MEWMA multi n=8+8 | +0.013 | [-0.020, +0.047] | 6.1e-01 | 55 | reported | - |
| Z readout error, 16 shots | population reference (B=0) | validation | Z-MEWMA multi n=16 + readout error | Z-MEWMA multi n=16 | +0.005 | [-0.019, +0.028] | 6.9e-01 | 55 | reported | - |
| classical two-moment chart vs classical chart | population reference (B=0) | validation | Classical two-moment MEWMA multi | Classical MEWMA multi | -0.162 | [-0.215, -0.108] | 2.3e-06 | 55 | reported | - |
| classical chart vs per-window score | population reference (B=0) | validation | Classical MEWMA multi | Classical T2->CUSUM | -0.072 | [-0.097, -0.049] | 2.9e-06 | 55 | reported | - |
| Z+X 16 shots vs classical AE | population reference (B=0) | validation | ZX-MEWMA multi n=8+8 | AE h=1 | -0.188 | [-0.260, -0.121] | 1.4e-06 | 55 | reported | - |
| P4 | stream baseline vs population reference | validation | Z-MEWMA multi n=16 (B=10) | Z-MEWMA multi n=16 (B=0) | -0.247 | [-0.313, -0.184] | 2.3e-08 | 55 | lower CI bound > 0 | NOT SUPPORTED |
| baseline effect | stream baseline vs population reference | validation | ZX-MEWMA multi n=8+8 (B=10) | ZX-MEWMA multi n=8+8 (B=0) | +0.126 | [+0.068, +0.182] | 1.5e-04 | 55 | reported | - |
| baseline effect | stream baseline vs population reference | validation | Z-MEWMA multi n=1 (B=10) | Z-MEWMA multi n=1 (B=0) | -0.083 | [-0.138, -0.031] | 8.2e-03 | 55 | reported | - |
| baseline effect | stream baseline vs population reference | validation | Classical MEWMA multi (B=10) | Classical MEWMA multi (B=0) | -0.136 | [-0.197, -0.073] | 1.4e-04 | 55 | reported | - |
| baseline effect | stream baseline vs population reference | validation | Classical T2->CUSUM (B=10) | Classical T2->CUSUM (B=0) | -0.088 | [-0.148, -0.035] | 4.5e-03 | 55 | reported | - |