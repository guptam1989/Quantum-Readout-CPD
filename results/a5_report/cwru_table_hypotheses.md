| Test | Reference | Calibration | A | B | F1 diff (A-B) | 95% CI | p | Cells | Criterion | Outcome |
|---|---|---|---|---|---|---|---|---|---|---|
| P1 | stream baseline (B=10) | validation | Z-MEWMA multi n=1 | QAE L=1 | -0.004 | [-0.010, +0.000] | 1.6e-01 | 45 | lower CI bound > 0 | NOT SUPPORTED |
| P1b | stream baseline (B=10) | validation | Z-MEWMA multi n=1 | QAE L=3 | +0.000 | [-0.008, +0.008] | 1.0e+00 | 45 | lower CI bound > 0 | NOT SUPPORTED |
| P2 | stream baseline (B=10) | validation | Z-MEWMA multi n=16 | Classical MEWMA multi | -0.002 | [-0.006, +0.000] | 3.2e-01 | 45 | lower CI bound > -0.02 | SUPPORTED |
| P3 | stream baseline (B=10) | validation | Z-MEWMA multi n=1 | Z-T2->CUSUM n=1 | +0.584 | [+0.440, +0.717] | 3.8e-07 | 45 | mean > 0.10 and lower CI bound > 0 | SUPPORTED |
| P5 | stream baseline (B=10) | validation | Z-MEWMA multi n=16 | Classical T2->CUSUM | -0.002 | [-0.006, +0.000] | 3.2e-01 | 45 | lower CI bound > -0.02 | SUPPORTED |
| T1 | stream baseline (B=10) | validation | ZX-MEWMA multi n=8+8 | Z-MEWMA multi n=16 | +0.000 | [-0.006, +0.006] | 1.0e+00 | 45 | lower CI bound > 0 | NOT SUPPORTED |
| T2 | stream baseline (B=10) | validation | ZX-MEWMA multi n=8+8 | Classical two-moment MEWMA multi | -0.002 | [-0.006, +0.000] | 3.2e-01 | 45 | lower CI bound > -0.02 | SUPPORTED |
| T3 | stream baseline (B=10) | validation | ZX-MEWMA multi n=8+8 | Classical T2->CUSUM | -0.002 | [-0.006, +0.000] | 3.2e-01 | 45 | lower CI bound > -0.02 | SUPPORTED |
| T4 | stream baseline (B=10) | validation | ZX-MEWMA multi n=1+1 | ZX-T2->CUSUM n=1+1 | +0.004 | [-0.004, +0.012] | 3.2e-01 | 45 | mean > 0.10 and lower CI bound > 0 | NOT SUPPORTED |
| E1 (confirmatory on PAMAP2 only) | stream baseline (B=10) | validation | ZX-T2->CUSUM n=1+1 | QAE L=1 | -0.006 | [-0.014, +0.000] | 8.3e-02 | 45 | lower CI bound > -0.02 | SUPPORTED |
| E2 (confirmatory on PAMAP2 only) | stream baseline (B=10) | validation | ZX-T2->CUSUM n=1+1 | ZX-MEWMA multi n=1+1 | -0.004 | [-0.012, +0.004] | 3.2e-01 | 45 | lower CI bound > 0 | NOT SUPPORTED |
| Z+X per-window 2 shots vs classical per-window score | stream baseline (B=10) | validation | ZX-T2->CUSUM n=1+1 | Classical T2->CUSUM | -0.006 | [-0.014, +0.000] | 8.3e-02 | 45 | reported | - |
| Z+X per-window 2 shots vs classical AE | stream baseline (B=10) | validation | ZX-T2->CUSUM n=1+1 | AE h=1 | -0.006 | [-0.012, +0.000] | 8.3e-02 | 45 | reported | - |
| Z+X per-window 2 shots vs QAE L=1 at 16 shots | stream baseline (B=10) | validation | ZX-T2->CUSUM n=1+1 | QAE L=1 shots=16 | +0.000 | [-0.010, +0.010] | 1.0e+00 | 45 | reported | - |
| Z+X per-window 2 shots vs QAE L=3 at infinite shots | stream baseline (B=10) | validation | ZX-T2->CUSUM n=1+1 | QAE L=3 | -0.002 | [-0.010, +0.006] | 6.5e-01 | 45 | reported | - |
| Z 1 shot vs QAE L=1 at 1 shot | stream baseline (B=10) | validation | Z-MEWMA multi n=1 | QAE L=1 shots=1 | +0.183 | [+0.137, +0.234] | 1.1e-07 | 45 | reported | - |
| Z 1 shot vs QAE L=3 at 1 shot | stream baseline (B=10) | validation | Z-MEWMA multi n=1 | QAE L=3 shots=1 | +0.033 | [+0.016, +0.051] | 8.0e-04 | 45 | reported | - |
| Z 16 shots vs QAE L=1 at 16 shots | stream baseline (B=10) | validation | Z-MEWMA multi n=16 | QAE L=1 shots=16 | +0.004 | [-0.004, +0.012] | 3.2e-01 | 45 | reported | - |
| Z 16 shots vs QAE L=3 at 16 shots | stream baseline (B=10) | validation | Z-MEWMA multi n=16 | QAE L=3 shots=16 | +0.008 | [+0.000, +0.018] | 1.0e-01 | 45 | reported | - |
| Z+X 16 shots vs QAE L=1 at 16 shots | stream baseline (B=10) | validation | ZX-MEWMA multi n=8+8 | QAE L=1 shots=16 | +0.004 | [-0.004, +0.012] | 3.2e-01 | 45 | reported | - |
| Z+X 16 shots vs QAE L=3 at 16 shots | stream baseline (B=10) | validation | ZX-MEWMA multi n=8+8 | QAE L=3 shots=16 | +0.008 | [+0.000, +0.018] | 1.0e-01 | 45 | reported | - |
| Z+X 16 shots vs QAE L=1 at infinite shots | stream baseline (B=10) | validation | ZX-MEWMA multi n=8+8 | QAE L=1 | -0.002 | [-0.006, +0.000] | 3.2e-01 | 45 | reported | - |
| Z+X 16 shots vs QAE L=3 at infinite shots | stream baseline (B=10) | validation | ZX-MEWMA multi n=8+8 | QAE L=3 | +0.002 | [-0.004, +0.008] | 5.6e-01 | 45 | reported | - |
| Z+X 2 shots vs QAE L=1 at infinite shots | stream baseline (B=10) | validation | ZX-MEWMA multi n=1+1 | QAE L=1 | -0.002 | [-0.006, +0.000] | 3.2e-01 | 45 | reported | - |
| Z+X 2 shots vs Z 2 shots | stream baseline (B=10) | validation | ZX-MEWMA multi n=1+1 | Z-MEWMA multi n=2 | +0.002 | [-0.004, +0.008] | 5.6e-01 | 45 | reported | - |
| Z+X readout error, 16 shots | stream baseline (B=10) | validation | ZX-MEWMA multi n=8+8 + readout error | ZX-MEWMA multi n=8+8 | -0.002 | [-0.008, +0.004] | 5.6e-01 | 45 | reported | - |
| Z readout error, 16 shots | stream baseline (B=10) | validation | Z-MEWMA multi n=16 + readout error | Z-MEWMA multi n=16 | -0.002 | [-0.006, +0.000] | 3.2e-01 | 45 | reported | - |
| classical two-moment chart vs classical chart | stream baseline (B=10) | validation | Classical two-moment MEWMA multi | Classical MEWMA multi | +0.000 | [+0.000, +0.000] | 1.0e+00 | 45 | reported | - |
| classical chart vs per-window score | stream baseline (B=10) | validation | Classical MEWMA multi | Classical T2->CUSUM | +0.000 | [+0.000, +0.000] | 1.0e+00 | 45 | reported | - |
| Z+X 16 shots vs classical AE | stream baseline (B=10) | validation | ZX-MEWMA multi n=8+8 | AE h=1 | -0.002 | [-0.006, +0.000] | 3.2e-01 | 45 | reported | - |
| QAE L=1 vs matched AE | stream baseline (B=10) | validation | QAE L=1 | AE h=1 | +0.000 | [+0.000, +0.000] | 1.0e+00 | 45 | reported | - |
| P1 | stream baseline (B=10) | matched false alarms (test units) | Z-MEWMA multi n=1 | QAE L=1 | -0.004 | [-0.010, +0.000] | 1.6e-01 | 45 | lower CI bound > 0 | NOT SUPPORTED (secondary) |
| P1b | stream baseline (B=10) | matched false alarms (test units) | Z-MEWMA multi n=1 | QAE L=3 | +0.000 | [-0.006, +0.006] | 1.0e+00 | 45 | lower CI bound > 0 | NOT SUPPORTED (secondary) |
| P2 | stream baseline (B=10) | matched false alarms (test units) | Z-MEWMA multi n=16 | Classical MEWMA multi | -0.002 | [-0.006, +0.000] | 3.2e-01 | 45 | lower CI bound > -0.02 | SUPPORTED (secondary) |
| P3 | stream baseline (B=10) | matched false alarms (test units) | Z-MEWMA multi n=1 | Z-T2->CUSUM n=1 | +0.597 | [+0.454, +0.732] | 2.9e-07 | 45 | mean > 0.10 and lower CI bound > 0 | SUPPORTED (secondary) |
| P5 | stream baseline (B=10) | matched false alarms (test units) | Z-MEWMA multi n=16 | Classical T2->CUSUM | -0.002 | [-0.008, +0.004] | 5.6e-01 | 45 | lower CI bound > -0.02 | SUPPORTED (secondary) |
| T1 | stream baseline (B=10) | matched false alarms (test units) | ZX-MEWMA multi n=8+8 | Z-MEWMA multi n=16 | +0.000 | [-0.008, +0.008] | 1.0e+00 | 45 | lower CI bound > 0 | NOT SUPPORTED (secondary) |
| T2 | stream baseline (B=10) | matched false alarms (test units) | ZX-MEWMA multi n=8+8 | Classical two-moment MEWMA multi | -0.002 | [-0.006, +0.000] | 3.2e-01 | 45 | lower CI bound > -0.02 | SUPPORTED (secondary) |
| T3 | stream baseline (B=10) | matched false alarms (test units) | ZX-MEWMA multi n=8+8 | Classical T2->CUSUM | -0.002 | [-0.006, +0.000] | 3.2e-01 | 45 | lower CI bound > -0.02 | SUPPORTED (secondary) |
| T4 | stream baseline (B=10) | matched false alarms (test units) | ZX-MEWMA multi n=1+1 | ZX-T2->CUSUM n=1+1 | +0.006 | [+0.000, +0.014] | 8.3e-02 | 45 | mean > 0.10 and lower CI bound > 0 | NOT SUPPORTED (secondary) |
| E1 (confirmatory on PAMAP2 only) | stream baseline (B=10) | matched false alarms (test units) | ZX-T2->CUSUM n=1+1 | QAE L=1 | -0.008 | [-0.016, -0.002] | 4.6e-02 | 45 | lower CI bound > -0.02 | SUPPORTED (secondary) |
| E2 (confirmatory on PAMAP2 only) | stream baseline (B=10) | matched false alarms (test units) | ZX-T2->CUSUM n=1+1 | ZX-MEWMA multi n=1+1 | -0.006 | [-0.014, +0.000] | 8.3e-02 | 45 | lower CI bound > 0 | NOT SUPPORTED (secondary) |
| Z+X per-window 2 shots vs classical per-window score | stream baseline (B=10) | matched false alarms (test units) | ZX-T2->CUSUM n=1+1 | Classical T2->CUSUM | -0.006 | [-0.014, +0.000] | 8.3e-02 | 45 | reported | - |
| Z+X per-window 2 shots vs classical AE | stream baseline (B=10) | matched false alarms (test units) | ZX-T2->CUSUM n=1+1 | AE h=1 | -0.008 | [-0.016, -0.002] | 4.6e-02 | 45 | reported | - |
| Z+X per-window 2 shots vs QAE L=1 at 16 shots | stream baseline (B=10) | matched false alarms (test units) | ZX-T2->CUSUM n=1+1 | QAE L=1 shots=16 | -0.002 | [-0.012, +0.008] | 7.1e-01 | 45 | reported | - |
| Z+X per-window 2 shots vs QAE L=3 at infinite shots | stream baseline (B=10) | matched false alarms (test units) | ZX-T2->CUSUM n=1+1 | QAE L=3 | -0.004 | [-0.012, +0.004] | 3.2e-01 | 45 | reported | - |
| Z 1 shot vs QAE L=1 at 1 shot | stream baseline (B=10) | matched false alarms (test units) | Z-MEWMA multi n=1 | QAE L=1 shots=1 | +0.166 | [+0.116, +0.216] | 1.6e-06 | 45 | reported | - |
| Z 1 shot vs QAE L=3 at 1 shot | stream baseline (B=10) | matched false alarms (test units) | Z-MEWMA multi n=1 | QAE L=3 shots=1 | +0.023 | [+0.009, +0.037] | 1.9e-03 | 45 | reported | - |
| Z 16 shots vs QAE L=1 at 16 shots | stream baseline (B=10) | matched false alarms (test units) | Z-MEWMA multi n=16 | QAE L=1 shots=16 | +0.002 | [-0.006, +0.010] | 6.5e-01 | 45 | reported | - |
| Z 16 shots vs QAE L=3 at 16 shots | stream baseline (B=10) | matched false alarms (test units) | Z-MEWMA multi n=16 | QAE L=3 shots=16 | +0.002 | [-0.004, +0.008] | 5.6e-01 | 45 | reported | - |
| Z+X 16 shots vs QAE L=1 at 16 shots | stream baseline (B=10) | matched false alarms (test units) | ZX-MEWMA multi n=8+8 | QAE L=1 shots=16 | +0.002 | [-0.006, +0.010] | 6.5e-01 | 45 | reported | - |
| Z+X 16 shots vs QAE L=3 at 16 shots | stream baseline (B=10) | matched false alarms (test units) | ZX-MEWMA multi n=8+8 | QAE L=3 shots=16 | +0.002 | [-0.006, +0.010] | 6.5e-01 | 45 | reported | - |
| Z+X 16 shots vs QAE L=1 at infinite shots | stream baseline (B=10) | matched false alarms (test units) | ZX-MEWMA multi n=8+8 | QAE L=1 | -0.004 | [-0.010, +0.000] | 1.6e-01 | 45 | reported | - |
| Z+X 16 shots vs QAE L=3 at infinite shots | stream baseline (B=10) | matched false alarms (test units) | ZX-MEWMA multi n=8+8 | QAE L=3 | +0.000 | [-0.006, +0.006] | 1.0e+00 | 45 | reported | - |
| Z+X 2 shots vs QAE L=1 at infinite shots | stream baseline (B=10) | matched false alarms (test units) | ZX-MEWMA multi n=1+1 | QAE L=1 | -0.002 | [-0.006, +0.000] | 3.2e-01 | 45 | reported | - |
| Z+X 2 shots vs Z 2 shots | stream baseline (B=10) | matched false alarms (test units) | ZX-MEWMA multi n=1+1 | Z-MEWMA multi n=2 | +0.002 | [-0.004, +0.010] | 5.6e-01 | 45 | reported | - |
| Z+X readout error, 16 shots | stream baseline (B=10) | matched false alarms (test units) | ZX-MEWMA multi n=8+8 + readout error | ZX-MEWMA multi n=8+8 | -0.004 | [-0.014, +0.006] | 4.1e-01 | 45 | reported | - |
| Z readout error, 16 shots | stream baseline (B=10) | matched false alarms (test units) | Z-MEWMA multi n=16 + readout error | Z-MEWMA multi n=16 | +0.002 | [+0.000, +0.006] | 3.2e-01 | 45 | reported | - |
| classical two-moment chart vs classical chart | stream baseline (B=10) | matched false alarms (test units) | Classical two-moment MEWMA multi | Classical MEWMA multi | +0.000 | [-0.006, +0.006] | 1.0e+00 | 45 | reported | - |
| classical chart vs per-window score | stream baseline (B=10) | matched false alarms (test units) | Classical MEWMA multi | Classical T2->CUSUM | +0.000 | [-0.006, +0.006] | 1.0e+00 | 45 | reported | - |
| Z+X 16 shots vs classical AE | stream baseline (B=10) | matched false alarms (test units) | ZX-MEWMA multi n=8+8 | AE h=1 | -0.004 | [-0.010, +0.000] | 1.6e-01 | 45 | reported | - |
| QAE L=1 vs matched AE | stream baseline (B=10) | matched false alarms (test units) | QAE L=1 | AE h=1 | +0.000 | [+0.000, +0.000] | 1.0e+00 | 45 | reported | - |
| P2 | population reference (B=0) | validation | Z-MEWMA multi n=16 | Classical MEWMA multi | +0.040 | [+0.011, +0.064] | 1.5e-04 | 45 | lower CI bound > -0.02 | SUPPORTED (secondary) |
| P3 | population reference (B=0) | validation | Z-MEWMA multi n=1 | Z-T2->CUSUM n=1 | +0.109 | [+0.051, +0.176] | 3.5e-03 | 45 | mean > 0.10 and lower CI bound > 0 | SUPPORTED (secondary) |
| P5 | population reference (B=0) | validation | Z-MEWMA multi n=16 | Classical T2->CUSUM | +0.050 | [+0.018, +0.082] | 6.7e-05 | 45 | lower CI bound > -0.02 | SUPPORTED (secondary) |
| T1 | population reference (B=0) | validation | ZX-MEWMA multi n=8+8 | Z-MEWMA multi n=16 | +0.002 | [-0.010, +0.015] | 4.5e-01 | 45 | lower CI bound > 0 | NOT SUPPORTED (secondary) |
| T2 | population reference (B=0) | validation | ZX-MEWMA multi n=8+8 | Classical two-moment MEWMA multi | +0.102 | [+0.060, +0.144] | 6.6e-05 | 45 | lower CI bound > -0.02 | SUPPORTED (secondary) |
| T3 | population reference (B=0) | validation | ZX-MEWMA multi n=8+8 | Classical T2->CUSUM | +0.052 | [+0.025, +0.079] | 2.7e-04 | 45 | lower CI bound > -0.02 | SUPPORTED (secondary) |
| T4 | population reference (B=0) | validation | ZX-MEWMA multi n=1+1 | ZX-T2->CUSUM n=1+1 | +0.005 | [-0.025, +0.041] | 9.0e-01 | 45 | mean > 0.10 and lower CI bound > 0 | NOT SUPPORTED (secondary) |
| E2 (confirmatory on PAMAP2 only) | population reference (B=0) | validation | ZX-T2->CUSUM n=1+1 | ZX-MEWMA multi n=1+1 | -0.005 | [-0.042, +0.023] | 9.0e-01 | 45 | lower CI bound > 0 | NOT SUPPORTED (secondary) |
| Z+X per-window 2 shots vs classical per-window score | population reference (B=0) | validation | ZX-T2->CUSUM n=1+1 | Classical T2->CUSUM | +0.044 | [-0.045, +0.126] | 8.3e-02 | 45 | reported | - |
| Z+X per-window 2 shots vs classical AE | population reference (B=0) | validation | ZX-T2->CUSUM n=1+1 | AE h=1 | +0.001 | [-0.084, +0.080] | 4.2e-01 | 45 | reported | - |
| Z+X 2 shots vs Z 2 shots | population reference (B=0) | validation | ZX-MEWMA multi n=1+1 | Z-MEWMA multi n=2 | -0.092 | [-0.148, -0.045] | 2.0e-04 | 45 | reported | - |
| Z+X readout error, 16 shots | population reference (B=0) | validation | ZX-MEWMA multi n=8+8 + readout error | ZX-MEWMA multi n=8+8 | -0.004 | [-0.023, +0.015] | 7.6e-01 | 45 | reported | - |
| Z readout error, 16 shots | population reference (B=0) | validation | Z-MEWMA multi n=16 + readout error | Z-MEWMA multi n=16 | +0.001 | [-0.031, +0.023] | 5.9e-02 | 45 | reported | - |
| classical two-moment chart vs classical chart | population reference (B=0) | validation | Classical two-moment MEWMA multi | Classical MEWMA multi | -0.060 | [-0.091, -0.033] | 1.8e-04 | 45 | reported | - |
| classical chart vs per-window score | population reference (B=0) | validation | Classical MEWMA multi | Classical T2->CUSUM | +0.010 | [-0.003, +0.025] | 1.9e-01 | 45 | reported | - |
| Z+X 16 shots vs classical AE | population reference (B=0) | validation | ZX-MEWMA multi n=8+8 | AE h=1 | +0.009 | [-0.009, +0.025] | 9.4e-02 | 45 | reported | - |
| P4 | stream baseline vs population reference | validation | Z-MEWMA multi n=16 (B=10) | Z-MEWMA multi n=16 (B=0) | +0.345 | [+0.227, +0.464] | 5.3e-05 | 45 | lower CI bound > 0 | SUPPORTED |
| baseline effect | stream baseline vs population reference | validation | ZX-MEWMA multi n=8+8 (B=10) | ZX-MEWMA multi n=8+8 (B=0) | +0.344 | [+0.231, +0.467] | 2.7e-05 | 45 | reported | - |
| baseline effect | stream baseline vs population reference | validation | Z-MEWMA multi n=1 (B=10) | Z-MEWMA multi n=1 (B=0) | +0.241 | [+0.156, +0.325] | 2.6e-05 | 45 | reported | - |
| baseline effect | stream baseline vs population reference | validation | Classical MEWMA multi (B=10) | Classical MEWMA multi (B=0) | +0.388 | [+0.263, +0.512] | 7.3e-06 | 45 | reported | - |
| baseline effect | stream baseline vs population reference | validation | Classical T2->CUSUM (B=10) | Classical T2->CUSUM (B=0) | +0.397 | [+0.277, +0.518] | 5.4e-06 | 45 | reported | - |