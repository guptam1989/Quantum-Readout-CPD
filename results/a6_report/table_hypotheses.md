| Test | Dataset | Status | A | B | F1 diff (A-B) | 95% CI | Wilcoxon p | Cells | Criterion | Outcome |
|---|---|---|---|---|---|---|---|---|---|---|
| C1a | HARTH | confirmatory | Z+X combined, 1+1 shots | Z+X chart, 1+1 shots | -0.005 | [-0.027, +0.014] | 7.9e-01 | 171 | lower CI > -0.02 | NOT SUPPORTED |
| C1b | HARTH | confirmatory | Z+X combined, 1+1 shots | Z+X per-window score, 1+1 shots | -0.008 | [-0.034, +0.015] | 2.5e-01 | 171 | lower CI > -0.02 | NOT SUPPORTED |
| C2 | HARTH | confirmatory | Z+X combined, 8+8 shots | Trained QAE L=1, exact | +0.042 | [+0.011, +0.074] | 6.7e-02 | 171 | lower CI > -0.02 | SUPPORTED |
| C3 | HARTH | confirmatory | Z+X combined, 8+8 shots | Classical two-moment combined | +0.045 | [+0.021, +0.073] | 1.2e-03 | 171 | lower CI > -0.02 | SUPPORTED |
| combined 8+8 vs chart 8+8 | HARTH | reported | Z+X combined, 8+8 shots | Z+X chart, 8+8 shots | +0.026 | [+0.008, +0.048] | 6.3e-03 | 171 | - | - |
| combined 8+8 vs per-window 8+8 | HARTH | reported | Z+X combined, 8+8 shots | Z+X per-window score, 8+8 shots | +0.009 | [-0.016, +0.038] | 1.9e-01 | 171 | - | - |
| combined 1+1 vs QAE L=1 exact | HARTH | reported | Z+X combined, 1+1 shots | Trained QAE L=1, exact | +0.067 | [+0.030, +0.103] | 4.5e-03 | 171 | - | - |
| combined 1+1 vs QAE L=1 at 1 shot | HARTH | reported | Z+X combined, 1+1 shots | Trained QAE L=1, 1 shot | +0.208 | [+0.169, +0.245] | 3.8e-18 | 171 | - | - |
| combined 8+8 vs QAE L=1 at 16 shots | HARTH | reported | Z+X combined, 8+8 shots | Trained QAE L=1, 16 shots | +0.026 | [-0.008, +0.062] | 3.3e-01 | 171 | - | - |
| combined 8+8 vs AE h=1 | HARTH | reported | Z+X combined, 8+8 shots | Classical AE h=1 | -0.026 | [-0.062, +0.010] | 4.5e-03 | 171 | - | - |
| combined 8+8 vs classical per-window T2 | HARTH | reported | Z+X combined, 8+8 shots | Classical per-window T2 | +0.158 | [+0.113, +0.204] | 1.8e-10 | 171 | - | - |
| classical two-moment combined: LW vs sample | HARTH | reported | Classical two-moment combined, LW | Classical two-moment combined | -0.000 | [-0.001, +0.000] | 7.2e-01 | 171 | - | - |
| classical chart: LW vs sample | HARTH | reported | Classical MEWMA multi LW | Classical chart | +0.002 | [+0.000, +0.004] | 2.8e-02 | 171 | - | - |
| classical per-window T2: LW vs sample | HARTH | reported | Classical per-window T2, LW | Classical per-window T2 | +0.001 | [+0.000, +0.001] | 1.8e-01 | 171 | - | - |
| QAE L=1 vs AE h=1 | HARTH | reported | Trained QAE L=1, exact | Classical AE h=1 | -0.068 | [-0.105, -0.033] | 4.3e-05 | 171 | - | - |
| C1a | HAR70+ | confirmatory | Z+X combined, 1+1 shots | Z+X chart, 1+1 shots | +0.002 | [-0.010, +0.014] | 4.5e-01 | 82 | lower CI > -0.02 | SUPPORTED |
| C1b | HAR70+ | confirmatory | Z+X combined, 1+1 shots | Z+X per-window score, 1+1 shots | +0.016 | [+0.001, +0.033] | 5.4e-02 | 82 | lower CI > -0.02 | SUPPORTED |
| C2 | HAR70+ | confirmatory | Z+X combined, 8+8 shots | Trained QAE L=1, exact | +0.013 | [-0.013, +0.047] | 9.9e-01 | 82 | lower CI > -0.02 | SUPPORTED |
| C3 | HAR70+ | confirmatory | Z+X combined, 8+8 shots | Classical two-moment combined | +0.010 | [-0.018, +0.043] | 8.5e-01 | 82 | lower CI > -0.02 | SUPPORTED |
| combined 8+8 vs chart 8+8 | HAR70+ | reported | Z+X combined, 8+8 shots | Z+X chart, 8+8 shots | +0.014 | [-0.011, +0.047] | 6.1e-01 | 82 | - | - |
| combined 8+8 vs per-window 8+8 | HAR70+ | reported | Z+X combined, 8+8 shots | Z+X per-window score, 8+8 shots | -0.012 | [-0.027, +0.001] | 1.5e-01 | 82 | - | - |
| combined 1+1 vs QAE L=1 exact | HAR70+ | reported | Z+X combined, 1+1 shots | Trained QAE L=1, exact | -0.007 | [-0.050, +0.036] | 3.9e-01 | 82 | - | - |
| combined 1+1 vs QAE L=1 at 1 shot | HAR70+ | reported | Z+X combined, 1+1 shots | Trained QAE L=1, 1 shot | +0.339 | [+0.276, +0.404] | 3.2e-13 | 82 | - | - |
| combined 8+8 vs QAE L=1 at 16 shots | HAR70+ | reported | Z+X combined, 8+8 shots | Trained QAE L=1, 16 shots | +0.024 | [-0.010, +0.066] | 4.0e-01 | 82 | - | - |
| combined 8+8 vs AE h=1 | HAR70+ | reported | Z+X combined, 8+8 shots | Classical AE h=1 | -0.006 | [-0.028, +0.015] | 1.6e-01 | 82 | - | - |
| combined 8+8 vs classical per-window T2 | HAR70+ | reported | Z+X combined, 8+8 shots | Classical per-window T2 | +0.035 | [+0.002, +0.073] | 1.9e-01 | 82 | - | - |
| classical two-moment combined: LW vs sample | HAR70+ | reported | Classical two-moment combined, LW | Classical two-moment combined | +0.000 | [+0.000, +0.001] | 3.2e-01 | 82 | - | - |
| classical chart: LW vs sample | HAR70+ | reported | Classical MEWMA multi LW | Classical chart | +0.000 | [+0.000, +0.000] | 1.0e+00 | 82 | - | - |
| classical per-window T2: LW vs sample | HAR70+ | reported | Classical per-window T2, LW | Classical per-window T2 | +0.001 | [+0.000, +0.002] | 3.2e-01 | 82 | - | - |
| QAE L=1 vs AE h=1 | HAR70+ | reported | Trained QAE L=1, exact | Classical AE h=1 | -0.019 | [-0.054, +0.010] | 1.4e-01 | 82 | - | - |
| C1a | DSADS | confirmatory | Z+X combined, 1+1 shots | Z+X chart, 1+1 shots | +0.024 | [+0.016, +0.031] | 1.7e-09 | 360 | lower CI > -0.02 | SUPPORTED |
| C1b | DSADS | confirmatory | Z+X combined, 1+1 shots | Z+X per-window score, 1+1 shots | +0.004 | [-0.002, +0.010] | 1.5e-01 | 360 | lower CI > -0.02 | SUPPORTED |
| C2 | DSADS | confirmatory | Z+X combined, 8+8 shots | Trained QAE L=1, exact | +0.084 | [+0.066, +0.103] | 7.5e-22 | 360 | lower CI > -0.02 | SUPPORTED |
| C3 | DSADS | confirmatory | Z+X combined, 8+8 shots | Classical two-moment combined | -0.005 | [-0.011, +0.000] | 2.1e-02 | 360 | lower CI > -0.02 | SUPPORTED |
| combined 8+8 vs chart 8+8 | DSADS | reported | Z+X combined, 8+8 shots | Z+X chart, 8+8 shots | +0.020 | [+0.014, +0.026] | 5.6e-12 | 360 | - | - |
| combined 8+8 vs per-window 8+8 | DSADS | reported | Z+X combined, 8+8 shots | Z+X per-window score, 8+8 shots | -0.013 | [-0.020, -0.007] | 1.2e-06 | 360 | - | - |
| combined 1+1 vs QAE L=1 exact | DSADS | reported | Z+X combined, 1+1 shots | Trained QAE L=1, exact | +0.037 | [+0.021, +0.054] | 1.3e-04 | 360 | - | - |
| combined 1+1 vs QAE L=1 at 1 shot | DSADS | reported | Z+X combined, 1+1 shots | Trained QAE L=1, 1 shot | +0.438 | [+0.414, +0.462] | 3.4e-59 | 360 | - | - |
| combined 8+8 vs QAE L=1 at 16 shots | DSADS | reported | Z+X combined, 8+8 shots | Trained QAE L=1, 16 shots | +0.089 | [+0.073, +0.107] | 1.7e-24 | 360 | - | - |
| combined 8+8 vs AE h=1 | DSADS | reported | Z+X combined, 8+8 shots | Classical AE h=1 | -0.006 | [-0.015, +0.003] | 4.6e-01 | 360 | - | - |
| combined 8+8 vs classical per-window T2 | DSADS | reported | Z+X combined, 8+8 shots | Classical per-window T2 | -0.007 | [-0.015, -0.000] | 2.1e-02 | 360 | - | - |
| classical two-moment combined: LW vs sample | DSADS | reported | Classical two-moment combined, LW | Classical two-moment combined | +0.001 | [-0.000, +0.002] | 1.1e-01 | 360 | - | - |
| classical chart: LW vs sample | DSADS | reported | Classical MEWMA multi LW | Classical chart | -0.000 | [-0.001, +0.001] | 1.0e+00 | 360 | - | - |
| classical per-window T2: LW vs sample | DSADS | reported | Classical per-window T2, LW | Classical per-window T2 | +0.001 | [+0.000, +0.002] | 1.0e-01 | 360 | - | - |
| QAE L=1 vs AE h=1 | DSADS | reported | Trained QAE L=1, exact | Classical AE h=1 | -0.090 | [-0.109, -0.072] | 3.6e-21 | 360 | - | - |
| C1a | Paderborn | confirmatory | Z+X combined, 1+1 shots | Z+X chart, 1+1 shots | -0.008 | [-0.014, -0.002] | 2.5e-02 | 260 | lower CI > -0.02 | SUPPORTED |
| C1b | Paderborn | confirmatory | Z+X combined, 1+1 shots | Z+X per-window score, 1+1 shots | +0.016 | [+0.010, +0.024] | 1.2e-05 | 260 | lower CI > -0.02 | SUPPORTED |
| C2 | Paderborn | confirmatory | Z+X combined, 8+8 shots | Trained QAE L=1, exact | -0.004 | [-0.013, +0.006] | 2.9e-01 | 260 | lower CI > -0.02 | SUPPORTED |
| C3 | Paderborn | confirmatory | Z+X combined, 8+8 shots | Classical two-moment combined | +0.019 | [+0.010, +0.028] | 1.2e-04 | 260 | lower CI > -0.02 | SUPPORTED |
| combined 8+8 vs chart 8+8 | Paderborn | reported | Z+X combined, 8+8 shots | Z+X chart, 8+8 shots | -0.004 | [-0.009, -0.000] | 2.4e-01 | 260 | - | - |
| combined 8+8 vs per-window 8+8 | Paderborn | reported | Z+X combined, 8+8 shots | Z+X per-window score, 8+8 shots | +0.004 | [-0.001, +0.008] | 1.5e-01 | 260 | - | - |
| combined 1+1 vs QAE L=1 exact | Paderborn | reported | Z+X combined, 1+1 shots | Trained QAE L=1, exact | +0.002 | [-0.007, +0.011] | 9.9e-01 | 260 | - | - |
| combined 1+1 vs QAE L=1 at 1 shot | Paderborn | reported | Z+X combined, 1+1 shots | Trained QAE L=1, 1 shot | +0.482 | [+0.447, +0.518] | 5.0e-43 | 260 | - | - |
| combined 8+8 vs QAE L=1 at 16 shots | Paderborn | reported | Z+X combined, 8+8 shots | Trained QAE L=1, 16 shots | +0.007 | [-0.005, +0.020] | 1.6e-01 | 260 | - | - |
| combined 8+8 vs AE h=1 | Paderborn | reported | Z+X combined, 8+8 shots | Classical AE h=1 | +0.007 | [+0.000, +0.014] | 3.8e-02 | 260 | - | - |
| combined 8+8 vs classical per-window T2 | Paderborn | reported | Z+X combined, 8+8 shots | Classical per-window T2 | +0.012 | [+0.005, +0.020] | 1.3e-03 | 260 | - | - |
| classical two-moment combined: LW vs sample | Paderborn | reported | Classical two-moment combined, LW | Classical two-moment combined | -0.000 | [-0.001, +0.001] | 1.0e+00 | 260 | - | - |
| classical chart: LW vs sample | Paderborn | reported | Classical MEWMA multi LW | Classical chart | +0.000 | [-0.001, +0.001] | 6.5e-01 | 260 | - | - |
| classical per-window T2: LW vs sample | Paderborn | reported | Classical per-window T2, LW | Classical per-window T2 | +0.000 | [-0.001, +0.001] | 1.0e+00 | 260 | - | - |
| QAE L=1 vs AE h=1 | Paderborn | reported | Trained QAE L=1, exact | Classical AE h=1 | +0.011 | [+0.003, +0.020] | 2.2e-02 | 260 | - | - |
| C1a | USC-HAD | development data (post hoc) | Z+X combined, 1+1 shots | Z+X chart, 1+1 shots | +0.008 | [+0.001, +0.014] | 6.6e-03 | 220 | lower CI > -0.02 | meets criterion |
| C1b | USC-HAD | development data (post hoc) | Z+X combined, 1+1 shots | Z+X per-window score, 1+1 shots | +0.006 | [-0.000, +0.013] | 5.5e-02 | 220 | lower CI > -0.02 | meets criterion |
| C2 | USC-HAD | development data (post hoc) | Z+X combined, 8+8 shots | Trained QAE L=1, exact | +0.061 | [+0.042, +0.082] | 3.6e-08 | 220 | lower CI > -0.02 | meets criterion |
| C3 | USC-HAD | development data (post hoc) | Z+X combined, 8+8 shots | Classical two-moment combined | -0.001 | [-0.009, +0.008] | 7.3e-01 | 220 | lower CI > -0.02 | meets criterion |
| combined 8+8 vs chart 8+8 | USC-HAD | reported | Z+X combined, 8+8 shots | Z+X chart, 8+8 shots | +0.005 | [+0.000, +0.009] | 2.4e-02 | 220 | - | - |
| combined 8+8 vs per-window 8+8 | USC-HAD | reported | Z+X combined, 8+8 shots | Z+X per-window score, 8+8 shots | -0.017 | [-0.023, -0.011] | 1.7e-08 | 220 | - | - |
| combined 1+1 vs QAE L=1 exact | USC-HAD | reported | Z+X combined, 1+1 shots | Trained QAE L=1, exact | +0.040 | [+0.022, +0.058] | 6.7e-05 | 220 | - | - |
| combined 1+1 vs QAE L=1 at 1 shot | USC-HAD | reported | Z+X combined, 1+1 shots | Trained QAE L=1, 1 shot | +0.239 | [+0.214, +0.266] | 6.6e-35 | 220 | - | - |
| combined 8+8 vs QAE L=1 at 16 shots | USC-HAD | reported | Z+X combined, 8+8 shots | Trained QAE L=1, 16 shots | +0.053 | [+0.035, +0.072] | 2.8e-08 | 220 | - | - |
| combined 8+8 vs AE h=1 | USC-HAD | reported | Z+X combined, 8+8 shots | Classical AE h=1 | -0.028 | [-0.039, -0.017] | 2.1e-07 | 220 | - | - |
| combined 8+8 vs classical per-window T2 | USC-HAD | reported | Z+X combined, 8+8 shots | Classical per-window T2 | -0.008 | [-0.017, +0.001] | 6.9e-02 | 220 | - | - |
| classical two-moment combined: LW vs sample | USC-HAD | reported | Classical two-moment combined, LW | Classical two-moment combined | +0.002 | [+0.000, +0.004] | 4.1e-02 | 220 | - | - |
| classical chart: LW vs sample | USC-HAD | reported | Classical MEWMA multi LW | Classical chart | +0.001 | [-0.001, +0.002] | 2.6e-01 | 220 | - | - |
| classical per-window T2: LW vs sample | USC-HAD | reported | Classical per-window T2, LW | Classical per-window T2 | +0.001 | [+0.000, +0.002] | 6.8e-02 | 220 | - | - |
| QAE L=1 vs AE h=1 | USC-HAD | reported | Trained QAE L=1, exact | Classical AE h=1 | -0.089 | [-0.115, -0.065] | 2.5e-10 | 220 | - | - |
| C1a | MotionSense | development data (post hoc) | Z+X combined, 1+1 shots | Z+X chart, 1+1 shots | +0.043 | [+0.032, +0.055] | 3.3e-11 | 100 | lower CI > -0.02 | meets criterion |
| C1b | MotionSense | development data (post hoc) | Z+X combined, 1+1 shots | Z+X per-window score, 1+1 shots | -0.015 | [-0.022, -0.008] | 3.8e-05 | 100 | lower CI > -0.02 | does not meet criterion |
| C2 | MotionSense | development data (post hoc) | Z+X combined, 8+8 shots | Trained QAE L=1, exact | +0.038 | [+0.017, +0.059] | 2.8e-04 | 100 | lower CI > -0.02 | meets criterion |
| C3 | MotionSense | development data (post hoc) | Z+X combined, 8+8 shots | Classical two-moment combined | +0.004 | [-0.003, +0.012] | 4.1e-01 | 100 | lower CI > -0.02 | meets criterion |
| combined 8+8 vs chart 8+8 | MotionSense | reported | Z+X combined, 8+8 shots | Z+X chart, 8+8 shots | +0.018 | [+0.011, +0.026] | 9.0e-07 | 100 | - | - |
| combined 8+8 vs per-window 8+8 | MotionSense | reported | Z+X combined, 8+8 shots | Z+X per-window score, 8+8 shots | -0.016 | [-0.022, -0.011] | 6.3e-08 | 100 | - | - |
| combined 1+1 vs QAE L=1 exact | MotionSense | reported | Z+X combined, 1+1 shots | Trained QAE L=1, exact | +0.020 | [+0.004, +0.038] | 5.8e-02 | 100 | - | - |
| combined 1+1 vs QAE L=1 at 1 shot | MotionSense | reported | Z+X combined, 1+1 shots | Trained QAE L=1, 1 shot | +0.254 | [+0.223, +0.287] | 5.7e-18 | 100 | - | - |
| combined 8+8 vs QAE L=1 at 16 shots | MotionSense | reported | Z+X combined, 8+8 shots | Trained QAE L=1, 16 shots | +0.027 | [+0.008, +0.047] | 1.9e-03 | 100 | - | - |
| combined 8+8 vs AE h=1 | MotionSense | reported | Z+X combined, 8+8 shots | Classical AE h=1 | +0.007 | [-0.002, +0.017] | 3.5e-01 | 100 | - | - |
| combined 8+8 vs classical per-window T2 | MotionSense | reported | Z+X combined, 8+8 shots | Classical per-window T2 | +0.029 | [+0.011, +0.048] | 5.1e-02 | 100 | - | - |
| classical two-moment combined: LW vs sample | MotionSense | reported | Classical two-moment combined, LW | Classical two-moment combined | +0.000 | [-0.001, +0.001] | 9.2e-01 | 100 | - | - |
| classical chart: LW vs sample | MotionSense | reported | Classical MEWMA multi LW | Classical chart | -0.000 | [-0.001, +0.001] | 7.5e-01 | 100 | - | - |
| classical per-window T2: LW vs sample | MotionSense | reported | Classical per-window T2, LW | Classical per-window T2 | -0.001 | [-0.001, +0.000] | 1.1e-01 | 100 | - | - |
| QAE L=1 vs AE h=1 | MotionSense | reported | Trained QAE L=1, exact | Classical AE h=1 | -0.031 | [-0.051, -0.012] | 1.1e-03 | 100 | - | - |
| C1a | WISDM | development data (post hoc) | Z+X combined, 1+1 shots | Z+X chart, 1+1 shots | +0.025 | [+0.016, +0.034] | 9.5e-07 | 100 | lower CI > -0.02 | meets criterion |
| C1b | WISDM | development data (post hoc) | Z+X combined, 1+1 shots | Z+X per-window score, 1+1 shots | -0.020 | [-0.029, -0.012] | 5.0e-05 | 100 | lower CI > -0.02 | does not meet criterion |
| C2 | WISDM | development data (post hoc) | Z+X combined, 8+8 shots | Trained QAE L=1, exact | -0.044 | [-0.066, -0.025] | 8.7e-05 | 100 | lower CI > -0.02 | does not meet criterion |
| C3 | WISDM | development data (post hoc) | Z+X combined, 8+8 shots | Classical two-moment combined | +0.022 | [+0.008, +0.037] | 2.3e-02 | 100 | lower CI > -0.02 | meets criterion |
| combined 8+8 vs chart 8+8 | WISDM | reported | Z+X combined, 8+8 shots | Z+X chart, 8+8 shots | +0.016 | [+0.006, +0.027] | 4.3e-03 | 100 | - | - |
| combined 8+8 vs per-window 8+8 | WISDM | reported | Z+X combined, 8+8 shots | Z+X per-window score, 8+8 shots | -0.030 | [-0.040, -0.020] | 5.4e-08 | 100 | - | - |
| combined 1+1 vs QAE L=1 exact | WISDM | reported | Z+X combined, 1+1 shots | Trained QAE L=1, exact | -0.036 | [-0.049, -0.023] | 5.3e-07 | 100 | - | - |
| combined 1+1 vs QAE L=1 at 1 shot | WISDM | reported | Z+X combined, 1+1 shots | Trained QAE L=1, 1 shot | +0.356 | [+0.330, +0.384] | 3.9e-18 | 100 | - | - |
| combined 8+8 vs QAE L=1 at 16 shots | WISDM | reported | Z+X combined, 8+8 shots | Trained QAE L=1, 16 shots | -0.036 | [-0.061, -0.015] | 1.0e-02 | 100 | - | - |
| combined 8+8 vs AE h=1 | WISDM | reported | Z+X combined, 8+8 shots | Classical AE h=1 | -0.065 | [-0.085, -0.047] | 1.3e-10 | 100 | - | - |
| combined 8+8 vs classical per-window T2 | WISDM | reported | Z+X combined, 8+8 shots | Classical per-window T2 | +0.053 | [+0.022, +0.089] | 4.6e-02 | 100 | - | - |
| classical two-moment combined: LW vs sample | WISDM | reported | Classical two-moment combined, LW | Classical two-moment combined | +0.002 | [+0.001, +0.004] | 1.9e-02 | 100 | - | - |
| classical chart: LW vs sample | WISDM | reported | Classical MEWMA multi LW | Classical chart | +0.003 | [+0.001, +0.005] | 5.2e-03 | 100 | - | - |
| classical per-window T2: LW vs sample | WISDM | reported | Classical per-window T2, LW | Classical per-window T2 | +0.002 | [+0.000, +0.004] | 4.7e-02 | 100 | - | - |
| QAE L=1 vs AE h=1 | WISDM | reported | Trained QAE L=1, exact | Classical AE h=1 | -0.020 | [-0.035, -0.007] | 1.7e-02 | 100 | - | - |
| C1a | CWRU | development data (post hoc) | Z+X combined, 1+1 shots | Z+X chart, 1+1 shots | +0.001 | [-0.001, +0.003] | 3.2e-01 | 180 | lower CI > -0.02 | meets criterion |
| C1b | CWRU | development data (post hoc) | Z+X combined, 1+1 shots | Z+X per-window score, 1+1 shots | -0.002 | [-0.005, +0.001] | 2.5e-01 | 180 | lower CI > -0.02 | meets criterion |
| C2 | CWRU | development data (post hoc) | Z+X combined, 8+8 shots | Trained QAE L=1, exact | -0.004 | [-0.007, -0.001] | 2.0e-02 | 180 | lower CI > -0.02 | meets criterion |
| C3 | CWRU | development data (post hoc) | Z+X combined, 8+8 shots | Classical two-moment combined | -0.002 | [-0.005, +0.002] | 3.7e-01 | 180 | lower CI > -0.02 | meets criterion |
| combined 8+8 vs chart 8+8 | CWRU | reported | Z+X combined, 8+8 shots | Z+X chart, 8+8 shots | +0.002 | [-0.001, +0.004] | 2.6e-01 | 180 | - | - |
| combined 8+8 vs per-window 8+8 | CWRU | reported | Z+X combined, 8+8 shots | Z+X per-window score, 8+8 shots | -0.001 | [-0.003, +0.002] | 7.1e-01 | 180 | - | - |
| combined 1+1 vs QAE L=1 exact | CWRU | reported | Z+X combined, 1+1 shots | Trained QAE L=1, exact | -0.004 | [-0.007, -0.001] | 2.1e-02 | 180 | - | - |
| combined 1+1 vs QAE L=1 at 1 shot | CWRU | reported | Z+X combined, 1+1 shots | Trained QAE L=1, 1 shot | +0.173 | [+0.148, +0.199] | 8.0e-24 | 180 | - | - |
| combined 8+8 vs QAE L=1 at 16 shots | CWRU | reported | Z+X combined, 8+8 shots | Trained QAE L=1, 16 shots | -0.002 | [-0.006, +0.002] | 2.5e-01 | 180 | - | - |
| combined 8+8 vs AE h=1 | CWRU | reported | Z+X combined, 8+8 shots | Classical AE h=1 | -0.003 | [-0.006, +0.001] | 9.6e-02 | 180 | - | - |
| combined 8+8 vs classical per-window T2 | CWRU | reported | Z+X combined, 8+8 shots | Classical per-window T2 | -0.003 | [-0.006, +0.001] | 9.6e-02 | 180 | - | - |
| classical two-moment combined: LW vs sample | CWRU | reported | Classical two-moment combined, LW | Classical two-moment combined | +0.000 | [+0.000, +0.000] | 1.0e+00 | 180 | - | - |
| classical chart: LW vs sample | CWRU | reported | Classical MEWMA multi LW | Classical chart | +0.000 | [+0.000, +0.000] | 1.0e+00 | 180 | - | - |
| classical per-window T2: LW vs sample | CWRU | reported | Classical per-window T2, LW | Classical per-window T2 | +0.000 | [+0.000, +0.000] | 1.0e+00 | 180 | - | - |
| QAE L=1 vs AE h=1 | CWRU | reported | Trained QAE L=1, exact | Classical AE h=1 | +0.001 | [+0.000, +0.003] | 1.6e-01 | 180 | - | - |
| C1a | PAMAP2 | development data (post hoc) | Z+X combined, 1+1 shots | Z+X chart, 1+1 shots | +0.064 | [+0.051, +0.078] | 4.5e-17 | 215 | lower CI > -0.02 | meets criterion |
| C1b | PAMAP2 | development data (post hoc) | Z+X combined, 1+1 shots | Z+X per-window score, 1+1 shots | -0.038 | [-0.051, -0.026] | 2.3e-11 | 215 | lower CI > -0.02 | does not meet criterion |
| C2 | PAMAP2 | development data (post hoc) | Z+X combined, 8+8 shots | Trained QAE L=1, exact | +0.093 | [+0.065, +0.121] | 6.2e-12 | 215 | lower CI > -0.02 | meets criterion |
| C3 | PAMAP2 | development data (post hoc) | Z+X combined, 8+8 shots | Classical two-moment combined | -0.014 | [-0.025, -0.003] | 3.5e-02 | 215 | lower CI > -0.02 | does not meet criterion |
| combined 8+8 vs chart 8+8 | PAMAP2 | reported | Z+X combined, 8+8 shots | Z+X chart, 8+8 shots | +0.060 | [+0.048, +0.073] | 2.7e-18 | 215 | - | - |
| combined 8+8 vs per-window 8+8 | PAMAP2 | reported | Z+X combined, 8+8 shots | Z+X per-window score, 8+8 shots | -0.048 | [-0.060, -0.036] | 2.9e-13 | 215 | - | - |
| combined 1+1 vs QAE L=1 exact | PAMAP2 | reported | Z+X combined, 1+1 shots | Trained QAE L=1, exact | +0.052 | [+0.025, +0.077] | 1.1e-04 | 215 | - | - |
| combined 1+1 vs QAE L=1 at 1 shot | PAMAP2 | reported | Z+X combined, 1+1 shots | Trained QAE L=1, 1 shot | +0.201 | [+0.170, +0.231] | 1.1e-22 | 215 | - | - |
| combined 8+8 vs QAE L=1 at 16 shots | PAMAP2 | reported | Z+X combined, 8+8 shots | Trained QAE L=1, 16 shots | +0.064 | [+0.039, +0.089] | 1.6e-09 | 215 | - | - |
| combined 8+8 vs AE h=1 | PAMAP2 | reported | Z+X combined, 8+8 shots | Classical AE h=1 | -0.009 | [-0.029, +0.011] | 5.0e-01 | 215 | - | - |
| combined 8+8 vs classical per-window T2 | PAMAP2 | reported | Z+X combined, 8+8 shots | Classical per-window T2 | +0.026 | [+0.012, +0.041] | 1.2e-03 | 215 | - | - |
| classical two-moment combined: LW vs sample | PAMAP2 | reported | Classical two-moment combined, LW | Classical two-moment combined | +0.001 | [-0.003, +0.006] | 7.1e-01 | 215 | - | - |
| classical chart: LW vs sample | PAMAP2 | reported | Classical MEWMA multi LW | Classical chart | +0.003 | [-0.000, +0.006] | 1.2e-01 | 215 | - | - |
| classical per-window T2: LW vs sample | PAMAP2 | reported | Classical per-window T2, LW | Classical per-window T2 | +0.001 | [-0.002, +0.003] | 8.3e-01 | 215 | - | - |
| QAE L=1 vs AE h=1 | PAMAP2 | reported | Trained QAE L=1, exact | Classical AE h=1 | -0.102 | [-0.131, -0.072] | 1.6e-11 | 215 | - | - |
| C1a | Synthetic | confirmatory | Z+X combined, 1+1 shots | Z+X chart, 1+1 shots | -0.012 | [-0.014, -0.010] | 4.1e-25 | 800 | lower CI > -0.02 | SUPPORTED |
| C1b | Synthetic | confirmatory | Z+X combined, 1+1 shots | Z+X per-window score, 1+1 shots | +0.161 | [+0.148, +0.173] | 9.3e-95 | 800 | lower CI > -0.02 | SUPPORTED |
| C3 | Synthetic | confirmatory | Z+X combined, 8+8 shots | Classical two-moment combined | -0.031 | [-0.036, -0.027] | 3.7e-30 | 800 | lower CI > -0.02 | NOT SUPPORTED |
| combined 8+8 vs chart 8+8 | Synthetic | reported | Z+X combined, 8+8 shots | Z+X chart, 8+8 shots | -0.009 | [-0.011, -0.006] | 2.6e-14 | 800 | - | - |
| combined 8+8 vs per-window 8+8 | Synthetic | reported | Z+X combined, 8+8 shots | Z+X per-window score, 8+8 shots | +0.145 | [+0.130, +0.159] | 3.7e-58 | 800 | - | - |
| combined 8+8 vs classical per-window T2 | Synthetic | reported | Z+X combined, 8+8 shots | Classical per-window T2 | +0.270 | [+0.248, +0.293] | 2.7e-77 | 800 | - | - |
