| Test | A | B | Mean F1 diff (A-B) | Bootstrap 95% CI | Wilcoxon p | Pairs | Criterion | Outcome |
|---|---|---|---|---|---|---|---|---|
| R1 | Z-MEWMA n=1 | QAE L=1 | -0.1996 | [-0.2717, -0.1261] | 1.12e-05 | 55 | lower CI bound > 0 | NOT SUPPORTED |
| R1b | Z-MEWMA n=1 | QAE L=3 | -0.2470 | [-0.3201, -0.1737] | 4.69e-07 | 55 | lower CI bound > 0 | NOT SUPPORTED |
| R1c (16 shots) | Z-MEWMA n=16 | QAE L=1 | -0.0306 | [-0.0696, +0.0071] | 2.16e-01 | 55 | reported | - |
| R2 | Z-MEWMA n=16 | Classical MEWMA (8 angles) | -0.0854 | [-0.1387, -0.0390] | 3.97e-03 | 55 | lower CI bound > -0.02 | NOT SUPPORTED |
| R3 | Z-MEWMA n=exact | Z-T2->CUSUM n=exact | -0.0881 | [-0.1506, -0.0295] | 1.41e-02 | 55 | mean > 0.10 and lower CI bound > 0 | NOT SUPPORTED |
| vs classical AE | Z-MEWMA n=16 | AE h=1 | -0.0862 | [-0.1751, -0.0031] | 1.77e-01 | 55 | reported | - |
| vs optimal QAE | Z-MEWMA n=16 | Spectral QAE k=3 CUSUM n=exact | -0.0972 | [-0.1590, -0.0361] | 6.74e-03 | 55 | reported | - |
| equal shots 16 | Z-MEWMA n=16 | QAE L=1 shots=16 | -0.0391 | [-0.0790, -0.0018] | 8.11e-02 | 55 | reported | - |
| readout error | Z-MEWMA n=16 + readout error | Z-MEWMA n=16 | -0.0121 | [-0.0256, +0.0003] | 9.78e-02 | 55 | reported | - |
| QAE vs matched AE | QAE L=1 | AE h=1 | -0.0556 | [-0.1333, +0.0154] | 9.44e-01 | 55 | reported | - |