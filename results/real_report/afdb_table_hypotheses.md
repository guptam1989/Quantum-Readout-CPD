| Test | A | B | Mean F1 diff (A-B) | Bootstrap 95% CI | Wilcoxon p | Pairs | Criterion | Outcome |
|---|---|---|---|---|---|---|---|---|
| R1 | Z-MEWMA n=1 | QAE L=1 | -0.0444 | [-0.1556, +0.0413] | 5.93e-01 | 14 | lower CI bound > 0 | NOT SUPPORTED |
| R1b | Z-MEWMA n=1 | QAE L=3 | +0.0454 | [-0.0317, +0.1633] | 4.65e-01 | 14 | lower CI bound > 0 | NOT SUPPORTED |
| R1c (16 shots) | Z-MEWMA n=16 | QAE L=1 | +0.0230 | [-0.0269, +0.0888] | 5.93e-01 | 14 | reported | - |
| R2 | Z-MEWMA n=16 | Classical MEWMA (8 angles) | +0.0335 | [-0.0476, +0.1133] | 7.15e-01 | 14 | lower CI bound > -0.02 | NOT SUPPORTED |
| R3 | Z-MEWMA n=exact | Z-T2->CUSUM n=exact | +0.0786 | [+0.0000, +0.1690] | 1.09e-01 | 14 | mean > 0.10 and lower CI bound > 0 | NOT SUPPORTED |
| vs classical AE | Z-MEWMA n=16 | AE h=1 | +0.0799 | [+0.0000, +0.1837] | 1.09e-01 | 14 | reported | - |
| vs optimal QAE | Z-MEWMA n=16 | Spectral QAE k=3 CUSUM n=exact | +0.1196 | [+0.0079, +0.2585] | 6.56e-02 | 14 | reported | - |
| equal shots 16 | Z-MEWMA n=16 | QAE L=1 shots=16 | +0.0224 | [-0.0235, +0.0833] | 4.65e-01 | 14 | reported | - |
| readout error | Z-MEWMA n=16 + readout error | Z-MEWMA n=16 | -0.1156 | [-0.2585, +0.0000] | 1.02e-01 | 14 | reported | - |
| QAE vs matched AE | QAE L=1 | AE h=1 | +0.0569 | [+0.0000, +0.1342] | 1.09e-01 | 14 | reported | - |