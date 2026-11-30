| Hypothesis | A | B | Mean F1 diff (A-B) | Bootstrap 95% CI | Wilcoxon p | Pairs | Criterion | Outcome |
|---|---|---|---|---|---|---|---|---|
| H1 | Z-MEWMA n=1 | QAE L=1 | +0.0453 | [+0.0307, +0.0604] | 5.08e-08 | 200 | lower CI bound > 0 | SUPPORTED |
| H1b (vs pre-registered main QAE) | Z-MEWMA n=1 | QAE L=3 | +0.2674 | [+0.2211, +0.3148] | 1.27e-21 | 200 | lower CI bound > 0 | SUPPORTED |
| H1c (vs optimal QAE, exact) | Z-MEWMA n=1 | Spectral QAE k=3 CUSUM n=exact | +0.0979 | [+0.0785, +0.1180] | 6.40e-17 | 200 | lower CI bound > 0 | SUPPORTED |
| H1d (vs matched classical AE) | Z-MEWMA n=1 | AE h=1 | +0.0484 | [+0.0281, +0.0704] | 3.21e-05 | 200 | lower CI bound > 0 | SUPPORTED |
| H2 | Z-MEWMA n=16 | Classical MEWMA (8 angles) | +0.0004 | [-0.0055, +0.0065] | 5.12e-01 | 200 | lower CI bound > -0.02 | SUPPORTED |
| H2b (1 shot vs ceiling) | Z-MEWMA n=1 | Classical MEWMA (8 angles) | -0.0825 | [-0.1051, -0.0613] | 8.71e-08 | 200 | reported | - |
| H3 | Z-MEWMA n=exact | Z-T2->CUSUM n=exact | +0.3566 | [+0.3082, +0.4037] | 1.18e-26 | 200 | mean > 0.10 and lower CI bound > 0 | SUPPORTED |
| H3b (unsigned score + EWMA) | Spectral QAE k=3 EWMA n=exact | Spectral QAE k=3 CUSUM n=exact | +0.0094 | [+0.0047, +0.0142] | 5.44e-03 | 200 | reported | - |
| H4 | Spectral QAE k=3 CUSUM n=exact | QAE L=1 | -0.0526 | [-0.0694, -0.0367] | 6.66e-07 | 200 | upper CI bound < 0.02 | SUPPORTED |
| Equal shots (16) | Z-MEWMA n=16 | Spectral QAE k=3 CUSUM n=16 | +0.2106 | [+0.1765, +0.2480] | 5.19e-21 | 200 | reported | - |
| Equal shots (1) | Z-MEWMA n=1 | Spectral QAE k=3 CUSUM n=1 | +0.2870 | [+0.2549, +0.3195] | 1.38e-31 | 200 | reported | - |