| Test | A | B | F1 diff (A-B) | 95% CI | Wilcoxon p | Pairs | Criterion | Outcome |
|---|---|---|---|---|---|---|---|---|
| S1 | Z-MEWMA multi n=1 | QAE L=1 | +0.030 | [+0.014, +0.047] | 2.1e-02 | 200 | lower CI bound > 0 | SUPPORTED |
| S2 | Z-MEWMA multi n=16 | Classical MEWMA multi | -0.005 | [-0.009, +0.000] | 2.8e-02 | 200 | lower CI bound > -0.02 | SUPPORTED |
| S3 | Z-MEWMA multi n=16 | Z-MEWMA n=16 | -0.019 | [-0.026, -0.013] | 3.3e-08 | 200 | lower CI bound > -0.02 | NOT SUPPORTED |
| multi-rate vs r=0.05, 1 shot | Z-MEWMA multi n=1 | Z-MEWMA n=1 | -0.016 | [-0.025, -0.006] | 2.6e-05 | 200 | reported | - |
| multi-rate vs r=0.05, classical | Classical MEWMA multi | Classical MEWMA (8 angles) | -0.014 | [-0.021, -0.008] | 1.4e-03 | 200 | reported | - |
| vs per-window classical score | Z-MEWMA multi n=16 | Classical T2->CUSUM (8 angles) | +0.287 | [+0.243, +0.332] | 1.9e-24 | 200 | reported | - |
| vs classical AE | Z-MEWMA multi n=16 | AE h=1 | +0.112 | [+0.084, +0.142] | 3.0e-13 | 200 | reported | - |
| T1 | ZX-MEWMA multi n=8+8 | Z-MEWMA multi n=16 | -0.009 | [-0.017, -0.002] | 1.9e-01 | 200 | lower CI bound > 0 | NOT SUPPORTED |
| T2 | ZX-MEWMA multi n=8+8 | Classical two-moment MEWMA multi | -0.021 | [-0.030, -0.012] | 2.9e-04 | 200 | lower CI bound > -0.02 | NOT SUPPORTED |
| E3 (expected to fail) | ZX-T2->CUSUM n=1+1 | ZX-MEWMA multi n=1+1 | -0.181 | [-0.210, -0.154] | 2.1e-23 | 200 | lower CI bound > 0 | NOT SUPPORTED |
| Z+X per-window 2 shots vs QAE L=1 | ZX-T2->CUSUM n=1+1 | QAE L=1 | -0.165 | [-0.194, -0.138] | 2.0e-23 | 200 | reported | - |
| Z+X 2 shots vs Z 2 shots | ZX-MEWMA multi n=1+1 | Z-MEWMA multi n=2 | -0.051 | [-0.065, -0.037] | 2.6e-10 | 200 | reported | - |
| classical two-moment chart vs classical chart | Classical two-moment MEWMA multi | Classical MEWMA multi | +0.007 | [+0.000, +0.014] | 1.0e-01 | 200 | reported | - |