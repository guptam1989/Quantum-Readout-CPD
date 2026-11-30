| Dataset | Events | Signed readout, Z, 1 shot | Signed readout, Z, 16 shots | Signed readout, Z+X, 2 shots | Signed readout, Z+X, 16 shots | Z+X, 2 shots, per-window score (post hoc) | Classical chart, exact | Classical two-moment chart, exact | Classical per-window score, exact | Trained QAE L=1, infinite shots | Trained QAE L=3, infinite shots | Trained QAE L=1, 16 shots | Trained QAE L=1, 1 shot | Classical AE h=1, exact |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Synthetic (Stage 1, A4b) | - | 0.759 | 0.838 | - | - | - | 0.843 | - | 0.551 | 0.729 | 0.507 | - | - | 0.726 |
| USC-HAD (hip IMU, 100 Hz) | 1012 | 0.900 | 0.915 | 0.906 | 0.920 | 0.909 | 0.911 | 0.928 | 0.919 | 0.904 | 0.884 | 0.901 | 0.769 | 0.931 |
| MotionSense (pocket phone, 50 Hz) | 875 | 0.841 | 0.908 | 0.915 | 0.942 | 0.943 | 0.915 | 0.934 | 0.963 | 0.944 | 0.893 | 0.949 | 0.729 | 0.955 |
| WISDM (phone accelerometer, 20 Hz) | 1036 | 0.800 | 0.764 | 0.828 | 0.815 | 0.863 | 0.786 | 0.815 | 0.792 | 0.876 | 0.888 | 0.882 | 0.490 | 0.897 |
| CWRU bearing (vibration, 48 kHz) | 225 | 0.996 | 0.998 | 0.998 | 0.998 | 0.993 | 1.000 | 1.000 | 1.000 | 1.000 | 0.996 | 0.993 | 0.831 | 1.000 |
| PAMAP2 (chest IMU, 100 Hz) | 495 | 0.434 | 0.495 | 0.657 | 0.723 | 0.804 | 0.604 | 0.729 | 0.720 | 0.749 | 0.681 | 0.754 | 0.540 | 0.811 |
| MIT-BIH AFDB ECG (A4, set aside) | 155 | 0.506 | 0.291 | - | - | - | 0.204 | - | 0.246 | - | 0.545 | - | - | 0.516 |