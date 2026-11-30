| Method | Trainable parameters | Training | Shots per window | Alarm layer per window (ms) |
|---|---|---|---|---|
| Z+X combined rule (proposed) | 0 | moments only | 2 or 16 | 0.020 |
| Classical two-moment combined | 0 | moments only | n/a | 0.016 |
| Classical autoencoder, h=1 | 25 | gradient descent | n/a | 0.003 |
| Trained QAE, L=1 (classical simulation of the score) | 16 | variational | 16 to 1,024 (here exact) | 0.016 |
| BOCPD | 0 | prior moments | n/a | 0.089 |
| RuLSIF | 0 | kernel width | n/a | 0.010 |
| LSTM autoencoder | 3976 | gradient descent | n/a | 0.009 |
