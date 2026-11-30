# Experiment Plan: Quantum Autoencoder Change-Point Detection (general methodology)

Author: Dr. Muktesh Gupta, NIT Jalandhar. Plan date: 2026-11-11.

This file is the specification for the experiment. It is written so that Claude in
VS Code can implement and run it on a single workstation without further context.

## 0. Instructions for the coding assistant

- Implement exactly what this file specifies. Where a value is marked `[TUNE]`, tune it on
  validation data only. Where a fact is marked `[CHECK]`, verify it against the dataset's
  own documentation before using it.
- Never invent or estimate a result. Every number in a table or figure must come from a
  JSON file in `results/`. If a run has not finished, write `[TBD: run <exp_id>]`.
- Report honestly where a classical baseline beats the quantum model.
- Use every CPU core: one independent job per core, one BLAS thread per job
  (`OMP_NUM_THREADS=1`). Make every run resumable (one result file per job; skip finished jobs).
- Fix and log seeds, library versions, git commit and hardware for every run.
- No HPC is available. Everything must run on the local machine.

## 1. Claim under test

A small quantum autoencoder (QAE) can replace the classical autoencoder in a
change-point detection pipeline and reach the same detection quality with fewer
trainable parameters. The claim is parameter efficiency, not higher accuracy.

| RQ | Question | Hypothesis |
| --- | --- | --- |
| RQ1 | Does the QAE detect change points as well as a classical autoencoder with the same parameter budget? | Event-level F1 is non-inferior (margin 0.02); median delay is not longer |
| RQ2 | How many parameters does each model family need for the same F1? | The QAE reaches the large classical model's F1 with at least 10 times fewer parameters |
| RQ3 | Does entanglement contribute? Does training the circuit matter? | Removing CNOT gates, or leaving the circuit untrained, lowers F1 |
| RQ4 | Which change types can the QAE see, and at what size? | Detection-power curves per change type (Stage 1) |
| RQ5 | Does the result hold across domains without redesign? | The ranking of models is stable across Stage 2 and Stage 3 datasets |
| RQ6 | Does it survive measurement and device noise? | F1 drop below 0.03 at 1,024 shots and under a device noise model |

## 2. Method (identical in every stage)

1. **Windowing.** Sliding windows over a multichannel stream, processed causally.
   Window length and stride are set per dataset (Section 4).
2. **Shared classical compressor.** Maps each window to `d = 8` real features, then to
   rotation angles in (0, pi) with `angle = pi/2 + arctan(z / s)`, where `s` is one global
   scale fitted on training data. The compressor is fitted once on change-free training
   windows and then frozen. Every model receives the same 8 angles.
   - Stage 1 and Stage 2: window descriptors (level, spread, log-variance, mean pairwise
     correlation, band log-powers, spectral centroid, peak frequency) followed by PCA to 8
     components, not whitened.
   - Stage 3: a small 1D convolutional autoencoder's 8-unit bottleneck, pretrained on
     change-free windows and frozen.
   - Requirement: every change type must remain visible after compression. Check this
     with the Mahalanobis baseline; if it cannot detect a large change of some type, the
     compressor is discarding that information and must be fixed before comparing models.
3. **Quantum autoencoder.** 8 qubits. RY angle encoding (one feature per qubit). Then `L`
   layers, each with RY and RZ on every qubit followed by a ring of CNOT gates.
   Trainable parameters: `16 x L`. The last `k = 3` qubits are trash qubits.
4. **Training.** Change-free windows only. Loss = 1 - P(all trash qubits measured as |0>).
   Adam, learning rate 0.03 `[TUNE]`, batch 256, 40 epochs `[TUNE]`, parameters initialised
   uniformly in [-0.1, 0.1]. Use 3 random restarts per model and keep the lowest
   validation loss: in a first trial the 3-layer circuit ended at a higher loss than the
   2-layer one, which indicates a poor local minimum.
5. **Change score.** `s_t = 1 - P(trash = |0...0>)` for window `t`.
6. **Alarm rule.** Standardise the score with change-free validation mean and standard
   deviation. One-sided CUSUM, `g_t = max(0, g_{t-1} + z_t - 0.5)`; alarm when `g_t > h`;
   reset `g` to 0 after an alarm. Calibrate `h` per model by bisection on change-free
   validation streams so that the false-alarm rate is at most 1 per 1,000 windows.
   The same rule and the same target rate apply to every model.

Simulation: exact statevector (8 qubits = 256 amplitudes), CPU only. Use PennyLane
(`lightning.qubit`, adjoint differentiation) or a NumPy simulator; if NumPy is used,
verify gradients against finite differences and cross-check scores against PennyLane on
100 windows.

## 3. Models

| Name | Definition | Role |
| --- | --- | --- |
| QAE L=3 | Section 2, 48 parameters | Main model |
| QAE L=1, 2, 4 | 16, 32, 64 parameters | RQ2 |
| QAE no entanglement | L=3 without CNOT gates | RQ3 |
| QAE untrained | L=3, parameters uniform in [-pi, pi], no training | RQ3 |
| QAE L=3, finite shots | Score sampled with 256, 1,024, 4,096 shots | RQ6 |
| AE h=2 | Classical autoencoder 8-2-8, tanh, 42 parameters; score = reconstruction MSE | Matched-budget baseline (decides RQ1) |
| AE h=1, 4, 8 | 25, 76, 144 parameters | RQ2 |
| AE large | 8-16-4-16-8, 428 parameters | Classical ceiling |
| Mahalanobis | Distance of the 8 features to the training distribution | Statistical reference |
| Kernel CPD, BOCPD | On the same 8 features (`ruptures` library for kernel CPD) | Stage 2 and 3 only |
| TS-CP2 | Contrastive deep change-point detector | Stage 2 and 3 only |

Fairness rules: same splits, same compressor output, same alarm rule, same false-alarm
target, same tuning budget (30 trials) on validation data only, 5 seeds each.

## 4. Stages

Run the stages in order. Each stage has a gate (Section 7).

### Stage 1: synthetic streams (controlled detection power)

- **Signal.** 4 channels, 100 Hz. Each channel = 5 Hz sinusoid (random phase per stream)
  + noise. Noise = `sqrt(rho) x shared AR(1) + sqrt(1 - rho) x individual AR(1)`, AR
  coefficient 0.7, unit variance, `rho = 0.6`. Noise level `sigma` in {0.5, 1.0}.
- **Windows.** 2 s (200 samples), stride 0.5 s. Streams of 220 windows.
- **Change types** (size `m` in {0.25, 0.5, 1.0, 2.0}):

| Type | Post-change value |
| --- | --- |
| Mean | All channels shift by `m x sigma` |
| Variance | Noise scale multiplied by `1 + 0.5 m` |
| Frequency | Oscillation frequency multiplied by `1 + 0.1 m` |
| Correlation | `rho` multiplied by `1 - min(0.5 m, 1)` |
| Drift | Mean ramps linearly to `m x sigma` over 20 windows |

- **Data per job.** 28 change-free training streams, 40 change-free validation streams,
  50 test streams per (type, size) with the change at a random window in [100, 160).
- **Jobs.** 5 seeds x 2 noise levels = 10 independent jobs.
- **Scoring.** A test stream counts as detected if an alarm falls within 30 windows (15 s)
  after the change. Each alarm before the change is a false positive.
- **Outputs.** F1 against change size, one panel per change type; F1 against trainable
  parameters for both model families; paired tests (Section 6).
- **Run time.** About 4.5 minutes per job on one core in a first trial.

### Stage 2: public change-point benchmarks

- Turing Change Point Dataset (TCPD): univariate and multivariate series with
  human-annotated change points `[CHECK availability, licence and metric conventions]`.
- Human activity recognition streams used by earlier change-point papers (HASC, WISDM or
  USC-HAD): activity transitions are the change points `[CHECK]`.
- Report the benchmark's own metrics (covering, annotation F1) as well as Section 5.

### Stage 3: three real domains

| Domain | Dataset | Change points | Note |
| --- | --- | --- | --- |
| ECG | MIT-BIH Atrial Fibrillation Database (PhysioNet) | Rhythm annotation boundaries | About 25 long two-lead records, 250 Hz `[CHECK]` |
| Machinery | A bearing run-to-failure dataset already used in earlier RUL work | Onset of degradation as defined in that work | State the labelling rule explicitly |
| Energy or environment | Wind speed or PMU data from earlier work | Events as defined in that work | Injected events must be reported as robustness tests |

Splits are by record or patient, 60:20:20, with no record in two splits. Train on
change-free segments only. For ECG add: Long-Term AF Database as a test-only set, never
used for training or tuning `[CHECK]`.

## 5. Metrics

| Metric | Definition | Direction |
| --- | --- | --- |
| Event F1, precision, recall | TP = a true change with an alarm inside the tolerance window; FP = alarm outside any tolerance window; FN = change with no alarm | Higher |
| Detection delay | Time from true change to alarm, for TPs; median and 95th percentile | Lower |
| False alarms | Per 1,000 windows (Stage 1) or per hour (Stage 3) | Lower |
| AUC-PR of the score | Over thresholds, Stage 2 and 3 | Higher |
| Trainable parameters | Latent model only; the shared compressor is excluded | Lower |
| Circuit cost | Depth and two-qubit gate count after transpilation | Lower |
| Latency per window | Milliseconds on the stated machine | Lower |

Do not report window-level accuracy.

## 6. Statistics

- Mean and 95% confidence interval over 5 seeds for every table entry.
- RQ1: paired differences in condition-level F1 between QAE L=3 and AE h=2
  (pairs = seed x noise x change type x size in Stage 1; seed x record in Stage 3).
  Report the mean difference, a bootstrap 95% interval (5,000 resamples) and a Wilcoxon
  signed-rank p-value. Non-inferiority holds if the lower bound is above -0.02.
- Several methods across datasets: Friedman test, Nemenyi post-hoc, critical-difference diagram.
- State the result for every RQ in one sentence, including negative results.

## 7. Gates

| After | Condition | Action |
| --- | --- | --- |
| Stage 1 | QAE L=3 is non-inferior to AE h=2, and the trained, entangled circuit beats both ablations | Continue to Stage 2 |
| Stage 1 | Non-inferior, but an ablation performs equally | Continue; frame the paper as a fair quantum-versus-classical benchmark |
| Stage 1 | AE h=2 is clearly better on F1 and delay after restarts and tuning | Stop the method paper; write the benchmark, or return to the classical foundation-model idea |
| Stage 2 | Ranking of models differs from Stage 1 | Explain by change type before Stage 3 |
| Stage 3 | Results hold in at least two of three domains | Add device noise model and a hardware run (Section 8) |

## 8. Noise and hardware (after Stage 3)

1. Shot noise: 256, 1,024, 4,096 shots (already in Stage 1).
2. Device noise model: Qiskit Aer with one named IBM backend's noise model and coupling
   map, with and without readout-error mitigation. Record backend name and calibration date.
3. Hardware: inference only, on about 200 windows around true changes and 200 change-free
   windows, 1,024 shots. Compare with simulator scores window by window (Spearman
   correlation). Check the current free allowance first `[CHECK]`.

## 9. Repository layout and commands

```
configs/            one YAML per stage
src/qsim.py         quantum autoencoder (simulator, loss, gradient, training)
src/data_*.py       one loader/generator per dataset
src/compress.py     shared compressors
src/models.py       classical autoencoders and baselines
src/detect.py       CUSUM, threshold calibration, event-level evaluation
run_stage1.py       resumable, parallel over (seed, noise)
run_stage2.py       resumable, parallel over (seed, dataset)
run_stage3.py       resumable, parallel over (seed, record split)
aggregate.py        tables (CSV, Markdown, LaTeX) and figures from results/ only
results/<stage>/    one JSON per job; never edited by hand
```

```
pip install numpy scipy scikit-learn pandas matplotlib joblib tabulate pennylane ruptures
python run_stage1.py --quick      # smoke test, under one minute
python run_stage1.py              # all cores
python aggregate.py results/stage1
```

Each result JSON stores: config, seed, model parameter counts, training loss history,
calibrated thresholds, and per-condition `tp`, `fp`, `fn` and delay lists.

## 10. Checklist before trusting a result

- [ ] Gradient check of the quantum circuit passes (error below 1e-4).
- [ ] Mahalanobis baseline detects the largest change of every type (compressor check).
- [ ] Validation false-alarm rate of every model is at or below the target.
- [ ] QAE training loss decreases and does not get worse with more layers (after restarts).
- [ ] All 10 Stage 1 jobs finished; tables regenerated from `results/`.
- [ ] No hyperparameter or threshold was chosen on test data.
- [ ] Novelty search repeated on IEEE Xplore and Scopus for quantum change-point detection.


---

# Amendment A1 (2026-11-12): reframe after Stage 1 gate and novelty search

## Why
- Stage 1 gate result: QAE L=3 is NOT non-inferior to AE h=2 (F1 difference -0.183, bootstrap 95% CI [-0.243, -0.122]). Per Section 7 the method paper stops.
- Novelty search (alphaXiv + Consensus, 2026-11-12; IEEE Xplore and Scopus still to be searched by the author). The "QAE needs fewer parameters" claim is already published for time-series anomaly detection:
  Frehner et al., Quantum Machine Intelligence 2025 (60-230x fewer parameters, vs deep classical AEs);
  Tscharke et al., IEEE QCE 2025 (multivariate series, "competitive with fewer parameters");
  Salem et al., SBCCQ 2026 (parameter-efficiency protocol; reports ECG5000 favours classical);
  Bowden et al., arXiv 2026 (projected quantum features plus statistical change-point detection).
  No paper found that puts a QAE score into a calibrated CUSUM alarm rule with event-level F1 and delay, but this is an incremental step, not a new idea.
- So the viable contribution is NOT a new quantum method. It is a fairness-controlled test of the published parameter-efficiency claim.

## New claim under test (replaces Section 1 claim)
"Reported parameter-efficiency advantages of quantum autoencoders for time-series change detection disappear when the classical baseline is matched in parameter budget and latent size, with identical compressor, alarm rule and false-alarm target."
Hypotheses: H-A: a classical AE with <= the QAE's parameters matches or beats it. H-B: the QAE score is explained by a linear projection (PCA residual) with the same latent dimension. H-C: entanglement and depth do not help.

## Stage 1 evidence already collected (results/stage1, 5 seeds x 2 noise levels, 12 + 2 models)
- Event F1 (mean over seeds): AE h=1 0.726, QAE L=1 0.729 (paired diff to AE h=1 +0.003, CI [-0.016, +0.023]), AE h=2 0.689, PCA-residual k=2 0.686, QAE L=3 0.507, PCA-residual k=5 0.476, Mahalanobis 0.646.
- Reading: the best QAE (L=1) equals the matched classical AE; QAE L=3 behaves like a 5-dimensional PCA residual (diff -0.030, CI [-0.070, +0.009]); a 2-dimensional PCA residual equals AE h=2 (diff -0.004).
  The QAE L=1 > AE h=2 comparison (+0.04) is POST HOC and must be reported as exploratory only.
- Caveat: QAE validation loss does not decrease monotonically with depth (0.457, 0.351, 0.353, 0.222 for L=1..4) even with 3 restarts; deeper QAEs may be optimiser-limited. Amendment tasks below test this.

## Methodology changes
1. Primary comparison pre-registered as depth-matched pairs: QAE L=1 vs AE h=1, QAE L=3 vs AE h=2, plus PCA-residual with k = 8 - (trash qubits) and k = 2. Margin 0.02 as before; report equivalence (TOST style) as well as non-inferiority.
2. Add closed-form baselines PCA-residual k=2 and k=5 (implemented, Stage 1 done). They use the same angles and alarm rule.
3. Optimiser test (TODO): L=3 and L=4 with 20 restarts and layer-wise initialisation from the trained L-1 solution; if F1 stays below L=1, the depth result is not an optimisation artefact.
4. Trash-qubit sweep (TODO): k in {1, 2, 3, 4} at fixed L=1 and L=3, to test H-B directly.
5. Stage 2 (TODO, needs data download: TCPD, HASC or USC-HAD) and Stage 3 (ECG AFDB, plus the user's bearing and wind data) are kept, now to check whether the "no advantage" result generalises. Add TS-CP2 only if time permits.
6. GPU: Stage 3 conv autoencoder compressor and TS-CP2 may use the RTX 5090. Stage 1 stays CPU.
7. Paper framing: benchmark / critical re-evaluation. Do not claim quantum advantage. Report hardware and device-noise results only if Stage 2/3 reproduce a non-trivial QAE result.

## Environment notes
Windows Application Control blocks some compiled modules (pennylane-lightning, scikit-learn, later pandas). Cross-checks use default.qubit; PCA uses NumPy; aggregate.py needs pandas and must be run where pandas imports (or be rewritten without pandas). results/stage1_report predates the PCA baselines and must be regenerated.


---

# Amendment A2 (2026-11-12): new concept, pre-registered before the confirmatory run

## Concept: accumulate-then-test with single-shot signed readout
QAE pipelines score each window (trash-qubit probability, unsigned) and only then accumulate (CUSUM or moving average).
Exploration on the tuning seed (9000) showed this order discards the direction of the deviation.
New pipeline, same 8 angles and same false-alarm target:
1. Encode the window (RY angle encoding). No trained circuit, no entangling gates.
2. Measure every qubit in the Z basis with n shots (n as low as 1). Signed feature: z_i = 1 - 2 * (ones_i / n), E[z_i] = cos(angle_i).
3. MEWMA chart on the 8-vector: w_t = (1-r) w_{t-1} + r (z_t - mu); alarm when ((2-r)/r) w' Sigma^-1 w > h; reset after alarm.
   mu and Sigma from change-free training windows measured with the same n. r = 0.05 (fixed on the tuning seed). h calibrated by
   bisection on change-free validation streams to at most 1 false alarm per 1,000 windows.
Shot noise is averaged across time by the chart instead of inside each window.

## Prior art and what is claimed (alphaXiv, Consensus, web search; IEEE Xplore and Scopus still to be checked by the author)
- 1-qubit reduced-density-matrix ("projected") features with change-point scoring: Bowden et al., arXiv 2601.15641 (8,192 shots per point, uLSIF divergence). The readout is therefore NOT new.
- Optimal QAE detector = top eigenspace of the average state: Yuan, Minervini, Wilde, Liu, arXiv 2607.05307 (QSPADE), Prop. III.2. Used here only as a ceiling.
- Adaptive shots per record near a decision threshold: Sudipto et al., arXiv 2610.05835 (128-1,024 shots, no temporal accumulation).
- QAE time-series anomaly detection with 5,000-8,192 shots and moving-average post-processing: Frehner and Stockinger, QMI 2025.
Claimed as new: (i) sequential quantum monitoring in which shot noise is averaged over time by the chart, so about one shot per window is enough;
(ii) the controlled demonstration that score-then-accumulate (all QAE/AE pipelines) loses to accumulate-then-test on the same features;
(iii) the closed-form QAE ceiling used as a diagnostic for change-point detection. No quantum advantage is claimed: the classical MEWMA on the same 8 angles is the ceiling.

## Confirmatory hypotheses (evaluation seeds 0-4, sigma 0.5 and 1.0, 200 paired conditions, bootstrap 5,000)
- H1: Z-MEWMA with 1 shot per window has higher event F1 than the best trained QAE at infinite shots (QAE L=1): lower CI bound of the paired difference > 0.
- H2: Z-MEWMA with 16 shots per window is non-inferior (margin 0.02) to the classical MEWMA on exact angles.
- H3 (mechanism): on the same exact signed features, MEWMA beats per-window T2 -> CUSUM by more than 0.10 F1.
- H4: the closed-form optimal QAE (k=3) does not beat QAE L=1 by more than 0.02 F1 although its loss is far lower (compression is not detection).
Negative outcomes will be reported as such. Script: run_stage1d.py, results in results/stage1d/.


---

# Amendment A3 (2026-11-12): real-data confirmation, pre-registered before running

Datasets (downloaded 2026-11-12):
- Stage 2, USC-HAD (sipi.usc.edu/had): 14 subjects, 12 activities, 100 Hz, 6 channels. Normal regime = walking forward; change = switch to one of
  the other 11 activities of the same subject (stream = 30 walking windows + 21 windows of the new activity; 2 s windows, 0.5 s stride; tolerance 20 windows).
  Subject split 5 train / 5 validation / 4 test, re-drawn per seed. Trials shorter than the post-change segment are skipped and counted.
- Stage 3 ECG, MIT-BIH AFDB (PhysioNet): two leads, 250 Hz. Normal regime = rhythm "(N"; change = "(AFIB" onset after at least 257.5 s of "(N" and lasting at least 75 s
  (stream = 131 windows, 10 s windows, 2.5 s stride, tolerance 30 windows). Record split 14 / 4 / 5, re-drawn per seed. Records without signal files are excluded.
- TCPD is NOT run: its series are short and have no change-free training segment, so no reference-trained detector (QAE, AE or the new chart) applies. Bearing and wind data are not available on this machine.

Deviations from the plan, stated up front: (i) Stage 3 uses the descriptor + PCA compressor, not the conv-autoencoder compressor;
(ii) no per-dataset hyperparameter tuning for any family (QAE lr 0.03, 40 epochs; AE lr 0.01, 40 epochs; 3 restarts each); MEWMA r = 0.05 carried over from Stage 1;
(iii) device noise is an ASSUMED readout error (1% and 3%), not a named IBM backend; no hardware run; (iv) kernel CPD, BOCPD, TS-CP2 not run;
(v) on USC-HAD the validation set is small, so the 1/1000 false-alarm calibration is coarse.

Hypotheses (paired over seed x condition; condition = activity on USC-HAD, record on AFDB; bootstrap 5,000):
- R1: Z-MEWMA with 1 shot has higher F1 than the trained QAE L=1 at infinite shots.
- R2: Z-MEWMA with 16 shots is non-inferior (margin 0.02) to the classical MEWMA.
- R3: Z-MEWMA exact beats per-window T2 -> CUSUM on the same features by more than 0.10.
Outcomes are reported per dataset, including failures.

## A3 outcomes (2026-11-12, results/real, tables in results/real_report)
- USC-HAD (1,012 events, 5 seeds): R1, R2, R3 all NOT SUPPORTED. Z-MEWMA F1 0.429 (1 shot), 0.648 (16 shots), 0.680 (exact) vs QAE L=1 0.663,
  classical MEWMA 0.741, per-window T2 -> CUSUM 0.772, Mahalanobis 0.771. Changes here are abrupt and large with a 10 s tolerance; per-window scoring reacts faster
  than a MEWMA with r = 0.05. Test false alarms exceed the calibrated target for every method (1.7-2.3 per 1,000 windows for MEWMA charts, 4-14 for score -> CUSUM rules),
  so F1 values are not at equal false-alarm rates; subject shift breaks the validation calibration.
- MIT-BIH AFDB (36 events, 5 seeds): INCONCLUSIVE. Every method has F1 below 0.2 and the Mahalanobis compressor check fails, so the descriptor + PCA compressor
  does not carry the rhythm change. Per Section 2 the compressor must be fixed (RR-interval features or the planned conv autoencoder) before models can be compared.
- Consequence: the A2 claim is supported on synthetic small persistent changes only. It does not generalise to abrupt activity transitions with the Stage 1 chart setting.


---

# Amendment A4 (2026-11-13): stream-baseline reference, multi-rate chart, RR-interval ECG compressor. Pre-registered before any test-subject or test-record result of A4 was computed

## Why
A3 failed on USC-HAD and was inconclusive on AFDB. Two follow-ups were requested: (1) rebuild the ECG compressor on beat-to-beat intervals,
(2) sweep the chart smoothing constant on USC-HAD. A3 test results at r = 0.05 on the same USC-HAD test subjects are already known, so A4 is a post hoc amendment
for that dataset; every design choice below was made on training and validation subjects only.

## Design exploration (explore_a4.py, results/a4_explore; USC-HAD training and validation subjects only, tuning transitions built from the 5 validation subjects)
- Subject offset, not the smoothing constant, is the main cause of the A3 failure. Centring each stream on its own first 10 windows raised F1 on the tuning
  transitions from 0.75 to 0.96 (classical MEWMA, r = 0.05), from 0.36 to 0.89 (signed readout, 1 shot, r = 0.05), and from 0.82 to 0.96 (per-window T2 -> CUSUM).
- The best single smoothing constant depends on the shot budget and the baseline (0.1-0.2); r = 1 fails at 1 shot. A multi-rate chart (r = 0.05, 0.2, 0.8 run in parallel,
  one joint calibration) is within 0.01 of the best single rate in every setting and needs no change examples.
- These numbers are optimistic: the calibration streams come from the same validation subjects. They are design evidence, not results.

## Method changes (same 8 angles for every model, same false-alarm target of 1 per 1,000 windows)
1. Stream-baseline reference (B warm-up windows): the descriptors of every stream are centred by the mean of the stream's own first B windows, assumed change-free,
   before PCA(8) -> angles. Training, validation and test streams are treated identically. Monitoring starts at window B; earlier windows raise no alarm and are not counted.
   B = 10 on USC-HAD (6.5 s), B = 40 on AFDB (127.5 s). The population reference (B = 0, as in A3) is run under the same monitoring start as the secondary analysis.
2. Multi-rate MEWMA: three recursions with r = (0.05, 0.2, 0.8); alarm when any statistic exceeds kappa times its own threshold; each threshold is calibrated alone
   to the target on change-free validation streams, then kappa is set by bisection so that the union meets the target; all recursions restart after an alarm.
   Used for the classical chart and for the signed readout alike. Single-rate r = 0.05 (A3 setting) and r in {0.1, 0.2, 0.4, 0.7, 1.0} are reported as a descriptive sweep.
3. Score -> CUSUM baselines keep k = 0.5 (plan). k in {0.25, 1, 2} is reported for the classical T2 score and the trained QAEs so that the baselines are not handicapped.
4. ECG compressor: beats from the PhysioNet .qrs annotations (automated detector, not manually corrected). 30 s windows, 2.5 s stride. 12 descriptors of the RR intervals
   inside the window: mean, log SD, log RMSSD, RMSSD/mean, fraction of successive differences above 50 ms, Shannon entropy of the 50 ms histogram, turning-point ratio,
   log median absolute deviation, median, Poincare SD1/SD2, log range, fraction of successive differences above 10% of the mean. Windows with fewer than 4 intervals reuse the
   nearest earlier valid window. Then z-score -> PCA(8) -> angles as in Stage 1.
5. AFDB protocol: stream = 131 windows (100 before the onset, tolerance 30), onset of "(AFIB" after at least 277.5 s of "(N" and lasting at least 75 s: 31 onsets in 15 records.
   Records without any change-free "(N" stream (3 records, also without qualifying onsets) are dropped, leaving 20. Record-wise 5-fold cross-validation, repeated for 5 seeds:
   4 test records, 4 validation records, 12 training records; up to 8 change-free streams per training record, 60 per validation record.
6. False alarms are also measured on change-free streams of the TEST subjects or records (up to 30 per AFDB record; all walking chunks on USC-HAD). A second, clearly labelled
   analysis recalibrates every threshold on those streams ("matched false alarms"); it uses test-subject data and is not a deployable result.
7. No per-dataset tuning of any trained model (QAE lr 0.03, 40 epochs; AE lr 0.01, 40 epochs; 3 restarts). Assumed readout error 1% / 3% as in A3. No hardware run.

## Hypotheses (primary analysis = stream baseline, validation calibration; F1 on event streams)
- P1: signed readout + multi-rate MEWMA with 1 shot per window has higher F1 than the trained QAE L=1 at infinite shots (lower CI bound > 0). P1b: same against QAE L=3.
- P2: signed readout + multi-rate MEWMA with 16 shots is non-inferior (margin 0.02) to the classical multi-rate MEWMA on exact angles.
- P3 (accumulate-then-test at one shot): on the same 1-shot signed features, multi-rate MEWMA beats per-window T2 -> CUSUM by more than 0.10 F1.
- P4 (baseline): the stream baseline raises F1 of the signed readout + multi-rate MEWMA at 16 shots over the population reference (lower CI bound > 0).
- P5: signed readout + multi-rate MEWMA with 16 shots is non-inferior (margin 0.02) to the classical per-window T2 -> CUSUM on exact angles.
- Reported without a criterion: equal shot budgets (signed readout vs trained QAE at 1 and 16 shots), readout error, the r and k sweeps, the matched-false-alarm analysis,
  and all of the above under the population reference.
Statistics: USC-HAD, paired over seed x activity cells, bootstrap 5,000 (as A3). AFDB, the patient is the unit: counts are summed over seeds per record and records are
resampled (cluster bootstrap 5,000) for the difference of pooled F1; with 15 records carrying 31 onsets the intervals will be wide. Negative outcomes are reported as such.
Scripts: src/data_a4.py, src/charts2.py, run_a4.py, aggregate_a4.py; results in results/a4, tables in results/a4_report.

## A4b (added 2026-11-13 after the closed-form A4 results, before any Stage 1 multi-rate result): one chart setting on the synthetic streams
The same multi-rate chart (0.05, 0.2, 0.8; no tuning) is run on the Stage 1 streams (seeds 0-4, sigma 0.5 and 1.0, no stream baseline because there is no subject effect).
- S1: signed readout + multi-rate chart with 1 shot has higher F1 than the trained QAE L=1 at infinite shots (lower CI bound > 0), as H1.
- S2: signed readout + multi-rate chart with 16 shots is non-inferior (margin 0.02) to the classical multi-rate chart.
- S3: the multi-rate chart with 16 shots is non-inferior (margin 0.02) to the single-rate r = 0.05 chart of A2 with 16 shots.
Scripts: run_stage1e.py, aggregate_stage1e.py; results in results/stage1e, table in results/stage1e_report.


---

# Amendment A5 (2026-11-14): ECG set aside; the A4 pipeline on four further sensor datasets; two-basis readout. Pre-registered before any A5 test-unit result was read

## Why
- Decision of 2026-11-14 (Dr. Gupta): leave the ECG dataset, because detection there depends on beat segmentation, and evaluate on other real-world datasets that match the method.
- AFDB is not deleted from the record. Its A4 results are reported under "A4 outcomes" as a negative result. Its QAE L=1 trainings and the population-reference QAE trainings
  were stopped on 2026-11-14 and are reported as not run.
- Selection rule for new datasets, fixed before any result: continuously sampled multichannel sensor data; no event-segmentation step; regime changes that last longer than
  the tolerance window; change-free recordings of every unit for calibration; a unit-wise split (subject or operating condition) is possible; public download without registration.
  Datasets were chosen on these properties and on a sanity check that uses training and validation units only. Every dataset examined is listed below and is reported whatever the outcome.

## Datasets (downloaded 2026-11-14; parsed by src/data_a5.py into data/<name>_cache.npz)
| Dataset | Source | Units | Signal | Normal regime | Change regimes |
|---|---|---|---|---|---|
| MotionSense | github.com/mmalekzadeh/motion-sense, A_DeviceMotion_data | 24 subjects | phone in trouser pocket, 50 Hz, 6 channels (gravity + user acceleration; rotation rate) | walking | downstairs, upstairs, jog, sit, stand |
| WISDM v1.1 | cis.fordham.edu/wisdm | 36 users | phone accelerometer, 3 channels, nominal 20 Hz | walking | jog, upstairs, downstairs, sit (23 users), stand (24 users) |
| PAMAP2 | UCI id 231 | 9 subjects (protocol sessions) | chest IMU, 100 Hz, 6 channels (16 g accelerometer, gyroscope) | walking | up to 11 other protocol activities |
| CWRU bearing | engineering.case.edu/bearingdatacenter, 48 kHz drive-end set | 4 motor loads (0-3 hp) | drive-end and fan-end accelerometers, 2 channels | healthy bearing | 9 seeded faults: inner race, ball, outer race (6 o'clock) x 0.007, 0.014, 0.021 inch |
- WISDM time stamps are irregular: repeated stamps are dropped, a bout ends at a gap above 1 s or at a backward stamp, each bout is resampled to 20 Hz by linear interpolation,
  bouts under 5 s are dropped. PAMAP2 bouts are runs of one activity label of at least 4 s; missing samples are interpolated; a bout with more than 10% missing in a channel is dropped.
  CWRU file numbers were checked against the recorded shaft speed (about 1796, 1772, 1750, 1725 rpm for 0-3 hp).
- PAMAP2 was still being parsed when this amendment was written. It is included if at least 3 validation subjects have change-free walking streams; its sanity check is appended below when available.
- Considered and not used, with the reason: MHEALTH (one minute of walking per subject, too little for calibration; not downloaded), HAPT (walking bouts of 15-20 s are shorter than one stream),
  SKAB and TCPD (no change-free reference segment of sufficient length), bearing run-to-failure sets (4 failures only).

## Protocol (the USC-HAD protocol of A4; nothing is tuned per dataset)
- Stream = 30 windows of the normal regime + 21 windows of another regime of the same unit, spliced as on USC-HAD. Change at window 29, tolerance 20 windows, warm-up B = 10,
  monitoring from window 10. Up to 5 post-change segments per (unit, regime), evenly spaced and non-overlapping. The events are spliced, not naturally occurring transitions;
  this limitation is to be stated with every result.
- Inertial sets: 2 s windows, 0.5 s stride, the USC-HAD descriptors; the USC-HAD frequency bands are clipped at the Nyquist frequency and a band above it is dropped (WISDM: 11 descriptors).
  CWRU: 2,048-sample windows (42.7 ms), 512-sample stride, bands 50-500, 500-1,500, 1,500-3,000, 3,000-6,000, 6,000-12,000, 12,000-24,000 Hz, peak band 50-6,000 Hz.
- Splits, 5 seeds: units are split train : validation : test in the USC-HAD proportion 5 : 5 : 4 (MotionSense 8 / 9 / 7, WISDM 13 / 13 / 10, PAMAP2 by the same rule).
  CWRU: test load = seed mod 4, validation load = the next load (seed 4: the one after), the other two loads train.
- Compute caps, identical for every model: at most 120 training chunks (4,920 windows; 5,000 windows for B = 0), 400 validation streams, 400 change-free test streams, drawn with a fixed seed.
- All A4 models with the A4 hyperparameters (QAE lr 0.03, 40 epochs; AE lr 0.01, 40 epochs; 3 restarts). False-alarm target 1 per 1,000 windows on validation units.
  False alarms are also measured on change-free streams of the test units; the matched-false-alarm analysis is secondary. QAE L=1 and L=3 are trained for the stream baseline only,
  so the population-reference analysis (B = 0) on the new datasets is closed-form only.

## Sanity check (explore_a5.py, results/a5_explore; training and validation units only; thresholds and tuning events come from the same validation units, so the numbers are optimistic)
| Dataset, B = 10 | Classical multi-rate chart | Classical T2 -> CUSUM | Signed readout 1 shot + chart | Signed readout 16 shots + chart | Signed readout 1 shot, T2 -> CUSUM |
|---|---|---|---|---|---|
| MotionSense | 0.933 | 0.975 | 0.843 | 0.919 | 0.143 |
| WISDM | 0.779 | 0.782 | 0.813 | 0.771 | 0.147 |
| CWRU | 1.000 | 0.998 | 0.996 | 1.000 | 0.405 |
With the population reference (B = 0) the same four chart/score columns are 0.690 / 0.651 / 0.547 / 0.659 (MotionSense), 0.631 / 0.591 / 0.520 / 0.614 (WISDM), 0.989 / 0.978 / 0.940 / 0.985 (CWRU).
Stated in advance: on MotionSense the classical per-window score is expected to beat the charts (stairs: 0.41 and 0.62 for the 1-shot chart), so P5 is expected to fail there.
CWRU is expected to be easy for every method and not to separate them.

## Design exploration: a second measurement basis (explore_a5b.py; validation units of USC-HAD, MotionSense and WISDM only)
- The Z readout has mean cos(a), an odd function of the feature deviation: it responds to a shift of the mean, not to a change of spread. Stairs differ from walking mainly in spread.
- Reading the same product state in the X basis has mean sin(a), an even function of the deviation. Chart on both readouts, F1 on tuning transitions, Z-only against Z+X at the same total budget:
  MotionSense 0.886 -> 0.904 (2 shots), 0.910 -> 0.952 (16 shots); WISDM 0.795 -> 0.820, 0.760 -> 0.809; USC-HAD 0.952 -> 0.941, 0.961 -> 0.955 (slightly worse).
  A single tilted basis was worse than Z-only everywhere and is dropped. The classical per-window score stays ahead on MotionSense (0.975).
- On WISDM the exact Z features score lower (0.686) than the 1-shot features (0.803). Shot noise seems to act as a regulariser of the chart's covariance; a shrinkage covariance for the
  classical charts was not tried and could close or reverse this gap.

## Method addition (two-basis signed readout)
Each window's product state is measured n times in the Z basis and n times in the X basis (2n shots per window). The 16 signed averages feed the same multi-rate chart,
with mu and Sigma from change-free training windows measured the same way and the same calibration. Classical counterpart: the multi-rate chart on the 8 angles and their squared
deviations from pi/2 ("classical two-moment chart"). Both are run on USC-HAD and on every new dataset (task closed2 of run_a5.py).

## Hypotheses (primary analysis = stream baseline, validation calibration)
Replication of the A4 method, tested on each new dataset: P1, P1b, P2, P3, P4, P5 exactly as in A4.
Two-basis readout, tested on each new dataset and on USC-HAD:
- T1 (benefit at equal budget): Z+X with 8+8 shots has higher F1 than Z-only with 16 shots (lower CI bound > 0). Expected to hold on MotionSense and WISDM and to fail on USC-HAD.
- T2: Z+X with 8+8 shots is non-inferior (margin 0.02) to the classical two-moment multi-rate chart.
- T3: Z+X with 8+8 shots is non-inferior (margin 0.02) to the classical per-window T2 -> CUSUM on exact angles.
- T4 (accumulate-then-test): at 1+1 shots the chart beats per-window T2 -> CUSUM on the same two-basis features by more than 0.10 F1.
- Reported without a criterion: Z+X 1+1 against Z-only 2 shots; Z+X against the trained QAEs at 16 shots and at infinite shots; readout error; exact two-basis features; B = 0.
Statistics: as USC-HAD in A4 (paired over seed x regime cells, bootstrap 5,000, Wilcoxon). A cross-dataset table lists every outcome per dataset, failures included.
Scripts: src/data_a5.py, src/pool.py, explore_a5.py, explore_a5b.py, run_a5.py, aggregate_a5.py; results in results/a5, tables in results/a5_report.

## A5 addendum (2026-11-14, written before PAMAP2 was run on test subjects): PAMAP2 sanity check
PAMAP2 has 8 subjects with walking (split 3 / 3 / 2), so it meets the inclusion rule above and is run. Its sanity check on validation subjects is poor and is recorded here in advance:
| PAMAP2 | Classical multi-rate chart | Classical T2 -> CUSUM | Signed readout 1 shot + chart | Signed readout 16 shots + chart |
|---|---|---|---|---|
| stream baseline, B = 10 | 0.610 | 0.754 | 0.389 | 0.509 |
| population reference, B = 0 | 0.805 | 0.861 | 0.552 | 0.810 |
The stream baseline lowers F1 here, the opposite of USC-HAD, MotionSense and WISDM. Likely cause (not tested): only 3 training subjects, each with one long outdoor walking bout whose
descriptors drift within a stream, so a 10-window baseline is a noisy reference and the calibrated thresholds exceed what the bounded angle map can reach.
Expected outcomes on PAMAP2 test subjects, stated in advance: P2, P4 and P5 fail; P3 holds. PAMAP2 is reported as a dataset where the method performs poorly.


---

# A4 and A4b outcomes (written 2026-11-14 from results/a4_report and results/stage1e_report; primary analysis = stream baseline, thresholds from validation units)

## USC-HAD (1,012 events over 5 seeds; all trainings complete)
| Model | Shots per window | Event F1 [95% CI over seeds] |
|---|---|---|
| Signed readout + multi-rate chart | 1 | 0.900 [0.831, 0.970] |
| Signed readout + multi-rate chart | 16 | 0.915 [0.879, 0.950] |
| Classical multi-rate chart, exact angles | - | 0.911 [0.871, 0.950] |
| Classical T2 -> CUSUM, exact angles | - | 0.919 [0.864, 0.974] |
| Trained QAE L=1, score -> CUSUM | infinite / 16 / 1 | 0.904 / 0.901 / 0.769 |
| Trained QAE L=3, score -> CUSUM | infinite / 16 / 1 | 0.884 / 0.887 / 0.812 |
| Classical AE h=1 | - | 0.931 [0.892, 0.971] |
- P1 NOT SUPPORTED: 1 shot against QAE L=1 at infinite shots, +0.006 [-0.020, +0.033]. P1b NOT SUPPORTED: against QAE L=3, +0.018 [-0.009, +0.045]. One shot ties the trained QAEs; it does not beat them.
- P2 SUPPORTED (+0.004 [-0.007, +0.015]). P3 SUPPORTED (+0.555 [+0.463, +0.645]). P4 SUPPORTED (+0.229 [+0.160, +0.295]). P5 SUPPORTED (-0.002 [-0.019, +0.017]).
- Equal shot budget (reported): at 1 shot the signed readout leads QAE L=1 by +0.148 [+0.115, +0.184] and QAE L=3 by +0.106 [+0.074, +0.139]; at 16 shots by +0.034 [+0.001, +0.070] and +0.039 [+0.008, +0.074].
- The trained QAE L=1 is below the classical AE h=1 (-0.051 [-0.093, -0.015]). A closed-form spectral QAE read with 1 shot scores 0.898, a tie with the proposed 1-shot method.
- The stream baseline helps every model (+0.18 to +0.34 F1), the trained QAEs most. Subject offset, not the smoothing constant, caused the A3 failure.
- Secondary, thresholds re-set on change-free streams of the test subjects: P2 and P5 NOT supported (-0.018 [-0.031, -0.007]; -0.016 [-0.030, -0.002]); P1 and P1b supported (+0.052 [+0.015, +0.093]; +0.115 [+0.060, +0.177]).
- False alarms on change-free walking of the test subjects are 5 to 16 per 1,000 windows for the charts, above the target of 1; they come from two of the five splits.
- Hard regimes for every model: walk-left (0.58-0.79) and walk-right (0.52-0.65).

## MIT-BIH AFDB with RR-interval features (155 event-evaluations, 31 onsets in 15 records): negative result; dataset set aside on 2026-11-14
| Model | Event F1, pooled [95% CI over records] |
|---|---|
| Signed readout + multi-rate chart, 1 shot | 0.506 [0.393, 0.663] |
| Signed readout + multi-rate chart, 16 shots | 0.291 [0.172, 0.545] |
| Classical multi-rate chart | 0.204 [0.123, 0.446] |
| Classical T2 -> CUSUM | 0.246 [0.158, 0.476] |
| Trained QAE L=3 (infinite / 16 / 1 shots) | 0.545 [0.446, 0.667] / 0.559 / 0.545 |
| Classical AE h=1 | 0.516 [0.397, 0.674] |
- Detection is weak for every method. The trained QAE L=3 and the classical AE are the best models here; the proposed method does not beat them (P1b NOT SUPPORTED, -0.038 [-0.162, +0.124];
  at 16 shots it is -0.268 [-0.389, -0.097] below QAE L=3 at 16 shots).
- P2, P3, P4, P5 meet their criteria (+0.087, +0.135, +0.184, +0.045) but only among weak detectors, with 15 records; they are not used as evidence for the method.
- The multi-rate chart is worse than the single r = 0.05 chart here (-0.231 [-0.413, -0.038] at 16 shots).
- Not run: QAE L=1 on AFDB (so P1 is not evaluated) and the population-reference QAE L=3 (4 of 25 units finished, not reported). The trainings were stopped when the dataset was set aside.
- Causes examined (no alignment error found): pre-onset "(N" segments are often already irregular; in-control T2 is heavy-tailed; the bounded angle map caps the AF score.

## Synthetic streams, A4b (200 conditions)
Signed readout + multi-rate chart: 0.759 (1 shot), 0.824 (4), 0.838 (16), 0.840 (64), 0.842 (exact); classical multi-rate chart 0.843; best trained QAE (L=1, infinite shots) 0.729.
S1 SUPPORTED (+0.030 [+0.014, +0.047]). S2 SUPPORTED (-0.005 [-0.009, +0.000]). S3 NOT SUPPORTED: the multi-rate chart costs 0.019 F1 [-0.026, -0.013] against the tuned r = 0.05 chart of A2.

## What A4 supports and what it does not
- Supported on synthetic data and USC-HAD: with 16 shots per window the signed readout + chart matches the classical chart and the classical per-window score; at one shot, accumulating
  before testing is far better than scoring each window; the signed readout is better than a trained QAE read with the same number of shots.
- Not supported: "one shot beats a trained QAE at infinite shots" holds on synthetic data only (USC-HAD: tie; AFDB: no). No classical baseline is beaten on any dataset.
  No quantum advantage is claimed. All results are simulated; no hardware run and no named-backend noise model.

## A5b (2026-11-14, written before any result of it): the two-basis readout on the synthetic streams
The two-basis readout and the classical two-moment chart are run on the Stage 1 streams with the A4b settings (run_stage1f.py, results/stage1f).
T1 and T2 are evaluated as in A5. Expectation stated in advance: no benefit (T1 fails), because the synthetic changes shift the mean of the window descriptors rather than their spread,
so the X readout adds eight uninformative features. Reported per change type.

## A5c (2026-11-14, written after the A5 results of USC-HAD, MotionSense, WISDM and CWRU were read, before any two-basis or QAE result of PAMAP2 and before the synthetic run below)
Post hoc observation, not a pre-registered result: T4 failed on all four datasets because, once the X basis is read, the per-window control (T2 of the 16 two-basis features -> CUSUM)
works at 1+1 shots as well as or better than the chart (0.909 / 0.943 / 0.863 / 0.993 against 0.906 / 0.915 / 0.828 / 0.998), and is close to the trained QAE L=1 at infinite shots
(0.904 / 0.944 / 0.876 / 1.000). The X outcome of a qubit is -1 with probability sin^2(deviation / 2), so it acts as an untrained per-qubit fidelity test against the in-control state.
Because this was seen after the fact on those four datasets, it is tested only where no result has been read:
- E1 (PAMAP2): two-basis T2 -> CUSUM at 1+1 shots is non-inferior (margin 0.02) to the trained QAE L=1 at infinite shots.
- E2 (PAMAP2): two-basis T2 -> CUSUM at 1+1 shots has higher F1 than the two-basis chart at 1+1 shots (lower CI bound > 0).
- E3 (synthetic streams, run_stage1g.py): expected to FAIL. Two-basis T2 -> CUSUM at 1+1 shots is expected to be worse than the two-basis chart, because per-window scoring is poor for
  small persistent changes (classical T2 -> CUSUM 0.551 against the classical chart 0.843 there). Reported per change type.
The same comparisons are listed for the other four datasets, labelled post hoc.


---

# A5, A5b and A5c outcomes (written 2026-11-14 from results/a5_report and results/stage1e_report; stream baseline B = 10, thresholds from validation units, 5 seeds, all trainings complete)

## Event F1 on test units
| Dataset (events) | Z, 1 shot, chart | Z, 16 shots, chart | Z+X, 2 shots, chart | Z+X, 16 shots, chart | Z+X, 2 shots, per-window score (post hoc) | Classical chart | Classical two-moment chart | Classical per-window score | Trained QAE L=1, infinite / 16 / 1 shots | Trained QAE L=3, infinite | Classical AE h=1 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| USC-HAD (1,012) | 0.900 | 0.915 | 0.906 | 0.920 | 0.909 | 0.911 | 0.928 | 0.919 | 0.904 / 0.901 / 0.769 | 0.884 | 0.931 |
| MotionSense (875) | 0.841 | 0.908 | 0.915 | 0.942 | 0.943 | 0.915 | 0.934 | 0.963 | 0.944 / 0.949 / 0.729 | 0.893 | 0.955 |
| WISDM (1,036) | 0.800 | 0.764 | 0.828 | 0.815 | 0.863 | 0.786 | 0.815 | 0.792 | 0.876 / 0.882 / 0.490 | 0.888 | 0.897 |
| CWRU bearing (225) | 0.996 | 0.998 | 0.998 | 0.998 | 0.993 | 1.000 | 1.000 | 1.000 | 1.000 / 0.993 / 0.831 | 0.996 | 1.000 |
| PAMAP2 (495) | 0.434 | 0.495 | 0.657 | 0.723 | 0.804 | 0.604 | 0.729 | 0.720 | 0.749 / 0.754 / 0.540 | 0.681 | 0.811 |
Synthetic streams (A4b, A5b, A5c): Z chart 0.759 (1 shot), 0.838 (16); Z+X chart 0.745 (2 shots), 0.829 (16); Z+X per-window score 0.563 (2 shots); classical chart 0.843;
classical two-moment chart 0.850; classical per-window score 0.551; trained QAE L=1 0.729; classical AE h=1 0.726.

## Replication of the A4 method (Z basis + multi-rate chart) on the new datasets
- P1 and P1b NOT SUPPORTED on every real dataset: one shot does not beat a trained QAE at infinite shots (against L=1: MotionSense -0.139, WISDM -0.087, CWRU -0.004, PAMAP2 -0.301).
- P2 SUPPORTED on USC-HAD and CWRU. NOT SUPPORTED on MotionSense (-0.014 [-0.034, +0.002]), WISDM (-0.024 [-0.051, -0.000]) and PAMAP2 (-0.095 [-0.129, -0.064]).
- P3 SUPPORTED on all five datasets (+0.340 to +0.681): on one-shot Z features, accumulating before testing is far better than scoring each window.
- P4 SUPPORTED on USC-HAD, MotionSense (+0.351), WISDM (+0.145) and CWRU (+0.345). NOT SUPPORTED on PAMAP2 (-0.247 [-0.313, -0.184]): the stream baseline hurts there, as recorded in advance.
- P5 SUPPORTED on USC-HAD and CWRU. NOT SUPPORTED on MotionSense (-0.068), WISDM (-0.038 [-0.085, +0.014]) and PAMAP2 (-0.214).
- Equal budget of one shot, Z chart against the trained QAE L=1: +0.148 (USC-HAD), +0.101 (MotionSense), +0.294 (WISDM), +0.183 (CWRU), -0.117 (PAMAP2).
  At 16 shots the trained QAE L=1 is ahead on MotionSense (-0.050), WISDM (-0.134) and PAMAP2 (-0.259).
- CWRU does not separate the methods (all at 0.99 to 1.00 except the one-shot trained QAE and one-shot per-window Z score).

## Two-basis readout (T1-T4)
- T1 SUPPORTED where a change alters spread: MotionSense +0.046 [+0.013, +0.084], WISDM +0.055 [+0.028, +0.083], PAMAP2 +0.225 [+0.170, +0.285].
  NOT SUPPORTED on USC-HAD (+0.006), CWRU (+0.000) and the synthetic streams (-0.009 [-0.017, -0.002]); the USC-HAD and synthetic failures were predicted.
- T2 SUPPORTED on MotionSense, WISDM, CWRU. NOT SUPPORTED on USC-HAD (-0.010 [-0.022, +0.001]), PAMAP2 (-0.002 [-0.027, +0.023]) and synthetic (-0.021 [-0.030, -0.012]): narrow misses of the 0.02 margin.
- T3 SUPPORTED on USC-HAD and CWRU. NOT SUPPORTED on MotionSense (-0.021 [-0.040, -0.007]), WISDM (+0.018 [-0.025, +0.068]) and PAMAP2 (+0.011 [-0.035, +0.059]).
- T4 NOT SUPPORTED on any dataset (-0.001, -0.033, -0.045, +0.004, -0.160): with the X basis read, the chart is not better than per-window scoring on activity switches.
- Z+X chart, 16 shots, against the trained QAE L=1 at 16 shots: +0.040, -0.004, -0.078, +0.004, -0.034. Against the classical AE h=1: -0.015, -0.010, -0.099, -0.002, -0.076.
- Assumed readout error (1% / 3%) changes F1 by at most 0.02 on every dataset.

## Confirmation of the post hoc observation (A5c)
- E1 SUPPORTED on PAMAP2: two-basis per-window score at 2 shots against the trained QAE L=1 at infinite shots, +0.064 [+0.017, +0.112]. E2 SUPPORTED on PAMAP2: +0.160 [+0.121, +0.204] over the two-basis chart.
- E3 failed as expected on the synthetic streams: -0.181 [-0.210, -0.154] against the two-basis chart, and -0.165 against the trained QAE L=1.
- Post hoc on the other four datasets, same comparison as E1: +0.014, +0.001, -0.006 [-0.034, +0.023], -0.006. Against the classical AE h=1: -0.037, -0.012, -0.035, -0.006, +0.014 (PAMAP2).
- Reading: per-window scoring suits large abrupt changes (activity switches), the chart suits small persistent changes (synthetic). Neither rule is good on both. A single combined rule was not tested.

## Ranking over the five real datasets (13 methods, descriptive; Friedman p = 0.0009)
Mean F1: classical AE h=1 0.919 (best mean rank, 1.6), two-basis per-window score at 2 shots 0.902 (post hoc), trained QAE L=1 at 16 shots 0.896 and at infinite shots 0.894,
classical two-moment chart 0.881, two-basis chart at 16 shots 0.880, classical per-window score 0.879, trained QAE L=3 0.868, two-basis chart at 2 shots 0.861,
classical chart 0.843, Z chart at 16 shots 0.816 and at 1 shot 0.794, trained QAE L=1 at 1 shot 0.672 (worst).

## What A5 supports and what it does not
- Supported: at one shot per window the Z readout + chart beats a trained QAE read with one shot on four of five real datasets; reading a second basis recovers changes of spread;
  two shots per window with no training reach the level of a trained QAE at infinite shots on the real activity and bearing data (confirmed on one untouched dataset, post hoc on four).
- Not supported: the proposed method does not beat the classical AE or the classical per-window score on any real dataset, and a trained QAE with 16 shots or more is better than the
  chart-based method on MotionSense, WISDM and PAMAP2. The stream baseline is not universal (it fails on PAMAP2). No rule works on both the synthetic and the real changes.
- False alarms on change-free streams of test units are above the target of 1 per 1,000 windows: about 1 to 7 on MotionSense and 1 to 3 on WISDM, CWRU and PAMAP2.
- Limits: events are spliced, not naturally occurring; all results are simulated (no hardware, no named-backend noise model); the classical charts use no shrinkage covariance;
  every dataset here has now been looked at, so a combined rule must be tested on new data.


---

# Amendment A6 (2026-11-19): combined alarm rule, four untouched datasets, 20 seeds, named-backend noise model. Pre-registered before any A6 result was computed

## Why
- A5 left one open question: per-window scoring suits large abrupt changes (activity switches), the chart suits small persistent changes (synthetic streams), and neither rule is good on both. A combined rule was not tested, and every A5 dataset has already been read.
- Further gaps listed in A5: no named-backend noise model, no shrinkage covariance for the classical charts, 5 seeds only, spliced events only.
- Deviation from Section 0: the runs move to the institute HPC (one 128-core node, PBS Pro; shared, so 16-32 cores per job). Python 3.12.7, NumPy 2.5.4, SciPy 1.18.1 (the versions of the original PC), Qiskit 2.6.2, Qiskit Aer 0.18.4, qiskit-ibm-runtime fake backends.

## Method addition: combined alarm rule (fixed here, not tuned on any data)
On the two-basis signed features (A5: n shots in Z + n in X per window) run, in parallel, (a) the multi-rate MEWMA (r = 0.05, 0.2, 0.8) and (b) the per-window Hotelling T2 of the same 16 features, standardised with change-free validation mean and SD, into a one-sided CUSUM (k = 0.5).
Alarm when any MEWMA statistic exceeds kappa times its own threshold or the CUSUM exceeds kappa times its own threshold; every recursion restarts after an alarm. Each threshold is calibrated alone to 1 false alarm per 1,000 windows on change-free validation streams; kappa is then set by bisection so that the union meets the target. This is the A4 multi-rate construction with the per-window CUSUM as one more member; no change example is used. Code: src/charts6.py.
Classical counterparts: the same combined rule on the 8 exact angles and on the two-moment features (angles and squared deviations from pi/2). Every classical chart and score is also run with a Ledoit-Wolf shrinkage covariance (reported, no hypothesis).

## Datasets never used before A6 (selection rule of A5 unchanged; chosen on documentation and on label/bout statistics only; no detector was run on them before this amendment)
| Dataset | Source | Units | Signal | Normal | Change regimes |
|---|---|---|---|---|---|
| HARTH | UCI 779 | 22 subjects, free-living, about 2 h each | back + thigh 3-axis accelerometers, 50 Hz, 6 channels | walking | running, shuffling, stairs up, stairs down, standing, sitting, lying, cycling (sit), cycling (stand) |
| HAR70+ | UCI 780 | 18 adults aged 70-95, free-living, about 40 min each | same sensors as HARTH, 50 Hz | walking | shuffling, stairs up, stairs down, standing, sitting, lying |
| DSADS | UCI 256 (Daily and Sports Activities) | 8 subjects, 5 min per activity | torso IMU accelerometer + gyroscope, 25 Hz, 6 channels | walking in a parking lot | the other 18 activities |
| Paderborn bearings | KAt Bearing DataCenter, Paderborn University | 4 operating conditions | vibration + two motor phase currents, 64 kHz, 3 channels | 6 healthy bearings (K001-K006) | 13 bearings with real (run-in) damage: KA04, KA15, KA16, KA22, KA30, KI04, KI14, KI16, KI18, KI21, KB23, KB24, KB27 |
- HARTH and HAR70+: sessions split at time-stamp gaps above 0.1 s and resampled to 50 Hz; bouts = runs of one label of at least 4 s; labels 130/140 (inactive cycling) unused. DSADS: the 60 consecutive 5 s files of each activity form one 5 min bout; har_spec(25) gives a 0.48 s stride (12 samples), stated as a deviation from 0.5 s.
  Paderborn: first 4 of the 20 measurements (4 s each) per bearing and condition; the CWRU window, stride and bands unchanged (2,048-sample windows = 32 ms at 64 kHz); units are the 4 operating conditions with the CWRU rotation (test = seed mod 4).
- Protocol: the A5 switch protocol unchanged (30 + 21 windows, change at window 29, tolerance 20, warm-up B = 10, monitoring from window 10, up to 5 segments per unit and regime, caps 120 / 400 / 400, unit split 5 : 5 : 4).
- Natural transitions (HARTH, HAR70+ only): a walking bout at least 30 windows long followed in the same session by a bout of another used label at least 21 windows long gives one UNSPLICED stream (last 30 walking windows + first 21 windows of the next bout). Label statistics, computed before any detector: about 37 such transitions in HARTH and 31 in HAR70+, mostly walking -> standing. They are evaluated on the test subjects of each seed with the thresholds of the main analysis.

## Stronger statistics
Seeds 0-19 (A4/A5: 0-4) for every closed-form method and the trained QAE L=1 on all nine datasets (USC-HAD, MotionSense, WISDM, CWRU, PAMAP2, HARTH, HAR70+, DSADS, Paderborn) and on the synthetic streams (Stage 1 generator, sigma 0.5 and 1.0). On the five A5 datasets, seeds 5-19 are new random unit splits of data already read; results there are labelled "development data", and the combined rule there is post hoc. QAE L=3 is not rerun (it was below L=1 on 4 of 5 A5 datasets).

## Named-backend device-noise model (seeds 0-4, B = 10, all nine datasets)
- Backends: IBM calibration snapshots FakeBrisbane (Eagle, 127 qubits, ECR) and FakeTorino (Heron, 133 qubits, CZ), both calibrated 2025-02-26, with NoiseModel.from_backend in Qiskit Aer (gate depolarising + thermal relaxation errors, per-qubit readout assignment errors).
- Signed readout: the 8 physical qubits with the lowest readout error. Outcome probabilities per qubit and basis are tabulated with the density-matrix simulator on a 0.125-degree grid of encoding angles (product state, local noise) and checked against full 8-qubit sampled Aer runs (per-qubit frequencies and pairwise outcome correlations). Features are then sampled with n shots per basis as before; mu and Sigma come from noisy training readouts of the same backend.
- Readout-error mitigation (per-qubit assignment-matrix inversion) is an affine map of each feature, and T2 and the MEWMA statistic with mu and Sigma refitted are invariant to such maps. Prediction: identical alarms with and without mitigation (checked numerically).
- Trained QAE L=1 (CNOT ring): transpiled to FakeBrisbane (optimisation level 3, seed = data seed); exact noisy trash probabilities from Aer density-matrix runs, readout errors applied, then 1,024 and 16 shots.
  Added 2026-11-19 after a timing check without data (src/bench_noise_a6.py), before any A6 noise result: routing is restricted to the 8-qubit path of FakeBrisbane with the lowest sum of
  ECR and readout errors (native ECR directions only), because unrestricted routing pulled in 12 qubits and the 12-qubit density matrix took more than 2.5 s per window. On that path the ring needs
  27 ECR gates (depth 110); without noise the routed circuit reproduces the NumPy simulator to 2e-15.
- Still not done: a hardware run.

## Hypotheses (primary analysis: B = 10, thresholds from validation units, F1 on event streams of the test units, 20 seeds, paired over seed x regime cells, bootstrap 5,000, margin 0.02)
Tested separately on HARTH, HAR70+, DSADS, Paderborn and the synthetic streams:
- C1 (one rule for both change types): the combined rule on two-basis features with 1+1 shots is non-inferior to BOTH of its components on the same sampled features: the chart (ZX-MEWMA 1+1) and the per-window score (ZX-T2->CUSUM 1+1). Both lower CI bounds must exceed -0.02.
- C2: the combined rule with 8+8 shots is non-inferior to the trained QAE L=1 at infinite shots (real datasets only).
- C3: the combined rule with 8+8 shots is non-inferior to the classical two-moment combined rule on exact angles.
Device noise (seeds 0-4, nine datasets, paired over seed x regime cells):
- C4: the combined rule with 8+8 shots under the FakeBrisbane noise model is non-inferior (margin 0.02) to the same rule without device noise; the same test for FakeTorino.
Natural transitions (HARTH and HAR70+ pooled, secondary, small sample):
- C5: on unspliced walking -> other transitions the combined rule with 8+8 shots is non-inferior (margin 0.02) to the trained QAE L=1 at infinite shots (events pooled over seeds; bootstrap over subjects).
Reported without a criterion: all methods on the five A5 datasets with 20 seeds (development data; the combined rule there is post hoc); Ledoit-Wolf vs sample covariance; B = 0; false alarms on change-free test streams; the matched-false-alarm analysis; the trained QAE under device noise at 1,024 and 16 shots; the Friedman test and Nemenyi critical difference over the nine datasets.

## Expectations stated in advance
- The union pays for its joint calibration: each member's threshold rises by kappa. Where one member dominates, the combined rule is expected to trail that member by about 0.01, so C1 may fail narrowly where one component is clearly better (most likely the synthetic streams, where the per-window score is far weaker).
- C4 is expected to hold: on the chosen qubits readout errors are of the order of 1% and single-qubit gate errors are smaller; the assumed 1-3% readout error of A5 changed F1 by at most 0.02.
- The trained QAE is expected to lose more under device noise than the signed readout, because its transpiled circuit carries the two-qubit gates of the CNOT ring plus routing.
- No classical baseline is expected to be beaten; the claim remains parity at a few shots per window without circuit training.
Scripts: src/data_a6.py, src/charts6.py, src/noise_a6.py, run_a6.py, run_stage1h.py, aggregate_a6.py; results in results/a6 and results/stage1h; tables in results/a6_report.


---

# A6 outcomes (written 2026-11-19 from results/a6_report, results/a6/diag_tables_*.json; all A6 tasks complete: 360 closed-form, 180 QAE L=1, 45 noise, 40 synthetic units)

## Confirmatory tests (new datasets and synthetic streams; paired over seed x regime cells, margin 0.02)
| Test | HARTH | HAR70+ | DSADS | Paderborn | Synthetic |
|---|---|---|---|---|---|
| C1a combined 1+1 vs chart 1+1 | -0.005 [-0.027, +0.014] NOT SUPPORTED | +0.002 [-0.010, +0.014] SUPPORTED | +0.024 [+0.016, +0.031] SUPPORTED | -0.008 [-0.014, -0.002] SUPPORTED | -0.012 [-0.014, -0.010] SUPPORTED |
| C1b combined 1+1 vs per-window 1+1 | -0.008 [-0.034, +0.015] NOT SUPPORTED | +0.016 [+0.001, +0.033] SUPPORTED | +0.004 [-0.002, +0.010] SUPPORTED | +0.016 [+0.010, +0.024] SUPPORTED | +0.161 [+0.148, +0.173] SUPPORTED |
| C2 combined 8+8 vs QAE L=1 exact | +0.042 [+0.011, +0.074] SUPPORTED | +0.013 [-0.013, +0.047] SUPPORTED | +0.084 [+0.066, +0.103] SUPPORTED | -0.004 [-0.013, +0.006] SUPPORTED | - |
| C3 combined 8+8 vs classical two-moment combined | +0.045 [+0.021, +0.073] SUPPORTED | +0.010 [-0.018, +0.043] SUPPORTED | -0.005 [-0.011, +0.000] SUPPORTED | +0.019 [+0.010, +0.028] SUPPORTED | -0.031 [-0.036, -0.027] NOT SUPPORTED |
- C1 (both parts) holds on HAR70+, DSADS, Paderborn and the synthetic streams. On HARTH both parts fail on the lower bound only (point estimates -0.005 and -0.008); the HARTH intervals are wide (171 cells, few events per cell).
- The expectation that C1 would fail narrowly on synthetic data was wrong: the combined rule trails the chart by 0.012 there, inside the margin.
- C3 fails on the synthetic streams (-0.031): with 8+8 shots the sampled readout still loses to exact two-moment features on small persistent changes.

## Device noise (seeds 0-4, nine datasets pooled, 421 cells)
- C4 SUPPORTED for both backends: FakeBrisbane +0.013 [+0.005, +0.022], FakeTorino +0.009 [+0.003, +0.015] (noisy minus ideal). Per dataset: Brisbane 8 of 9 meet the margin (HAR70+ -0.030 [-0.080, +0.004]); Torino 9 of 9.
- Mitigation: 842 of 842 alarm sequences identical with and without per-qubit readout mitigation (Proposition).
- Trained QAE L=1 under FakeBrisbane noise (exact trash probabilities): pooled +0.001 [-0.001, +0.003] against ideal. The expectation that the QAE would lose more under noise than the readout was wrong: neither loses.
- Table check (deviation to report): the per-qubit tables use the asymmetric calibrated readout errors P(1|0), P(0|1); NoiseModel.from_backend uses one symmetric error per qubit (the mean of the two).
  The full sampled 8-qubit check therefore deviated from the tables in the X basis near p = 0 (max |z| 4.54 Brisbane, 10.45 Torino; 200 windows x 8 qubits per basis). scripts/diag_tables.py shows that with the
  symmetric readout substituted the worst residuals fall to |z| <= 2.2, so the gate-noise part of the tables is exact and the difference is the readout convention only (at most about 0.005 in probability).
  Pairwise outcome correlations reach 0.071 / 0.078, above the per-pair 3-SE bound of 0.047 but taken over 5,600 pairs per basis; the noise model has no correlated term, so this was not investigated further. Not rerun.

## Natural transitions (HARTH 28 transitions in 16 subjects, HAR70+ 26 in 12 subjects, all walk -> stand; 283 event-evaluations over 20 seeds)
- C5 NOT SUPPORTED: combined 8+8 vs QAE L=1 exact -0.013 [-0.058, +0.034] (78 cells). Pooled F1: combined 1+1 0.891, combined 8+8 0.877, QAE L=1 0.893, AE h=1 0.897.
- Deviations: counts are 28 / 26 against "about 37 / 31" stated in advance (the cause of the difference was not investigated); the bootstrap is over seed x regime cells, not subjects, because the per-event subject is not stored.

## Reported without criterion
- Development data (20 seeds, combined rule post hoc): C1a met on all five; C1b not met on MotionSense, WISDM, PAMAP2 (-0.015, -0.020, -0.038); C2 not met on WISDM (-0.044); C3 not met on PAMAP2 (-0.014 [-0.025, -0.003]).
- Ranking over nine real datasets (10 methods): Friedman chi2 20.2, p = 0.016, Nemenyi CD 4.52. Classical AE h=1 best (mean rank 2.61, mean F1 0.929), combined 8+8 second (4.00, 0.920), classical two-moment combined 4.89 (0.914). Only AE h=1 vs Z chart 1 shot exceeds the CD.
- Ledoit-Wolf vs sample covariance: |difference| <= 0.003 everywhere.
- False alarms on change-free test streams exceed the target where unit shift is large: Paderborn 2.33 / 5.12 / 8.10 and USC-HAD 2.87 / 4.77 / 8.16 per 1,000 windows for the combined rule at 1+1 / 8+8 / exact. Fewer shots give fewer false alarms (shot noise widens Sigma).
- Classical AE h=1 beats the combined 8+8 rule on USC-HAD (-0.028), WISDM (-0.065), HARTH (-0.026, CI includes 0). No classical baseline is beaten consistently. No quantum advantage is claimed.


---

# Amendment A7 (2026-11-20): reviewer-driven additions, written after the A6 results were read and before any A7 result
Status: every A7 analysis is POST HOC with respect to A6 and is reported as such. No A6 outcome is re-labelled. Nothing below is tuned on test data:
every new detector is calibrated to the same false-alarm target on change-free validation streams, and every hyperparameter is fixed here or chosen on
change-free training/validation data only.

## New baselines (task base7; nine datasets, seeds 0-19, B = 10; same compressor angles, splits and calibration)
- BOCPD (Adams and MacKay 2007): independent normal-gamma model per angle, prior from training windows (kappa0 = 1, alpha0 = 2, beta0 = training
  variance), constant hazard 1/100, alarm when the posterior mass on run lengths <= 3 exceeds h, reset after an alarm and 4-window refractory period.
- RuLSIF (Liu et al. 2013): alpha-relative Pearson divergence (alpha = 0.1, lambda = 0.1, Gaussian kernel width = median distance of training
  windows) between the 5 windows before and the 5 most recent windows, symmetric, as a per-window score followed by the same CUSUM (k = 0.5).
- LSTM autoencoder: encoder and decoder LSTM (16 units) over the last 8 windows, Adam lr 1e-3, 40 epochs, batch 256, epoch with lowest
  validation loss kept; reconstruction error of the context -> CUSUM. PyTorch 2.5.1 (CPU).
- SSA-AN-AE, a streaming pipeline in the design of the authors' earlier real-time detectors (not their exact code): per-angle SSA denoising
  (lag 8, rank 2 subspace from training windows), adaptive normalisation with trailing statistics (20 windows, floor 0.5 of the training variance),
  autoencoder 8-4-8 (same trainer as AE h=1), reconstruction error -> CUSUM.
- Spectral (optimal) QAE (Yuan et al.): projector on the top 32 eigenvectors of the training density matrix (3 trash qubits), exact and 16 shots -> CUSUM.
- Classical emulation control: exact two-basis features (cos, sin) with the expected shot-noise covariance of n = 1 and n = 8 added to Sigma,
  combined rule. Tests whether the sampled readout's better transfer comes from variance inflation alone.

## Tuned trained QAE (task qaetune7; four A6 datasets, seeds 0-19)
Grid L in {1, 2} x learning rate in {0.01, 0.03, 0.1}, 80 epochs, 3 restarts; the configuration with the lowest validation loss (change-free
validation windows) is kept per unit. Read exactly and with 16 and 1,024 shots.

## Sensitivity (task sens7; four A6 datasets, seeds 0-19), one factor at a time around the A6 setting, combined rule at 1+1 and 8+8
alpha in {2.5e-4, 5e-4, 1e-3, 2e-3, 4e-3} (also AE h=1, classical two-moment combined, trained QAE L=1, giving detection-versus-false-alarm curves);
CUSUM k in {0.25, 1.0}; MEWMA rates (0.05), (0.2), (0.8), (0.02, 0.1, 0.5); tolerance W = 10 (also for the three baselines); encoded angles d in {2, 4, 6}
(first d principal components); angle scale s multiplied by 0.5 and 2; warm-up B in {5, 20}.

## Device noise (task noise7)
Seeds 5-9 added for all nine datasets (both backends, readout, mitigation, QAE on FakeBrisbane); trained QAE on FakeTorino for seeds 0-9.
Classical control for the small positive noise effect: ideal outcome probabilities contracted per qubit, p' = lambda/2 + (1 - lambda) p, with
lambda = e(1|0) + e(0|1) of each backend's selected qubits (no gate noise), combined rule at 8+8.

## Re-analysis (no new runs)
Primary A6 outcomes are kept. Added as robustness checks: Nadeau-Bengio corrected resampled t-test over seed-level differences (test/train unit
ratio), seed-cluster bootstrap, Holm correction within each hypothesis family, synthetic C1/C3 on seeds 5-19 only (seeds 0-4 were used in A2-A5),
ablation table (B = 0, Z-only, members, shots, Ledoit-Wolf), delay with misses penalised at W, Poisson interval of the validation false-alarm rate,
Friedman/Nemenyi on distinct methods with pairwise Wilcoxon-Holm against the proposed rule, summary without the ceiling datasets (HAR70+, CWRU),
lag-1 autocorrelation of the angles, per-window compute time of each detector.

## Hardware (task hw7, only if an IBM Quantum account is available)
One dataset and seed, Z and X single-shot readout of all needed windows on an IBM processor (windows packed 15 per circuit on disjoint qubits),
training, validation and test windows all measured on the device; the combined rule as specified; wall-clock and quantum-seconds recorded.

## A7 deviation (2026-11-20, after the base7 results were read)
BOCPD as registered (alarm when the posterior mass on run lengths <= 3 exceeds h) detected only 21% of 1-sigma mean shifts on synthetic i.i.d.
Gaussian streams calibrated to the same target, a sanity check that uses no evaluation data. The window was therefore widened to m = 20
(= the tolerance W), chosen on those synthetic streams only (recall 0.98 there). Both versions are reported. On synthetic AR(1) streams
with lag-1 correlation 0.5 (the angles have lag-1 autocorrelation up to about 0.5) BOCPD fails for every m, because its model assumes
independent observations within a segment.

## A7 hardware extension (2026-11-20, registered before any of these jobs was submitted; the single hw7 run on DSADS had been read)
Purpose: replicate the one hardware run across datasets and devices. Seed 0, the hw7 sample sizes (600 training windows, 150 validation
streams, 60 change-free streams, every test stream), 8 shots per basis, windows packed 17 per circuit on the 136 qubits with the lowest
reported readout error of each device. Runs: all nine datasets on ibm_kingston (DSADS is the existing hw7 run) and on ibm_fez, and DSADS on
ibm_marrakesh. At most three datasets per job. Budget cap: 3 resource units in total; each job prints its estimated quantum seconds before
submission and is not sent if the estimate exceeds 60 s. Every submitted job is reported. Analysis per run: event F1 and change-free false
alarms per 1000 windows of the combined rule at 1+1 and 8+8 shots on device outcomes, against ideal sampling of the same windows.
Summary: mean, minimum and maximum of the device-minus-ideal F1 difference over runs, and the number of runs with a non-negative difference.
Descriptive only (no test across runs, because the same datasets recur on several devices). Nothing is tuned on these runs.


---

# Amendment A8 (2026-11-20): online monitoring of quantum registers, and low-shot superiority on classical data. Registered before any A8 code was run on any data
Status: approved by the authors on 2026-11-20 and registered the same day, before any A8 script existed. Part Q uses new data (simulated and
hardware outcomes of quantum registers) and is confirmatory for Q1-Q3 below. Part C uses the nine classical datasets, which are all development
data by now (their A6/A7 results have been read), so C6 is registered with a criterion but is not a test on untouched data.

## Why
- On classical sensor data the signed readout cannot beat its own exact classical emulation (A7: 0.922 vs 0.920), and it ranks behind the spectral
  QAE and the classical AE h=1. Every 8-qubit product-state circuit is exactly classically simulable, so no redesign can change this. A quantum
  readout can only be necessary where the monitored object is itself quantum.
- Mechanism (design check, no evaluation data): a signed readout of a qubit held where its expectation is first-order sensitive responds linearly
  to a coherent error eps, whereas a fidelity-type score (trained QAE, spectral/optimal QAE, fidelity test) responds quadratically. With readout error
  e, the per-shot Kullback-Leibler divergence ratio is about 16 e (1 - e) / eps^2 (e = 1%: about 520 at 1 deg, 130 at 2 deg, 34 at 4 deg, 9 at 8 deg).
  For incoherent errors (dephasing) both respond linearly. As e -> 0 with pure states the ratio vanishes: in the noise-free limit the fidelity test
  is better.
- The same mechanism predicts the classical-data result at one shot (combined 1+1 0.909 vs trained QAE at 1 shot 0.630).
- Prior work (to be cited): Fanizza, Hirche, Calsamiglia, PRL 2023 (QUSUM, optimal collective measurements, theory); Flammia et al.,
  arXiv:2603.26655, 2026 (Hamiltonian changepoint detection with single-qubit measurements and CUSUM, theory, no hardware, no empirical false-alarm
  calibration, no comparison with autoencoder detectors); Proctor et al., Nat. Commun. 2020 (offline spectral drift detection). A8 adds a calibrated,
  hardware-tested online monitor, its head-to-head comparison with fidelity/autoencoder detectors at equal shots, and fault-type and qubit diagnosis.

## Part Q. Online monitoring of quantum registers (main part)

### Monitored object and proposed monitor
Units are 8-qubit registers of IBM Heron processors: the 136 operational qubits with the lowest reported readout error, sorted by that error, form
17 disjoint registers of 8 consecutive qubits in this order (as in the A7 hardware extension). In-control state per qubit: RY(pi/2)|0> (= |+>).
Proposed monitor (method unchanged except for the third basis): per window, n shots in each of the Z, X and Y bases (Y via Sdg then H), signed
features 1 - 2k/n per qubit and basis (24 per register, ordered Z, Y, X), stream baseline = subtraction of the mean of the first B windows of the
stream (warm-up, not monitored), the A6 combined rule (MEWMA r = 0.05, 0.2, 0.8; T2 -> CUSUM k = 0.5; joint kappa; alpha = 1e-3 per window,
sample covariance), mu and Sigma from baseline-centred change-free streams of the training registers, thresholds from change-free streams of the
validation registers. Z and Y respond to amplitude and phase errors with their sign, X to loss of contrast.
Warm-up B in {0, 10, 20, 50} windows is chosen for every detector and budget separately, on FakeKingston Stage S in-control data only (seeds 0-19):
thresholds calibrated as above, then the realised false-alarm rate measured on fresh change-free streams of the training registers (drawn
independently of the streams that fitted mu and Sigma); the B with the smallest |log(rate / alpha)| is kept (a zero count counts as 0.5 alarms;
ties go to the smaller B). The chosen B is then used in every Stage S model and in Stage H. No fault data are used.

### Faults (applied to all 8 qubits of a register; single-qubit faults in simulation only)
- A (amplitude): preparation RY(pi/2 + eps), eps in {2, 4, 8, 16} deg.
- P (phase): RZ(phi) after preparation, phi in {2, 4, 8, 16} deg (frame change on IBM hardware, exact).
- D (decoherence): idle delay between preparation and basis change, set per qubit from the reported T2 so that the expected X contrast falls by
  c in {2, 4, 8, 16} percent, t = -T2 ln(1 - c) (computed from backend properties before any outcome is seen, rounded to 16 dt).
The in-control, A and P circuits share one parameterised circuit (RY(theta), RZ(phi)), so their gate sequences are identical. Circuits are
scheduled as late as possible with no barrier before the measurement, so each qubit is idle in |0> before its preparation and the delay of D acts
in the prepared state only. Dynamical decoupling and twirling are off.

### Streams and protocol
Budgets per window T = 3n shots with n in {1, 4} (T = 3 and 12). Event streams: 1,200 in-control shots (including the warm-up) followed by
3,600 shots of the fault configuration; tolerance = the 3,600 post-change shots (300 windows at n = 4, 1,200 at n = 1), so every budget sees the
same horizon in shots. Change-free streams: 4,800 shots. Registers are split train 6 : validation 6 : test 5, re-drawn for each of 20 seeds.
Metrics as in A6: event F1 (TP = first alarm within the horizon, FP = alarms before the change, FN = no alarm within the horizon), delay in shots
(also with misses counted at the horizon), false alarms per 1,000 monitored windows on change-free streams of the test registers. Cell = seed x
configuration; F1 per cell from the counts pooled over the cell's streams.

### Compared detectors (same shot sequences where they overlap; equal total shots per window)
Per window the simulation draws 1.5n (n = 4) or n (n = 1) Z shots, n Y shots and 3n X shots; every detector uses a prefix of these.
- Proposed: three-basis signed readout + combined rule (n per basis).
- Z+X signed readout + combined rule (the classical-data design), 1.5n per basis (n = 4 only).
- Register fidelity detector (spectral / optimal QAE for the in-control product state, Yuan et al.): all T shots in the X basis, score = share of
  the window's shots whose 8-bit outcome lies outside the k most frequent outcomes of the training registers' in-control X shots (ties: fewer ones
  first, then lexicographic), k in {1, 32}. Two alarm rules for each k: score -> CUSUM (k = 0.5, as for the A7 spectral QAE) and score -> the same
  combined rule (d = 1). Per Yuan et al. no trained QAE can exceed the spectral detector, so the trained QAE is not run on quantum data.
- Per-qubit fidelity: X-only signed readout with all T shots (8 features) + combined rule.
- Periodic batch check: every 50 monitored windows, Hotelling T2 of the batch means of the three-basis features (covariance Sigma / 50), alarm at
  the window that closes the batch, threshold set to the same per-window false-alarm budget.
- BOCPD (m = 20, the A7 setting) on the 24 baseline-centred features, at n = 4 only (its cost grows with the square of the stream length).
- Oracle: CUSUM of the per-window log-likelihood ratio of the proposed monitor's three-basis shots, with the true in-control and fault outcome
  probabilities of every qubit (simulation: tabulated; hardware: pool frequencies), threshold calibrated per configuration on validation streams.
  Upper bound for this measurement scheme, not a competitor.
- Proposed with per-qubit readout-error mitigation (f' = (f - e(1|0)) / (1 - e(1|0) - e(0|1)) per basis, reported assignment errors).
All thresholds are calibrated on change-free streams of the validation registers to alpha = 1e-3 per window; nothing is tuned on fault data.

### Stage S (simulation, before any hardware job)
Per-qubit outcome probabilities of every configuration and basis are tabulated with the Aer density-matrix simulator and the noise models of
FakeKingston and FakeFez (qiskit-ibm-runtime 0.52.1 snapshots) on each backend's own 136 selected qubits: the transpiled register circuits of the
hardware stage, gate errors of the noise model, thermal relaxation during the delays from the reported T1 and T2, and the reported asymmetric
readout errors applied analytically (as in A6). An ideal model (no noise) is run as well. Product state and local noise, so qubits are sampled
independently. Per seed and test register: 20 event streams per configuration with the fault on all 8 qubits, 20 with the fault on one random
qubit (diagnosis), 20 change-free streams; 20 change-free streams per validation register and per training register; fresh shots everywhere.

### Stage H (hardware, after Stage S; run whatever the Stage S outcome, unless the pilot shows that the circuits cannot run as specified)
All 17 registers are measured in parallel (one shot gives one outcome per register). Shot pools per register on ibm_kingston: in-control Z 14,400,
Y 14,400, X 43,200; each of the 12 fault configurations Z 4,800, Y 4,800, X 14,400 (4 event streams per register and configuration, so 20 per
seed over the 5 test registers). Shots are taken in 12 rounds, each holding an equal slice of every configuration in a fixed interleaved order;
rounds are grouped into jobs, so every configuration spans the same period. ibm_fez (replicate): the same in-control pools and A, P, D at the middle
sizes (4 deg, 4 deg, 4%). Pilot first: one job with 500 shots per basis of the in-control, A16, P16 and D16 circuits (not used in the evaluation),
to check the circuits and to measure quantum seconds per shot. Budget cap: 3.5 resource units for A8 in total (of the 8.3 left); each job prints
its estimated quantum seconds (pilot rate) and is not sent if the estimate exceeds 60 s; if the total would exceed the cap, the fault pools are
reduced (fewer event streams per register), never the sizes or the horizon. Every job id is printed and logged; usage is printed after collection.
Streams are cut from the pools: per seed every pool of a register is permuted and cut in order; in-control shots may be reused across streams of the
same register (each stream draws without replacement). The Z+X monitor needs 1.5 times the Z shots, so on hardware its fault Z shots are re-permuted
when a register's pool is exhausted (reuse across its streams). Each role uses only its own registers' shots. Because the pools are fixed, the 20 hardware
seeds re-split and re-cut the same outcomes, and the hardware intervals are conditional on the pools.
Exploratory: in-control pools of Z 4,800, Y 4,800, X 14,400 re-measured on ibm_kingston at least 2 h after the last main job; change-free false
alarms with the thresholds of the main run (drift over time).

### Hypotheses (paired over cells; bootstrap 5,000; margin 0.02). Tested in Stage S under FakeKingston and under FakeFez, and in Stage H on ibm_kingston
- Q1 (superiority, coherent faults): the proposed monitor has higher event F1 than every register fidelity detector (k = 1 and k = 32, each with
  the CUSUM rule and with the combined rule), pooled over A and P at all four sizes (160 cells), at n = 4 and at n = 1 separately: lower 95% bound
  of the mean difference > 0. Reported per competitor; supported at a budget if it holds against all four.
- Q2 (phase): the three-basis monitor has higher F1 than the Z+X monitor on P faults at n = 4 (80 cells): lower bound > 0.
- Q3 (mitigation, equivalence): the mean F1 difference (mitigated minus raw) over all 12 configurations and both budgets lies within (-0.02, +0.02)
  (95% interval). Not an identity, because registers differ in their qubits.
Reported without criterion: D faults; the ideal model; per-qubit fidelity; the periodic batch check (F1 and delay); BOCPD; oracle gap; measured
shots-to-detection ratio (median delay of the fidelity detector k = 1 over that of the proposed monitor, per configuration where both detect at least
half the streams) against 16 e (1 - e) / eps^2; diagnosis accuracy at the first alarm after the change (fault type = basis with the largest share of
the alarm statistic, contributions w_i (P w)_i of the MEWMA member with the largest ratio to its threshold; Z -> A, Y -> P, X -> D, chance 1/3;
qubit = largest per-qubit share, chance 1/8, single-qubit faults in simulation); single-qubit fault F1; ibm_fez replicate; false-alarm transfer
across registers and across time.

### Expectations stated in advance
Under FakeKingston and FakeFez, Q1 holds at n = 4, with the gain concentrated at 4 to 8 deg (at 2 deg neither detector is expected to detect
reliably within the horizon, at 16 deg both detect nearly every stream); at n = 1 the gain is expected to be small and Q1 may fail there, because
the slowest MEWMA member then integrates only about 40 shots per basis. Q2 and Q3 hold. On D faults the fidelity detectors are expected to be better
at 2 to 8%, because they spend all shots on X. In the ideal model the fidelity detectors are expected to be better at every size (the in-control X
outcome is then deterministic, so one unexpected outcome reveals the fault). The batch check is expected to detect small persistent faults more
often than the proposed monitor (it spends the false-alarm budget on few large looks) and to be slower on large faults. Hardware may add effects
absent from the noise model (crosstalk between registers, readout drift); these are reported as found.

## Part C. Classical sensor data (nine datasets, development data; seeds 0-19; B = 10; same angles, splits and calibration as A6)
- C6 (superiority at an equal low budget): combined rule at 1+1 shots (the A6 closed6 result of the same unit) against the spectral QAE (top 32,
  as in base7) read with 2 shots and the trained QAE L=1 (A6 parameters) read with 2 shots (binomial sampling of the exact probabilities): lower
  95% bound of the paired F1 difference > 0, pooled over the nine datasets (seed x regime cells), reported per dataset; Wilcoxon over datasets.
- Fairness additions (reported without criterion): LSTM autoencoder grid (16, 32, 64 units x context 8, 16), chosen by validation loss, nine
  datasets; QAE grid extended to L = 3 (learning rates 0.01, 0.03, 0.1, same trainer and seeds as qaetune7), chosen by validation loss among
  L in {1, 2, 3}, on the four A6 datasets of qaetune7 (cost); NEWMA (Keriven et al. 2020; 64 random Fourier features of the angles, kernel width =
  median distance of training windows, forgetting factors 0.05 and 0.2, statistic = squared distance of the two averages, reset after an alarm),
  nine datasets; alpha sweep {2.5e-4, 5e-4, 1e-3, 2e-3, 4e-3} for the combined rule at 1+1 and 8+8, the spectral QAE, AE h=1 and BOCPD m=20 on
  all nine datasets, with event F1 compared at a realised false-alarm rate of 1 per 1,000 windows on change-free test streams (linear interpolation
  on the sweep).

## Changes from the draft approved on 2026-11-20 (made before registration; none uses any data)
1. The register fidelity detectors also get the combined rule, so that the comparison differs in the measurement only.
2. The draft's Q3 (superiority over the periodic batch check) is withdrawn as a hypothesis and the comparison is reported without criterion: at a
   matched per-window budget a batch test is expected to detect small persistent faults more often within the horizon, at the cost of delay.
3. The draft's Q4 (identical alarms under mitigation) is restated as equivalence (now Q3), because the per-qubit affine map differs between
   registers, so alarms are not exactly invariant.
4. Warm-up selection, BOCPD at n = 4 only, hardware pools, rounds and pilot, and the expectations for the ideal model are made explicit.
5. Part C: the QAE L = 3 grid is limited to the four A6 datasets of qaetune7.

## Not changed
Every A1-A7 outcome stays as recorded. The classical-data claims remain: no accuracy advantage over the classical emulation; the spectral QAE and
AE h=1 are stronger at 16 shots and above.
Scripts: src/qmon8.py, run_a8.py (tasks tab8, bsel8, qsim8, cls8), hw8.py, scripts/aggregate_a8_sections.py; results in results/a8.

## A8 implementation notes (2026-11-20, written after registration and before any A8 run on any data, simulated or measured)
1. Scored span. Every detector is scored on the same windows, from window 50 of each stream (the largest warm-up candidate) on. A detector with
   warm-up B < 50 runs from window B, its alarms before window 50 are not counted, and its calibration counts alarms from window 50 on. Without
   this, detectors with different B would have different numbers of in-control windows in which a false alarm can occur, which biases F1.
2. The combined rule's member thresholds and kappa are calibrated exactly as in A6 (each member alone, then the joint kappa), on the scored span.
3. Ideal model: the in-control X features and the register fidelity score have zero variance there, and the pseudo-inverse drops these directions
   (as in every earlier amendment), so the combined rule on the fidelity score cannot alarm in the ideal model. Reported as found.
4. Hardware stream counts per register: 9 change-free streams for training, validation and test registers (the in-control pools hold 9 x 4,800
   shots), 4 event streams per configuration.
5. Oracle: CUSUM with reference value 0 of the per-window log-likelihood ratio (probabilities clipped to [1e-4, 1 - 1e-4]).
6. LSTM-AE grid: contexts that reach before the stream start are padded with the first window (context 16 > warm-up 10).
7. Code: src/qmon8.py and run_a8.py as of this note; random seeds are fixed in the code (register split: default_rng([seed, 8080])).


# Amendment A9 (post hoc, 2026-11-21): register basis CUSUM for the quantum-register monitor
Approved by the author on 2026-11-21 and registered (SHA-256 in results/a8/plan_sha256_at_registration.txt) before any A8 main hardware
job was submitted and before the new detector was run on any registered seed (0-19) or on any hardware outcome.

## Status: post hoc
A9 was written after reading the complete A8 Stage S results (FakeKingston, FakeFez and ideal model, seeds 0-19), after development runs
on separate seeds, and after the A8 pilot job on ibm_kingston (job dc09uv6q4uuc73a29sh0, 4 s, 0.057 RU; not used in any evaluation). It is
therefore post hoc. Its tests are confirmatory only on data the new detector has never touched: the registered simulation seeds 0-19 of both
noise models (the new detector has not been run on them) and every A8 main, replicate and rerun hardware outcome (none collected at
registration). All A8 hypotheses and outcomes stay as registered and are reported in full.

## Why
- A8 Stage S outcome (as registered): Q1 not supported under FakeKingston at n = 4 or n = 1, nor under FakeFez at n = 4; supported under
  FakeFez at n = 1. At n = 4 the register-fidelity detector k = 1 with CUSUM beat the proposed monitor by 0.160 F1 (FakeKingston) and 0.121
  (FakeFez). Q2 not supported in either noise model. Q3 not supported (mitigation lowers F1 by 0.042 and 0.020).
- The information is in the measurement, not in the fidelity score: the LLR oracle of the same three-basis shots detects every 8 deg
  amplitude or phase fault with a median delay of 132 shots (FakeKingston), while the combined rule detects about a quarter of them.
- Two causes, both in the alarm statistic and not in the readout. (1) The combined rule is an omnibus test in 24 directions; a
  register-wide coherent error moves all 8 qubits of one basis in the same direction, so most of the 24 degrees of freedom carry only noise.
  (2) Centring on the first B = 10 windows adds a persistent offset per stream with covariance Sigma / B, larger than the stationary
  covariance of the slow MEWMA member (Sigma / 39), so the calibrated thresholds must absorb it.
- The matched statistic for a register-wide coherent error is the register mean of each basis. Like the fidelity score it is one number
  per window and basis, so the comparison with the fidelity detector becomes like for like (one directional statistic each).

## Development (disclosed; not evidence)
FakeKingston only, development seeds 1000-1007 (never the registered seeds 0-19; FakeFez and hardware not used; scripts scratch_dev9.py and
scratch_dev9b.py on the HPC). Tried: CUSUM and the combined rule on the three register means, warm-ups 0, 10, 20, 50; every fidelity detector
also at warm-up 50. Seeds 1002-1007, mean F1 over the eight A and P configurations: n = 4: register-mean CUSUM (B = 50) 0.756; best fidelity
detector (k = 1, CUSUM, B = 50) 0.607; proposed A8 rule 0.429. n = 1: 0.635 vs 0.609 vs 0.494. The gain is at 4 and 8 deg; at 16 deg both
detect every stream; at n = 1 and 16 deg the fidelity detector is slightly better. Fidelity detectors stay better on D faults at 2 percent and
on single-qubit faults.

## New detector: register basis CUSUM (RBC)
Same shots as the A8 proposed monitor (n per basis per window). Per window and basis b in (Z, Y, X): register mean of the signed readout,
m_b = (1/8) sum_i (1 - 2 k_ib / n). Warm-up B = 50 windows, fixed (not selected): every detector is scored from window 50 on, so B = 50
costs no scored window and gives the smallest centring error among the A8 candidates. Each m_b is standardised with the mean and standard
deviation of the scored windows of the validation registers' change-free streams (as for the fidelity CUSUM). Six one-sided CUSUMs (each
basis, both signs) with reference value k = 0.5 (as for the fidelity CUSUM), one common threshold h, set by bisection so that the union
alarm rate on the validation registers' change-free streams is alpha = 1e-3 per scored window; all six are reset after an alarm.
Diagnosis: fault type = basis of the CUSUM with the largest value at the first alarm after the change (Z -> A, Y -> P, X -> D).
Two-basis version RBC-ZX (n = 4 only): register means of Z and X with 1.5 n shots each (the A8 Z+X shots), four CUSUMs, same rules.

## Competitors
All A8 detectors with their A8 warm-ups, unchanged. In addition every register-fidelity detector (k = 1 and 32, CUSUM and combined rule)
at warm-up 50. For R1 each fidelity detector enters in the version (A8 warm-up or 50) with the higher mean F1 over the A and P cells of the
data being tested, so the choice can only favour the competitor.

## Data
Exactly the A8 data: Stage S streams of FakeKingston and FakeFez, seeds 0-19, regenerated with the A8 random seeds (the A8 detectors
reproduce their A8 numbers); Stage H pools of the A8 main run on ibm_kingston (primary), the ibm_fez replicate and the drift rerun. No new
hardware job; the A8 hardware plan, budget cap and order are unchanged.

## Hypotheses (paired over seed x configuration cells; bootstrap 5,000; tested separately on ibm_kingston, FakeKingston and FakeFez)
- R1 (superiority on coherent faults): RBC has higher event F1 than each of the four register-fidelity detectors, pooled over A and P at
  all four sizes (160 cells), at n = 4 and at n = 1 separately: lower 95% bound of the mean difference > 0, against all four.
  Primary test: ibm_kingston, n = 4.
- R2 (the third basis is needed for phase errors): RBC has higher F1 than RBC-ZX on P faults at n = 4 (80 cells): lower bound > 0.
- R3 (diagnosis): fault-type accuracy of RBC at the first alarm after the change, A and P faults at n = 4: lower 95% bound > 1/3 (chance).

Reported without criterion: D faults (on ibm_kingston the pilot showed that the idle delay also adds a coherent phase: D16 X 0.343 and
Y 0.578 instead of the designed X of about 0.09; seen before this amendment, so D-fault diagnosis is not tested); single-qubit faults
(simulation); the ideal model; delays in shots and the shots-to-detection ratio against 16 e (1 - e) / eps^2; false alarms on change-free
test streams; the ibm_fez replicate; drift over time (rerun).

## Expectations stated in advance
R1 holds at n = 4 in both noise models and on ibm_kingston, with the gain at 4 and 8 deg. At n = 1 the gain is small and R1 may fail
there. R2 and R3 hold. The fidelity detectors stay better on D faults at 2 percent and on single-qubit faults (RBC averages over 8 qubits).

## Not changed
Every A1-A8 outcome stays as recorded; A8 Q1-Q3 are still tested on hardware and reported, including the Stage S failures above.
Code: src/qmon8.py gains the detectors rbc, rbc_zx and the warm-up-50 fidelity variants; run_a8.py gains tasks qsim9 and qhw9 (files
qsim9_*, qhw9_*); scripts/analyse_a9.py. The A8 files are not overwritten.

## A9 implementation notes (2026-11-21, written after the A9 registration and before any A9 run on a registered seed or on hardware data)
1. Code: src/qmon8.py (BasisCusum, regmean, DETS9, det_list9, base_det; event_stats takes the basis index of RBC), run_a8.py (tasks qsim9 and
   qhw9, Bmap9) and scripts/analyse_a9.py as of this note. Tested on the local machine before deployment (institute HPC manual, rule 5), on
   development seeds 1010-1011 with 4 streams per register: the A8 fidelity CUSUM gave identical statistics with and without the A9 detectors
   in every seed-budget unit, and the hardware path ran on synthetic pools.
2. Streams: qsim9 and qhw9 use the A8 random seeds and the A8 order of stream generation (single-qubit streams included), so the streams are
   the A8 streams; the oracle is not recomputed. The A8 fidelity CUSUM k = 1 (A8 warm-up) is rerun in every unit and must reproduce its A8
   statistics exactly; the number of reproduced units is reported, and a unit that does not reproduce is reported and investigated.
3. R1 version choice: per budget and per data set (noise model or hardware pool), by the mean F1 over the A and P cells; ties go to the A8
   version.
4. R3: accuracy per cell = correctly typed / diagnosed detections, over the cells with at least one diagnosed detection (their number is
   reported); bootstrap over these cells. Ties between CUSUMs at an alarm go to the first in the order +Z, +Y, +X, -Z, -Y, -X.
5. RBC-ZX has no Y basis, so its P-fault diagnosis is always wrong; reported, not tested.
6. Computing: every HPC run goes through the PBS scheduler (scripts/a8_retry.pbs for qsim9 and qhw9, scripts/hw8_run.pbs for the hardware
   jobs, which is not rerunnable and never resubmits a part whose job file exists), one 8-core job at a time.

## A8 implementation note 8 (2026-11-21, before any main hardware job was sent)
qiskit-ibm-runtime 0.52.1 accepts only one shot count per job, and the first main job (400 shots per binding for Z and Y, 1,200 for X) was
refused by the runtime before submission (nothing was sent and no quantum time was used; PBS job 44366). From now on the X shots of each
configuration and round are taken as three bindings of 400 shots of the same circuit, in the order all configurations, then all again, then all
again (hw8.plan_pubs), instead of one binding of 1,200 shots. Circuits, shot totals, pool sizes, rounds and the budget rule are unchanged.
Tested on the local machine with stand-in objects (pub plan, one shot count per job, pool sizes, bit extraction; qiskit itself cannot run on
the local machine because its application-control policy blocks the compiled libraries), and every hardware PBS job first runs the simulator
check of its run (hw8.py sim) and submits nothing if that check fails.

## A8 implementation note 9 (2026-11-21, before the in-control rerun job ran)
Drift check (exploratory, reported without criterion): task drift8 in run_a8.py, summarised by scripts/analyse_a9.py. Every detector of qhw8
(BOCPD excluded for cost) and of qhw9 is fitted and calibrated on the main-run pools of ibm_kingston with the same random draws as qhw8/qhw9,
so its thresholds are the main-run thresholds (checked on the local machine with synthetic pools: identical validation rates and kappas). Its
false alarms per 1,000 windows are counted on 9 change-free streams per test register cut from the rerun pools (in-control shots measured at
least 2 h after the last main job; own random draws), and compared with the change-free test streams of the main run. Because every stream is
centred on its own warm-up, a drift that is constant within a stream is removed by design; the check measures changes of the in-control
variability and of the stability within a stream between the two measurement times.

## A8 and A9 outcomes (2026-11-22; results/a8/a8_report.json, a9_report.json, a8c_report.json, produced by scripts/analyse_a8.py,
## analyse_a9.py and analyse_a8c.py; paper numbers by scripts/aggregate_a8_sections.py)
Mean paired F1 difference [bootstrap 95% interval]; for Q1 and R1 the competitor with the smallest difference is shown.
- A8 Stage S. FakeKingston: Q1 n=4 NOT SUPPORTED (rf1_cusum -0.160 [-0.194, -0.127]); Q1 n=1 NOT SUPPORTED (rf1_comb -0.006 [-0.017, +0.005]);
  Q2 -0.0037 [-0.0136, +0.0061] NOT SUPPORTED; Q3 -0.0415 [-0.0458, -0.0374] NOT SUPPORTED. FakeFez: Q1 n=4 NOT SUPPORTED (rf1_cusum -0.121
  [-0.153, -0.092]); Q1 n=1 SUPPORTED (smallest rf32_cusum +0.036 [+0.009, +0.063]); Q2 +0.0092 [-0.0002, +0.0183] NOT SUPPORTED; Q3 -0.0204
  [-0.0228, -0.0181] NOT SUPPORTED. Ideal model (no criterion): fidelity CUSUM k = 1 better at both budgets, as expected.
- A8 Stage H. ibm_kingston: Q1 n=4 NOT SUPPORTED (rf1_cusum -0.084 [-0.115, -0.052]); Q1 n=1 SUPPORTED (smallest rf1_comb +0.033 [+0.012,
  +0.053]); Q2 -0.0128 [-0.0311, +0.0051] NOT SUPPORTED; Q3 -0.0160 [-0.0203, -0.0115] NOT SUPPORTED. ibm_fez (middle sizes): Q1 n=4 NOT
  SUPPORTED (rf1_cusum -0.046 [-0.095, +0.003]); Q1 n=1 NOT SUPPORTED (rf1_comb -0.004 [-0.036, +0.028]); Q2 and Q3 NOT SUPPORTED.
- A9 (register basis CUSUM; rf1_cusum reproduced its A8 statistics in 40/40 seed-budget units of every data set).
  ibm_kingston (primary): R1 n=4 SUPPORTED (smallest rf1_cusum at warm-up 50, +0.165 [+0.136, +0.194]); R1 n=1 SUPPORTED (smallest rf1_comb
  at warm-up 50, +0.048 [+0.030, +0.065]); R2 +0.177 [+0.140, +0.216] SUPPORTED; R3 0.724 [0.687, 0.759] over 160 cells SUPPORTED.
  ibm_fez: R1 n=4 +0.388 [+0.328, +0.444] and n=1 +0.109 [+0.069, +0.148] SUPPORTED; R2 +0.383 [+0.303, +0.460]; R3 0.779 [0.729, 0.826].
  FakeKingston: R1 n=4 +0.139 [+0.115, +0.164], n=1 +0.028 [+0.015, +0.042] SUPPORTED; R2 +0.226 [+0.182, +0.273]; R3 0.705 [0.670, 0.737].
  FakeFez: R1 n=4 +0.082 [+0.063, +0.102] SUPPORTED, n=1 +0.008 [-0.001, +0.018] NOT SUPPORTED; R2 +0.116 [+0.087, +0.147]; R3 0.566
  [0.532, 0.597]. The expectations stated in advance held, including the possible failure at n = 1.
- Part C, C6: against the spectral QAE read with 2 shots -0.012 [-0.018, -0.007] NOT SUPPORTED (positive on 3 of 9 datasets, Wilcoxon
  p = 0.203); against the trained QAE L=1 read with 2 shots +0.164 [+0.154, +0.174] SUPPORTED (9 of 9, Wilcoxon p = 0.0039).
- Reported without criterion: delay faults detected by every detector on hardware (the idle period adds a coherent phase, seen first in the
  pilot); single-qubit faults favour the fidelity CUSUM and the per-qubit combined rule; drift check on ibm_kingston, register basis CUSUM
  1.05 -> 1.00 (n = 4) and 1.05 -> 0.88 (n = 1) false alarms per 1,000 windows, no detector rose by more than 0.05.
- Device time: pilot 4 s, main run 108 s (3 jobs), ibm_fez replicate 42 s (2 jobs), rerun 9 s; total 163 s, 2.645 resource units, below the
  cap of 3.5. Job ids, usage and calibration dates in results/a8/hw8_jobs.log and results/a8/hw8_job_*.json.
- Deviations: A8 implementation note 8 (X shots as three bindings of 400 shots because the runtime accepts one shot count per job) and note 9
  (drift check), both registered before the jobs they concern. All computations ran through PBS.

## Amendment A10 (registered 2026-11-22, before any A10 computation on registered seeds, hardware pools or new hardware data)

### Status: post hoc
A10 is written after reading every A8 and A9 outcome (simulation and hardware) and after a self-review of the manuscript that anticipated three
reviewer objections. (1) The register-fidelity detectors respond to a coherent error only to second order, so beating them does not show that the
proposed rule beats an established drift test applied to the same signed shots. (2) The choice of a CUSUM over standard charts on the same
statistic is not shown. (3) The faults are injected, and the calibration was checked only about 2.5 h after the main run. Part 1 runs new
detectors on the A8/A9 streams (simulation seeds 0-19 of FakeKingston and FakeFez, hardware pools of ibm_kingston and ibm_fez); none of these
detectors has been run on any of these data. Part 2 collects new in-control data on hardware. Every A1-A9 hypothesis and outcome stays as
recorded. Every setting below is fixed here and none is chosen from data; local runs on development seed 1000 and on synthetic pools only check
the code.

### Part 1. Established drift test and chart alternatives (no new hardware job)
Spectral drift detector (SDD), the test of Proctor et al. (Nat. Commun. 2020; the drift module of pyGSTi) run online. At window t it takes the
last W windows (t-W+1 to t) of C time series, removes each series' mean, applies the orthonormal type-II DCT and squares the coefficients of the
W-1 non-zero frequencies. The two tests of Proctor et al. are combined with weight 1/2: the largest power of any series at any frequency against
the chi-squared(1) threshold at local level (alpha0/2)/((W-1)C), and the largest power of the spectrum averaged over the C series against the
chi-squared(C)/C threshold at local level (alpha0/2)/(W-1), with alpha0 = 0.05. The statistic is the larger of the two ratios power/threshold, so
an alarm threshold h = 1 is the published test at level 0.05. Here h is set by bisection so that the alarm rate on the validation registers'
change-free streams is alpha = 1e-3 per scored window, as for every other detector. After an alarm the detector waits W windows, so its next
window holds only data after the alarm (the analogue of resetting a CUSUM). Two input versions:
- SDD-Q (the published form): C = 24 series, the fraction of outcome 1 per window of each qubit and basis (n shots), each normalised as in
  Proctor et al. by its window mean xbar: power = coefficient^2 n / (xbar (1 - xbar)); a series constant over the window gets power 1 at every
  non-zero frequency (their convention).
- SDD-R: C = 3 series, the register means of the signed readout per basis (the RBC statistic) standardised with the validation standard
  deviation, which gives the spectral test the register averaging of RBC.
Window lengths W in {16, 32, 50} windows, all available from the first scored window (50). Fault-type diagnosis: the basis whose series carry
the largest mean power over the non-zero frequencies at the first alarm after the change.
Chart alternatives on the RBC statistic (same register means, warm-up 50, standardisation, one common threshold set to alpha, reset after an
alarm): RBC-EWMA (per basis e_t = 0.8 e_{t-1} + 0.2 z_t, alarm when any |e_t| exceeds h) and RBC-Shewhart (alarm when any |z_t| exceeds h).
Data and random draws: exactly the qsim9 and qhw9 streams (same seeds and order of generation). RBC is run again and must reproduce its qsim9 and
qhw9 statistics in every unit (reproduction check).

Hypothesis R4 (superiority over the established drift test; paired over seed x configuration cells; bootstrap 5,000): RBC has higher event F1
than SDD on A and P faults, at n = 4 and at n = 1 separately, pooled over every A and P configuration measured (160 cells in simulation and on
ibm_kingston, 40 on ibm_fez): lower 95% bound of the mean difference > 0. SDD enters in the version (SDD-Q or SDD-R, W in {16, 32, 50}) with
the highest mean F1 over the A and P cells of the data being tested, so the choice can only favour SDD. Tested on ibm_kingston (primary test,
n = 4), ibm_fez, FakeKingston and FakeFez.
Reported without criterion: every SDD version on A, P and D faults and on single-qubit faults (simulation), SDD diagnosis accuracy, and
RBC-EWMA and RBC-Shewhart against RBC (paired differences with bootstrap intervals).

### Part 2. Stability over days on hardware (new jobs)
Jobs: the A8 rerun specification (in-control circuits only, 12 rounds, 400 shots per binding, X as three bindings, 24,000 shots, about 9 quantum
seconds per job) with the fixed A8 layouts, on ibm_kingston and on ibm_fez, once per day on three days: day1 on 2026-11-22 (as soon as the
simulator check passes, more than 30 h after the main run), day2 and day3 each at least 20 h after the previous session (planned 2026-11-23 and
2026-11-24, about 16:00 UTC). Each session is sent by a deferred PBS job (scripts/hw8_run.pbs with qsub -a). A job is not sent if a qubit of the
fixed layout is not operational (the session is then reported as lost). Cap for A10: 90 quantum seconds (1.5 resource units); a job whose
estimate would exceed it is not sent. Nothing else is sent to hardware.
D1 (calibration holds over days; registered criterion): every detector keeps the thresholds of the main run (fitted and calibrated with the qhw8,
qhw9 and Part 1 draws); false alarms per scored window are counted on 9 change-free streams per test register cut from each session's pool (own
draws). For RBC, pooled over the collected sessions of a backend and seeds 0-19, with a bootstrap over seed x session units (5,000): upper 95%
bound of the false-alarm rate <= 2e-3 (twice the design rate), at n = 4 and at n = 1, on each backend separately. The earlier rerun of
ibm_kingston (already analysed) is reported alongside and not pooled. If no session of a backend is collected, D1 is not tested there.
D2 (recalibration between sessions; reported without criterion): streams of 1,200 in-control shots of the main run followed by 3,600 in-control
shots of a later session (same register; 4 per test register and seed), every detector with its main-run thresholds; the share of streams with
an alarm in the 300 (n = 4) or 1,200 (n = 1) windows after the switch, and the shift of each basis register mean between the main run and each
session (pool difference with its standard error). Interpretation fixed now: when the shifts are within about two standard errors, the switch
is not a change of the monitored state and alarms count as false alarms; larger shifts are real changes of the device, which an alarm then
reports. In deployment the warm-up would be restarted after each published device calibration.

### Expectations stated in advance
R4 holds at n = 4 and n = 1 on all four data sets: the spectral test spends its false-alarm budget over W - 1 frequencies and, in the published
form, over 24 series of which a register-wide error moves only 8, while a step change is the case for which the CUSUM is optimal. SDD-R is the
stronger SDD version. RBC-EWMA is close to RBC, and RBC-Shewhart is clearly weaker at 2 to 8 deg. D1 holds on both backends. In D2 the
register-mean shifts are small (below about 0.02) and the alarm shares stay near the false-alarm level, unless a register's readout error
changed markedly.

### Code
src/qmon8.py: classes SpectralDrift and BasisChart, detectors sddq16, sddq32, sddq50, sddr16, sddr32, sddr50, rbc_ewma and rbc_shew;
run_a8.py: tasks qsim10 and qhw10 (files qsim10_*, qhw10_*) and drift10 (files drift10_<backend>_<session>_seed*); hw8.py: runs day1, day2 and
day3 (pools_<backend>_day1 to _day3) with their own cap; scripts/analyse_a10.py (results/a8/a10_report.json). The A8 and A9 files are not
overwritten.

## A10 implementation notes (2026-11-22, after the A10 registration and before any A10 run on a registered seed, a hardware pool or a session)
1. Code checks on the local machine (development seed 1000 and synthetic pools only): the chi-squared quantiles of src/qmon8.py (closed form,
   numpy only) equal the tabulated values (3.8415, 36.4150, 7.8147 at 0.05 for 1, 24 and 3 degrees of freedom); the DCT matrix is orthonormal;
   the sliding spectral statistic equals a direct per-window computation (largest relative difference 5e-7, float32) with the same diagnosed
   basis; drift10 on synthetic pools reproduces the qhw10 thresholds exactly (identical validation rates for every detector) and skips sessions
   without pools; a day session is 36 pubs of 400 shots (24,000 shots, estimated 10.6 quantum seconds, the rerun job used 9 s).
2. Chance reference (reported without criterion; R4 and every registered test are unchanged). The development check showed that under the
   registered event protocol, whose tolerance is the whole fault segment (300 windows at n = 4 and 1,200 at n = 1), a detector that alarms
   independently of the change already detects with probability 1 - (1 - r)^T_f at false-alarm rate r per window (0.26 at n = 4 and 0.70 at
   n = 1 for r = 1e-3), and the F1 of SDD-Q on seed 1000 did not rise with the fault size. scripts/analyse_a10.py therefore also reports, for
   every detector, budget and data set, the chance F1 of a detector that alarms at its realised false-alarm rate on the change-free test streams
   independently of the change (TP share P = 1 - (1 - r)^T_f, false alarms r times the scored in-control windows per stream,
   F1 = 2P / (2P + (1 - P) + r (T_ic - 50))), and the mean F1 above that chance level over the A and P cells. The median detection delay in
   shots is reported with every F1, as before.
3. D1 bootstrap: units are seed x session pairs; each replicate pools the false alarms and scored windows of the resampled units.
   Change-free session streams use the random keys (seed, n, 8500 + session index); D2 streams continue the main-run draws (seed, n, 8300).
4. Correction of note 2 (2026-11-22, before any A10 result was read). The chance formula of note 2 assumes that false alarms are spread evenly
   over the streams. Centring on a warm-up gives each stream its own offset, so the alarms cluster in some streams and the formula overstates the
   chance level (in the A9 results already reported, RBC detected 2 deg faults at n = 1 in 0.40 of the streams, against 0.80 from the formula).
   The chance level is therefore measured. qsim10 and qhw10 also evaluate every detector on a null configuration 'IC' (event streams whose
   post-switch segment is in control as well, drawn after all fault configurations, so every other draw is unchanged), and the four
   register-fidelity detectors run again with their A8 warm-up and with warm-up 50 on the same draws, so that every detector of the R1 and R4
   comparisons has a null record. Their fault records must reproduce the A8 and A9 records (reproduction check, checked locally on development
   seed 1000: identical records with and without the null configuration). The chance F1 is the F1 of the null configuration, the null alarm
   share is its share of streams with an alarm after the switch, and the F1 above chance is the mean F1 over the A and P cells minus the chance
   F1. R4 and every registered test are unchanged. The first qsim10/qhw10 job (PBS 44579, started with the code of note 1) was stopped after
   about 30 minutes; its 7 files were set aside unread in results/a8/discarded_a10_partial and are not used.
5. Erratum to note 4: PBS job 44579 ran for 2 min 52 s (15:48 to 15:51 UTC), not about 30 minutes. The replacement job is PBS 44581.
6. Session timing (2026-11-23, before any A10 hardware job and before any A10 result was read). Hardware approval came on 2026-11-23, so day1 is sent on 2026-11-23 at about 14:05 UTC instead of 2026-11-22, and day2 and day3 are deferred to 2026-11-24 and 2026-11-25 at 16:00 UTC (each at least 20 h after the previous session, as registered). Nothing else changes.
7. Exploratory follow-up of Part 2 (2026-11-23, post hoc: written after the D1 and D2 summaries of session day1 had been read, before days 2
   and 3 were measured; it adds analyses and changes nothing registered). On ibm_fez, D1 on day1 alone gave 4.48 false alarms per 1,000 windows
   for RBC at n = 4 (main run 1.41), and the session pool showed two qubits of the fixed layout whose in-control outcome-1 probability in the X
   basis changed strongly between the main run and day1 (layout index 90, physical qubit 103, from 0.009 to 0.508, and layout index 129,
   physical qubit 51, from 0.039 to 0.211), in registers 11 and 16. On ibm_kingston no qubit changed by more than 0.03 and RBC gave 0.67.
   The following are added and reported as exploratory, next to the registered D1 and D2 outcomes, after all three sessions:
   (a) false alarms per register: drift10r repeats drift10 for RBC, the four fidelity detectors at warm-up 50 and SDD-R W = 16 with the same
       draws and records the false alarms of the change-free session streams and the alarms after the switch of the D2 streams per register;
   (b) changed registers, by a rule fixed now: a register is changed in a session if any of its qubits has an in-control outcome-1 probability
       in any basis that differs from the main run by more than 0.1 (pool frequencies); D1 is recomputed without the changed registers, and the
       D2 alarm shares are reported separately for changed and unchanged registers;
   (c) the calibration data that IBM published for the qubits of the fixed layouts at the time of each session (T1, T2, readout error and
       qubit frequency where available, from backend.properties at the submission time; no quantum time), written by hw8.py props.
   The registered D1 and D2 outcomes are reported as registered, whatever (a) to (c) show.
8. Session timing (2026-11-23, before day2): day2 is moved from 16:00 to 19:00 UTC on 2026-11-24 so that it does not overlap with other jobs of the same cluster account (per-user core cap of the cluster). It stays more than 20 h after day1 and before day3 (16:00 UTC on 2026-11-25). Nothing else changes.
9. Descriptive additions to note 7 (2026-11-26, post hoc: written after all A10 results, including the pooled note-7 breakdown over the three
   sessions, had been read; nothing registered and no rule of note 7 changes). The pooled switch-alarm share on changed registers of ibm_fez
   (0.831 for RBC at n = 4) mixes sessions with very different changes, so scripts/analyse_a10.py also reports the note-7(b) shares per session
   (nat_by_session) and, for each changed qubit, the basis with the largest change (max_basis). scripts/aggregate_a8_sections.py adds macros for
   the changed registers per session, the RBC false alarms per register and per session and register (as in fig_q_natural), the unchanged
   registers whose mean session false-alarm rate exceeds 2 per 1,000, and the largest change and its basis per changed qubit; fig_q_days now
   uses its own scale per processor so that no value is cut off (the ibm_fez day1 value 4.48 lay outside the old fixed scale of 2.6). Checked
   locally on the mirrored result files: the new explore() reproduces every pooled value of the HPC report, and the per-session shares add up to
   the pooled shares.

## A10 outcomes (2026-11-26; results/a8/a10_report.json from scripts/analyse_a10.py, PBS 44840 and 45482; paper numbers by
## scripts/aggregate_a8_sections.py, PBS 45483)
Reproduction check: RBC reproduced in 40/40 seed-budget units and the reference detectors in 320/320 records on every data set.
R4 (RBC minus the best SDD version, mean paired F1 over A and P cells, bootstrap 95% interval):
  n = 4: ibm_kingston +0.262 [+0.223, +0.301], ibm_fez +0.223 [+0.177, +0.270], FakeKingston +0.287 [+0.255, +0.319],
         FakeFez +0.219 [+0.186, +0.255]: SUPPORTED on all four.
  n = 1: ibm_kingston -0.001 [-0.031, +0.028], ibm_fez -0.166 [-0.206, -0.125], FakeKingston -0.065 [-0.096, -0.034],
         FakeFez -0.023 [-0.051, +0.006]: NOT SUPPORTED on any.
  The expectation that R4 holds at n = 1 was wrong; at n = 1 the per-qubit SDD scores at its chance level (note 4 null configuration).
D1 (sessions day1 to day3, 23 to 25 November 2026, 9 quantum seconds per job, A10 total 54 s = 0.81 resource units in 6 jobs):
  ibm_kingston: RBC 0.66 [0.56, 0.76] per 1,000 windows at n = 4 and 0.67 [0.56, 0.79] at n = 1: SUPPORTED.
  ibm_fez: RBC 2.98 [2.20, 3.88] at n = 4 and 2.81 [2.11, 3.58] at n = 1: NOT SUPPORTED (day1 4.48, day2 1.76, day3 2.70 at n = 4).
  The expectation that D1 holds on both backends was wrong for ibm_fez.
D2 (reported without criterion): RBC switch-alarm share at n = 4, mean over sessions, 0.227 on ibm_kingston and 0.349 on ibm_fez; largest
  register-mean shift 0.030 on ibm_kingston and 0.154 on ibm_fez.
Exploratory (notes 7 and 9): no register of ibm_kingston changed. On ibm_fez registers 11 and 16 changed in day1, 11 in day2, 11 and 13 in
  day3 (five qubits); D1 without them 1.50 [1.17, 1.87] at n = 4 and 1.44 [1.14, 1.79] at n = 1; unchanged registers 14 and 15 also
  exceeded 2 per 1,000. Switch alarms on changed registers (RBC, n = 4): 1.000 day1, 0.125 day2 (only a Y-basis change of one qubit),
  1.000 day3; the fidelity CUSUM and SDD-R gave 1.000/0.042/1.000 and 1.000/0.000/0.977. IBM's published calibration showed two of the
  four large X-basis shifts (physical qubit 51 readout error 0.036 -> 0.425, physical qubit 5 T2 206 -> 70 us) and not the other two
  (physical qubits 103 and 129).
