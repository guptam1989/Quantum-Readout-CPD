# Quantum-Readout-CPD

Code, analysis plan, IBM hardware outcomes and every result file for the paper
*Signed three-basis readout with calibrated cumulative sums for online detection of coherent faults in superconducting quantum processors*
(M. Gupta and P. Kumar, submitted to Expert Systems with Applications).

The proposed monitor prepares the equator state on every qubit of an eight-qubit register, reads it a few times in the Z, Y and X bases,
averages the signed outcomes over the register per basis, centres them on a warm-up of the stream, and accumulates them in six one-sided
CUSUMs with one threshold calibrated on change-free streams of other registers. The basis whose CUSUM alarms names the fault type.
The paper also contains a companion study of the same signed readout on angle-encoded sensor data (amendments A1 to A7).

## What is here

| Path | Content |
|---|---|
| `EXPERIMENT_PLAN.md` | The analysis plan with all amendments (Stage 1, A1 to A10) and implementation notes, in the order they were written. |
| `results/a8/plan_sha256_at_registration.txt` | SHA-256 of the plan at the registration of A8, A9 and A10 and after every implementation note, with UTC time stamps. |
| `src/qmon8.py` | Quantum-register monitoring: circuits, shot sources (simulation tables or hardware pools), features, all detectors including the register basis CUSUM (A9), the online spectral drift test and the EWMA and Shewhart charts (A10), evaluation. |
| `run_a8.py` | Runners of A8 to A10: noise tables (`tab8`), warm-up selection (`bsel8`), simulation (`qsim8`, `qsim9`, `qsim10`), hardware evaluation (`qhw8`, `qhw9`, `qhw10`), drift check (`drift8`), in-control sessions on later days (`drift10`, `drift10r`), classical tests (`cls8`, `qae3`). |
| `hw8.py` | Hardware jobs. Simulator check by default, real IBM hardware only with `--real`. Credentials are read from the saved Qiskit account, never from this repository. Every job id is logged in `results/a8/hw8_jobs.log`. `hw8.py props` stores the calibration data that IBM published at each job (`props10_*.json`, no device time). |
| `results/a8/` | Per-unit result files of A8 to A10, the hardware outcomes of every IBM job (`hw8_job_*_bits.npz`, `pools_*.npz`, `pools_*_day1` to `_day3` for the sessions of A10), job records with usage and calibration dates, and the analysis reports. |
| `scripts/analyse_a8.py`, `scripts/analyse_a9.py`, `scripts/analyse_a8c.py`, `scripts/analyse_a10.py` | Registered hypothesis tests of A8, A9, Part C and A10, and the exploratory follow-up of A10 (notes 7 and 9). |
| `scripts/aggregate_a8_sections.py` | Generates every number, table and figure of the quantum-register part of the paper (`paper_q/`). |
| `aggregate_paper.py` | Generates the numbers, tables and figures of the sensor study (`paper_eswa/`). |
| `src/`, `run_a6.py`, `run_a7.py`, `hw7.py` | Code of the sensor study (amendments A6 and A7). |
| `scripts/*.pbs` | PBS job scripts. `hw8_run.pbs` submits, collects and pools the hardware jobs and is not rerunnable. |
| `SHA256SUMS` | Checksums of every file in this release. |

## Environment

Python 3.12.7 with the pinned versions in `requirements.txt`. All reported runs used one AMD EPYC 9354 node of the institute cluster
(PBS Pro, eight cores per job). Hardware: ibm_kingston and ibm_fez (IBM Heron r2) through the IBM Quantum Platform open plan.

## Reproducing the paper

Quantum-register study (A8 and A9):
```
qsub -v TASKS=tab8,NSHARD=2 scripts/a8_retry.pbs                         # noise tables of FakeKingston and FakeFez
qsub -v TASKS=bsel8 scripts/a8_retry.pbs ; python -I run_a8.py --choose  # warm-up selection (in-control data only)
qsub -v TASKS=qsim8,MODELS=kingston+fez+ideal scripts/a8_retry.pbs        # A8 simulation stage
qsub -v TASKS=qsim9,MODELS=kingston+fez scripts/a8_retry.pbs              # A9 on the same streams
qsub -v RUNS=main:ibm_kingston:3+fez:ibm_fez:2 scripts/hw8_run.pbs        # hardware (needs an IBM account; uses device time)
qsub -v TASKS=qhw8+qhw9,BACKENDS=kingston scripts/a8_retry.pbs           # hardware evaluation (likewise BACKENDS=fez)
qsub -v TASKS=drift8,BACKENDS=kingston scripts/a8_retry.pbs              # drift check on the in-control rerun
qsub -v SCRIPTS=analyse_a8+analyse_a9+analyse_a8c+aggregate_a8_sections scripts/a8_analyse.pbs
```
Spectral drift test, alternative charts, chance level and stability over days (A10):
```
qsub -v TASKS=qsim10,MODELS=kingston+fez scripts/a8_retry.pbs             # simulation stage, with the null configuration
qsub -v TASKS=qhw10,BACKENDS=kingston+fez scripts/a8_retry.pbs            # the same on the hardware pools
qsub -a <MMDDhhmm> -v RUNS=day1:ibm_kingston:1+day1:ibm_fez:1 scripts/hw8_run.pbs   # one session (likewise day2, day3; uses device time)
qsub -v TASKS=drift10+drift10r,BACKENDS=kingston+fez scripts/a8_retry.pbs # D1, D2 and the per-register follow-up
qsub -v SCRIPTS=props10+analyse_a10+aggregate_a8_sections scripts/a8_analyse.pbs
```
The hardware outcomes are included, so every step after the hardware jobs can be repeated without device access (`props10` needs an
IBM account but no device time; its output `props10_*.json` is included).

Sensor study (A6 and A7): see the PBS scripts `a6_*.pbs`, `a7_*.pbs` and `aggregate_paper.py`. The sensor datasets are public and must be
downloaded from their providers (`download_data.sh`): HARTH, HAR70+, DSADS and PAMAP2 (UCI, CC BY 4.0), Paderborn (CC BY-NC 4.0),
MotionSense (MIT), USC-HAD, WISDM v1.1 and CWRU (research use with citation).

## Licence

Code: MIT (see `LICENSE`). Datasets: their own licences, listed above. Hardware outcomes: CC BY 4.0.
