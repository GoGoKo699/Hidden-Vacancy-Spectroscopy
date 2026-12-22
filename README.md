# Hidden Vacancy Spectroscopy

**Can an empty trap reveal an interaction that a perfectly filled array hides?** In this four-site Ramsey experiment, two maps exchange the strong and weak bonds of a square. Fill every site and the maps give exactly the same distribution of images, even if you adapt the analyzer between trials. Leave one uniformly random site empty before each interaction, keep its position secret, and **61 images are necessary and sufficient for 95% success** at a fixed readout.

![Map A has 150° horizontal and 30° vertical phases. Map B swaps them. Both have 90° diagonals. Sites 2 and 3 receive the quarter turn.](verification/square.svg)

Each image has four bits. A dark bit could mean an empty trap, an atom lost after the gate or a dark measurement outcome. A fresh uniform common analyzer phase is discarded each time. Hold the map fixed and add a quarter turn to the right column. The next three preparations all make each site bright **37.5%** of the time.

| Preparation | Images for 95% success | What changes |
| --- | ---: | --- |
| Fill all four, erase each bright bit independently with probability 1/4 | Impossible | The interaction saw all four atoms. |
| Load each site independently with probability 3/4 | 323 | Exactly three atoms interact in 27/64 of the trials. |
| Load exactly three, hiding a fresh uniform vacancy | 61 | Every trial contains a three-atom interaction. |

For either early-vacancy design **every one-site and two-site distribution still agrees between maps**. Look at three sites together. With independent loading, sites 1, 2 and 3 all light up in 6.68% of images under A and 7.82% under B. The [proof](science/square.md) explains why the signal survives averaging. The [score table and certificates](science/decision.md) give matching fixed-batch bounds for equal priors and for worst-case error.

These are model predictions. The two early-vacancy rows assume perfect survival, zero local shifts and ideal readout. Counts refer to prepared trials. Preparation time, sorting cost and robustness to device errors need separate measurements.

## Learning an unknown map

Change the aim from identifying A or B to estimating the six bond phases. Use a mix of loads that includes the full square and each three-site subset. At **nine analyzer gradients**, exact image probabilities generically determine all relative bond phases, the joint distribution of the 16 loading patterns and four late survival rates. Even correlated loading is allowed. A common shift of the bond phases is invisible.

Nine counts settings, each requiring repeated trials. This inverse needs nonvanishing signals and load-independent local phase noise. It cannot use the single-vacancy design alone. A local shift that depends on which atoms loaded can erase the distinction entirely.

- [Scientific account](science/README.md) · [Independent loading](science/reconstruction.md) · [Correlated loading](science/correlated.md) · [Finite-data bounds](science/rates.md)
- [Proposed experiment](science/experiment.md) · An eight-segment ideal blockade sequence, calibration checks and a blind test.
- [Learning route](learning/README.md) · [From a Ramsey fringe to a triple](learning/bridge.md) · [30 milestones](learning/milestones.md)
- [Related work and sources](references/README.md) · [Guide for language models](llms.txt)

## Reproduce the results

Run from the repository root with Python 3.10 or later and the standard library. The first two commands check both sides of the image thresholds. The others test the inverse and the ideal pulse sequence.

```sh
python3 verification/check_hidden_vacancies.py
python3 verification/one_vacancy.py
python3 verification/reconstruct.py
python3 verification/pulse_check.py
```

The [verification guide](verification/README.md) explains what each calculation certifies and how to [score a batch](verification/score.py) of four-bit images.

## Purpose and contact

This repository serves as a record of the work and a guide for the author’s self-directed learning. For discussion or potential collaboration, please contact Ruge Lin at [gogoko699@gmail.com](mailto:gogoko699@gmail.com).
