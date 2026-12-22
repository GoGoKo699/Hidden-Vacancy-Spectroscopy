# Thirty milestones

The first ten build the measurement and probability tools. The next twenty follow the two experiments, their limits and their implementation. Each question names an understanding target. The dependencies refer to earlier questions. Section numbers use the [selected edition of Steck](README.md).

## Background and preliminaries

### M01 · Which phase does a Ramsey detector see?

The detector compares the state and analyzer phases. Writing the bright probability as an overlap sets the sign of every later harmonic.

Start here · [Worked bridge](bridge.md) · Steck Sec. 5.4.1

### M02 · What does a dark site tell us?

Separate an initially missing atom, an atom lost after the gate and a surviving dark spin. Averaging these alternatives explains why the mean brightness fixes only the product of loading and survival.

Uses M01 · [Square and symmetry](../science/square.md) · Steck Sec. 4.1

### M03 · How can a fringe survive averaging?

Average a product of conditional probabilities with a common random phase. The difference between 3/8 and 1/4 for two aligned probes exposes the information discarded by separate averages.

Uses M01 · [Worked bridge](bridge.md) · Steck Sec. 4.1.3

### M04 · Which coherences survive a random rotation?

Track an excitation string and its conjugate. Equal excitation counts remove the dependence on the common angle and give the sectors used in the exact image law.

Uses M03 · [Thresholds](../science/decision.md) · Steck Sec. 4.2.1

### M05 · What does a pair phase do to a third atom's fringe?

Compare two strings differing by an exchange on a pair. A loaded spectator contributes the average of two phase factors. This is the mechanism by which an empty neighbor changes a measurement.

Uses M02, M04 · [Worked bridge](bridge.md) · Steck Sec. 4.2.1

### M06 · How do bright events specify an image law?

Distinguish a subset of bright bits from the exact set of bright bits. Inclusion and exclusion converts probabilities of the first kind to the second and later recovers a loading law.

Uses M02 · [Square and symmetry](../science/square.md)

### M07 · How does a scan isolate an exchange?

Weight measured probabilities by the conjugate angular wave and average. Distinct frequencies cancel, except when sampling identifies them. This gives a reason to check the grid geometry.

Uses M03, M05 · [Harmonic identity](../science/reconstruction.md)

### M08 · What makes two laws distinguishable?

Sum the smaller probability at each image and divide by two to get equal-prior error. Total variation gives the complementary gain over chance and a way to compare preparations.

Uses M06 · [Thresholds](../science/decision.md)

### M09 · How can repeated images be compressed safely?

For independent trials the likelihood ratios multiply. Group sequences with the same ratio to compute optimal error without enumerating every string. A convenient score can require a separate performance proof.

Uses M08 · [Thresholds](../science/decision.md)

### M10 · Why does identification need a stability check?

A small denominator can turn a precise frequency estimate into a poor phase estimate. Compare the fluctuations of rare bright events with the signal before converting a count of settings into a trial budget.

Uses M07, M08 · [Sample bounds](../science/rates.md)

## Narrative and innovation

### M11 · Which part of the square is invisible?

Recognize the uniform pair phase as a function of excitation count. Removing that term leaves one signed product of two differences. This gives both the symmetry argument and the target for the pulse sequence.

Uses M04 · [Square and symmetry](../science/square.md)

### M12 · Why does perfect filling conceal the sign?

Conjugation and flipping every bit preserve equatorial measurements and reverse the signed term. Conditioning on the next chosen angle shows why even an adaptive experiment at full load stays blind.

Uses M11 · [Square and symmetry](../science/square.md)

### M13 · Why are exactly three atoms useful?

With at most two atoms the pair gate is scalar within each excitation sector. With four, the previous symmetry applies. An early vacancy can break it, while erasing a bit from an already identical image law cannot.

Uses M02, M12 · [Square and symmetry](../science/square.md)

### M14 · Why must we keep triples?

Exchangeable loading pairs each spectator contribution with its conjugate in the two-site marginal. A third bright bit selects one of them. The sign pattern across four triples then fixes the total variation.

Uses M05, M06, M13 · [Square and symmetry](../science/square.md)

### M15 · How should the array be filled for a binary test?

Maximize the chance of a three-atom load for independent filling. Then simulate any exchangeable preparation by randomly replacing single-vacancy images with uninformative images. This compares information per prepared trial.

Uses M08, M14 · [Square and symmetry](../science/square.md)

### M16 · Why exactly 61 images?

Group the three signed pattern classes into two likelihood magnitudes. The exact two-coordinate recurrence excludes every rule at 60 and certifies a simple score at 61. Reflection makes its two errors equal.

Uses M09, M15 · [Thresholds](../science/decision.md)

### M17 · Why does independent loading need 323?

Separate the score used for decisions from the finer approximation used to bound optimal error. Directed rounding and a residual bound put 322 and 323 on opposite sides of 5%.

Uses M09, M14, M16 · [Thresholds](../science/decision.md)

### M18 · How do nine gradients measure a complex coefficient?

List the six oriented displacements of a triple modulo three. They are distinct, so every exchange is separated by the grid. This turns the spectator calculation into measurable averages.

Uses M05, M07, M14 · [Harmonic identity](../science/reconstruction.md)

### M19 · How can a spectator remove unknown contrast?

Divide an appropriately scaled pair harmonic by its triple counterpart. Under independence the visibility and the other spectator cancel. The real part tests the model and the imaginary part contains a scaled tangent.

Uses M18 · [Harmonic identity](../science/reconstruction.md)

### M20 · How do three phase differences reveal a loading rate?

At a fixed pivot, two angular differences add to a third. The tangent identity fixes the positive vacancy probability. Brightness then gives survival, and overlapping comparisons link all six bonds up to a common shift.

Uses M02, M11, M19 · [Harmonic identity](../science/reconstruction.md)

### M21 · What if atoms load together?

Requiring a third bright bit can now change the distribution of a fourth spectator. Condition on all three peers instead. The same conditional vacancy probability then enters all three comparisons at each pivot.

Uses M19, M20 · [Correlated inversion](../science/correlated.md)

### M22 · How can an apparently contaminated scan still suffice?

Classify the frequencies of double exchanges. Clean diagonals recover the four-site constant. Two real equations on each side recover the missing ratio when the normalized triples are linearly independent over the reals.

Uses M07, M21 · [Correlated inversion](../science/correlated.md)

### M23 · Where do all sixteen mask probabilities come from?

Use the conditional vacancy rates to undo late loss. The corrected bright moments give the probability of containing every subset. Invert these sums and check normalization and positivity of the result.

Uses M06, M20, M22 · [Correlated inversion](../science/correlated.md)

### M24 · What does one extra phase control buy?

Separate all eighteen nonconstant frequencies with nineteen settings. This rescues the collinear example. No finer separation creates a four-site signal when a vacancy is always present.

Uses M15, M22, M23 · [Correlated inversion](../science/correlated.md)

### M25 · What is the precision cost of concealing the mask?

Compare unconditional harmonic estimation with estimates split by measured spectator occupancy. Near full loading, the hidden case pays one extra inverse power of the vacancy rate at fixed contrast.

Uses M10, M19 · [Sample bounds](../science/rates.md)

### M26 · Why can adaptive angles fail to cut that cost?

Shrink the difference between the two maps. Only three-atom shots change probabilities, and mixing with other loads suppresses relative entropy further. Summing conditional information bounds limits any adaptive choice of offsets.

Uses M12, M13, M25 · [Sample bounds](../science/rates.md)

### M27 · How can a weak interaction hide a fixed loading change?

Scale phases and vacancy rates in opposite directions while adjusting survival and local noise. The linear response agrees. A cubic signal in the tangent triangle explains the inverse sixth power in the required number of trials.

Uses M20, M26 · [Sample bounds](../science/rates.md)

### M28 · Which calibration failure destroys the distinction?

Allow a local phase to depend on the occupied neighbors. Complementing the loaded bits now converts one map into the other with compensating shifts. Even revealing the load cannot rescue this enlarged model.

Uses M12, M19 · [Harmonic identity](../science/reconstruction.md)

### M29 · How can the gate work with an absent partner?

Close the one- and two-excitation drives with a two-segment blockade pulse. Opposite signs on incident edges cancel each local phase even when its neighbor is missing. This addresses the calibration problem in an ideal model.

Uses M11, M28 · [Proposed experiment](../science/experiment.md) · Steck Secs. 5.2.1 and 5.4

### M30 · Which experiment would settle the question at hand?

Plan a blinded comparison of early vacancies with late erasure at equal brightness. Use one hidden vacancy for sign decisions and mixed loads for the full inverse. Report settings, prepared trials, attempted loads and model checks separately.

Uses M16, M17, M24, M27, M29 · [Proposed experiment](../science/experiment.md)
