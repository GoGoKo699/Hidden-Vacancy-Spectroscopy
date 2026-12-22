# A four-site test

An isotropic interaction on a bare square gives the same angle on horizontal and vertical neighbors. The [binary benchmark](square.md) needs different angles. One way to emulate it uses sequential, selectively driven edges. The construction below assumes perfect blockade within the driven pair, a dark logical zero, no coupling to spectators, instantaneous phase changes and stationary atoms. It is a model calculation.

## Program both maps without a loading image

Use the [two-pulse blockade construction of Levine et al.](../references/README.md) for a conditional phase of π/3. Units set the single-atom Rabi frequency to one. Drive a chosen pair, allowing either endpoint to be empty. With n active logical ones, only the symmetric single excitation couples to the input, with Hamiltonian

```math
H_n(\phi)=\begin{pmatrix}0&\sqrt n\,e^{-i\phi}/2\\
\sqrt n\,e^{i\phi}/2&D\end{pmatrix},
\qquad n=1,2 .
```

Here D is an energy shift in the rotating frame. The zero-active sector is stationary. An absent endpoint gives the same single-atom dynamics on its partner as a dark zero.

For positive D take two equal segments of length L with phases 0 and ξ. Define

```math
L=\frac{2\pi}{\sqrt{2+D^2}},\qquad
r=\sqrt{1+D^2},\qquad x=rL/2,
```

```math
\beta=\arctan\!\left(\frac{D\sin x}{-r\cos x}\right),
\qquad \xi=\pi+2\beta.
```

Choose a root of $`DL+4\beta=\pi/3`$ in [0.1, 0.2]. The function is continuous there with $`\pi/2\lt x\lt\pi`$. For a simple bracket, $`2.22\lt x\lt2.25`$, $`4.39\lt L\lt4.45`$ and $`1.2\lt -\tan x\lt1.4`$. The last bounds follow by bounding sine and cosine at the endpoints with their degree-12 Taylor polynomials and remainder at most $`2.25^{13}/13!`$. At 0.1 the left side is below $`0.445+4(0.14)`$. At 0.2 it exceeds $`0.878+4(0.2)`$ since $`\arctan(0.24/1.02)\gt0.2`$. A numerical solution is D ≈ 0.109678931228478, L ≈ 4.429581532004238 and ξ ≈ 3.422275545078278. The equation fixes the pulse at full precision.

**Closure.** In the sector n = 2 each segment is a complete oscillation. The two together give return amplitude $`e^{-iDL}`$. For n = 1 remove $`e^{-iDL/2}`$ from the one-segment propagator. The remaining matrix has entries

```math
\begin{pmatrix}A&B e^{-i\phi}\\B e^{i\phi}&A^*\end{pmatrix},
\qquad A=\cos x+iD\sin x/r,\quad B=-i\sin x/r .
```

Since $`A=-|A|e^{-i\beta}`$, the final excitation is proportional to $`B(e^{i\xi}A+A^*)=0`$. The remaining upper component is $`A^2+B^2 e^{-i\xi}=e^{-2i\beta}`$. Including the scalar, each isolated one acquires phase $`-DL-2\beta`$. The two-active phase minus twice the single-active phase is $`DL+4\beta`$. Negating D and ξ conjugates both return amplitudes by the same calculation.

**Four edges.** For A drive 13 and 24 with the positive construction and 23 and 14 with the negative one. For B reverse the signs. Execute every block even when its partner is absent. Every occupied atom sees one positive and one negative local phase, canceling them for every loading pattern. Eight segments of total duration 8L realize the signed term in the benchmark. The omitted uniform pair offset has no effect after [common phase averaging](square.md). Before averaging these are different unitaries.

The [pulse check](../verification/pulse_check.py) independently propagates amplitudes on the input and individual single excitations across the four blocks. It tests all $`2\cdot3^4=162`$ cases, since each site can be empty, zero or one. The simulation checks the ideal model at floating-point precision.

## A blind comparison

1. **Calibrate deliberately incomplete arrays.** Measure single-site phases and population return with a dark partner and an absent partner. Compare those calibrations with the three-site and full loads. Bound idle shifts, leakage, spectator phases and the error in the right-column phase step. A load-dependent local shift can [exactly imitate the opposite sign](reconstruction.md).
2. **Blind the map label.** Choose A or B uniformly per batch. Keep the same map within that batch. Draw a new common phase every trial, independently of the load and offsets. Do not supply it to the decoder. Five equally spaced common phases suffice in the ideal four-site model because every nonconstant common harmonic has order at most four.
3. **Move loss in time.** Compare independent 75% loading against full loading followed by independently clearing 25% of bright outcomes in software. Both arms give mean brightness 0.375. Only early vacancy separates the maps. At the fixed readout, the probabilities of simultaneous brightness on 123 in the early arm are approximately 0.066801 for A and 0.078218 for B. Every one- and two-site marginal should agree between maps within an arm.
4. **Control the vacancy count.** Prepare exactly three atoms with the missing site uniform and hidden. Use the [corresponding score](decision.md). Report attempts, preparation time, discarded trials, survival and elapsed time separately. A fixed known missing site or a load record supplied to the decoder changes the statistical experiment.
5. **Evaluate independent batches.** Preselect the rule, batch size and treatment of ties. Record a decision for each batch and report a binomial confidence interval for each map. The ideal thresholds have little margin. A per-image total variation perturbation at most η can change the error on m independent images by at most $`1-(1-\eta)^m\le m\eta`$ by coupling corresponding trials. Device-level guarantees require new bounds or data.

## Test the inverse separately

Use mixed loads including full and three-site events, and cycle through the [nine settings](correlated.md) in random order. Check redundant diagonal estimates, closure of recovered phase differences around loops, and the inferred load distribution against withheld independent characterization. If gradients fail to separate coefficients, try the nineteen profiles with the extra corner control. The one-vacancy decision design alone cannot supply the full-set harmonic.

False bright counts, losses during the interaction, state-dependent loss, finite blockade and setting-dependent drift can violate the model. Distinguish visibility loss from phase bias and retain failed calibrations in the record. No empirical performance or improvement in experimental time is inferred here.
