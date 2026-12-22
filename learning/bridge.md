# A fringe that survives the loss of a reference

Start at Eq. (5.118) in [Steck, Sec. 5.4.1](https://atomoptics-nas.uoregon.edu/~dsteck/teaching/quantum-optics/quantum-optics-notes.pdf). Take the ideal Ramsey fringe and call its phase difference ψ. Choose the bright port so that zero phase difference is bright. In the notation of [the square](../science/square.md), an equatorial state of phase α meets a projection of phase $`\beta=\chi+\gamma`$. The overlap gives

```math
P(1\mid\chi)=\left|\frac{1+e^{i(\alpha-\beta)}}{2}\right|^2
=\frac{1+\cos(\alpha-\gamma-\chi)}{2}.
```

The following steps extend the single-atom calculation. Average over a uniform common angle χ. The cosine has mean zero. A loaded, surviving atom lights up half the time. A camera with loading p and late survival s sees brightness $`ps/2`$.

## Two atoms remember a difference

First turn off all interactions and load both atoms. Write $`d_i=\alpha_i-\gamma_i`$. At a given common angle the two outcomes are independent. Multiply their conditional probabilities **before** averaging. The product of the two cosines has mean $`\cos(d_i-d_k)/2`$. Hence

```math
P(11)=\frac14+\frac18\cos(d_i-d_k).
```

Aligned phases give 3/8, opposite phases 1/8. Multiplying the separate averages would give 1/4 in both cases. That calculation would describe two independently randomized analyzers.

## Put a third atom beside the pair

A loaded spectator j begins in an equal superposition. In the coherence between 10 and 01 on i,k, its zero component contributes no extra phase. Its one component contributes the phase difference $`\Delta=\theta_{ij}-\theta_{kj}`$. Tracing out the spectator multiplies the complex fringe by

```math
f=\frac{1+e^{i\Delta}}{2}.
```

For example, at Δ = π/2 the factor is $`(1+i)/2`$. If j loads only half the time, the average factor becomes $`F=(3+i)/4`$. Losing half the spectator detections **after** the interaction would leave the factor f unchanged. This difference is visible by scanning the relative analyzer phase.

Now include the spectator's bright bit in the measured product. On the exchange harmonic of i,k, only the diagonal part of j's projector contributes. A bright j requires the loaded branch. Its harmonic carries $`B_j f`$ where $`B_j`$ is its mean brightness. Under independent loading the ratio of the pair coefficient times $`B_j`$ to the triple coefficient is $`F/f`$. For the example this is $`1-i/2`$. The unknown common multiplier has canceled.

## Recover a loading rate

At site 1 in map A, read the incident edges in the order 13, 12, 14. Their phases are 150°, 90°, 30°. Suppose the observed brightness is 0.26 and the negatives of the imaginary parts of the three ratios are

```math
x=y=0.35/\sqrt3,\qquad z=0.35\sqrt3 .
```

Here z compares the two outer edges. The [tangent addition identity](../science/reconstruction.md) gives $`xyz/(z-x-y)=0.35^2`$. Thus the initial vacancy probability is 0.35. Loading is 0.65 and survival is $`2(0.26)/0.65=0.80`$. A dark bit on any one shot still has several possible causes.

This ratio uses independence. If sites tend to load together, the presence of j can also change the chance that a fourth atom was present. The [correlated calculation](../science/correlated.md) restores the comparison by requiring that fourth atom too. Return to the [map](milestones.md) at M18 for the harmonic extraction.
