# What an empty trap changes

Four sites form a unit square. Read the bits in the order 1, 2, 3, 4. Site 1 is bottom left, 2 top right, 3 bottom right and 4 top left. The two maps assign a positive angle to every pair.

| Pair phase | Map A | Map B |
| --- | ---: | ---: |
| Horizontal, 13 and 24 | 150° | 30° |
| Vertical, 14 and 23 | 30° | 150° |
| Diagonal, 12 and 34 | 90° | 90° |

## A trial

Draw a set of loaded sites $`M`$ before the interaction. Each occupied site starts in $`(|0\rangle+|1\rangle)/\sqrt{2}`$. On a computational string $`n`$, put $`n_i=0`$ at empty sites. The diagonal gate multiplies each amplitude by $`e^{i\Phi_\pm(n)}`$, with plus for A and minus for B. Write $`K=\sum_i n_i`$. Then

```math
\Phi_\pm=b\,\frac{K(K-1)}2\ \pm a(n_1-n_2)(n_3-n_4),
\qquad b=\frac{\pi}{2},\quad a=\frac{\pi}{3}.
```

All local phases are zero in this test. After the gate each atom independently survives with probability $`s`$. Measure survivors in the equatorial basis with bright vector

```math
|+_{\beta_i}\rangle=(|0\rangle+e^{i\beta_i}|1\rangle)/\sqrt{2},
\qquad \beta_i=\chi+\gamma_i .
```

The unrecorded common angle $`\chi`$ is uniform on the circle and independent of everything else. The offsets are known. For the **fixed readout**, set $`\gamma_1=\gamma_4=0`$ and $`\gamma_2=\gamma_3=\pi/2`$. A bright projection gives one. All other cases, including vacancy and late loss, give zero. No loading information goes to the decoder. Late survival is state independent, so clearing bright bits independently after ideal readout gives the same law. Repeat the whole trial independently with the same unknown map.

## Full loading hides the map

Averaging over the common phase removes coherences between different excitation numbers. Adding the same angle to every pair multiplies each sector by a scalar. It therefore changes no measurement probability, for **any** load. Discard the term with $`b`$ for this argument.

At full loading, complex conjugation in the computational basis followed by flipping all four bits preserves each equatorial projector. It exchanges the two states. Indeed conjugation negates the phase, and complementing every bit leaves the product of differences unchanged. Thus all 16 probabilities agree at any offsets, including offsets chosen from previous outcomes. Independent late loss cannot restore the distinction.

With at most two loaded atoms, each excitation sector has constant interaction phase. The two laws agree for each such mask as well. **Only loads of exactly three atoms can distinguish A from B.** The proof uses the specified preparation and equatorial readout. Other probes or a retained phase reference change the question.

## Why every pair still agrees

A loading law is exchangeable if permuting the four sites leaves its probabilities unchanged. This includes independent equal-probability loading and a single uniformly placed vacancy. Suppose sites i and k are loaded. For each other site h define

```math
\Delta_h=\theta_{ih}-\theta_{kh},\qquad
f_h=\frac{1+e^{i\Delta_h}}{2},
```

where $`\theta`$ is the table of map A in radians. A loaded spectator contributes $`f_h`$ to the coherence between 10 and 01 on the pair, since its two occupations have equal weight. An empty spectator contributes one. With bright and dark coded as $`x_i=\pm1`$ before loss, averaging the common phase gives

```math
\mathbb E[x_i x_k\mid M]=\frac12\mathrm{Re}
\left(e^{-i(\gamma_i-\gamma_k)}
\prod_{h\in M\setminus\{i,k\}}f_h\right).
```

This follows by expanding the two equatorial spin observables. Only the two opposite flips conserve excitation number. The two spectator differences are negatives of each other because the row sums agree. Exchangeability makes the average product real, and changing maps conjugates it. Every one-site mean before loss on a loaded site is zero in spin units. Together these facts give equality of all one-bit and two-bit marginals, even after common independent thinning. The four-bright probability agrees because it requires full loading.

## The first distinction is a triple

Let $`m_S`$ be the probability that every site in S is bright, regardless of the rest. Write $`\lambda=\Pr(|M|=3)`$. For a triple S, only the exact load S can contribute to the difference between maps. A common phase kills odd spin moments. Expanding the product of three bright indicators and using $`f_h-f_h^*=i\sin\Delta_h`$ gives

```math
m_S^A-m_S^B=\frac{\lambda s^3}{64}
\sum_{\{i,k\}\subset S}\sin(\theta_{ih}-\theta_{kh})\sin(\gamma_i-\gamma_k),
```

with h the remaining member of S. At the fixed readout, in the order 123, 124, 134, 234 the differences are

```math
d(-1,1,1,-1),\qquad
d=\frac{\lambda s^3}{64}(\sin a+\sin(2a)).
```

For example, in 123 the pairs 12 and 13 contribute $`-\sin(2a)`$ and $`-\sin a`$. Pair 23 has equal analyzer angles.

By inclusion and exclusion, the probability for **exactly** the bright set Y is the alternating sum of $`m_S`$ over supersets S of Y, with sign $`(-1)^{|S|-|Y|}`$. Four triples and four singletons differ by magnitude $`|d|`$, two doubles by $`2|d|`$. Half the sum of absolute differences is total variation. For independent loading at rate p,

```math
\lambda=4p^3(1-p),\qquad
\mathrm{TV}=6|d|=\frac{3\sqrt{3}}8 s^3p^3(1-p).
```

At fixed positive survival the maximum over p is at 3/4, from the derivative $`p^2(3-4p)`$ of the last factor. When survival is one this gives TV about 0.068504. At full loading followed by 75% survival the same mean brightness of 0.375 gives zero TV.

## Which loading law is best?

Conditioned on exactly three atoms, every exchangeable law gives the same uniform vacancy. Write its camera law for each map as $`P_{\pm,3}`$. The other loads give a common law R. The unconditional laws have the form

```math
P_\pm=\lambda P_{\pm,3}+(1-\lambda)R .
```

A decoder supplied with the single-vacancy experiment could simulate any of these experiments by sometimes replacing the image with an independent draw from R. The replacement rule is independent of the map. This proves optimality of the uniform single vacancy among exchangeable loading laws at fixed measurement, for any decision loss. For adaptive choices of offsets, simulate the replacement at the chosen setting on each trial. The numerical [image thresholds](decision.md) below refer only to the fixed readout.

This ordering counts prepared trials. Generating exactly three atoms could cost time, imaging or rearrangement. At independent 75% loading the three-atom probability is 27/64. Retaining only those loads would require measuring their count and would cost 64/27 attempts per accepted trial on average. Such a count is absent in the original experiment.
