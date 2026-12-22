# Two exact thresholds for the same camera

Use the [two known maps](square.md), zero local phases, perfect survival, an independent uniform common phase each time and the same quarter-turn offset on the right column. One unknown map is held fixed throughout. Count independent four-bit images. We require success at least 95% with equal priors. The same thresholds hold for worst-case success because the attaining rules have equal error on the two maps. These are fixed-setting results.

## Score each image

Read the four bits in site order. Add the indicated weight for a positive pattern, subtract it for a negative one, and skip any other pattern. Select A for a positive total, B for a negative total, and use a fair coin on zero. A [command-line scorer](../verification/score.py) implements this table.

| Positive | Negative | Independent 75% | One uniform vacancy |
| --- | --- | ---: | ---: |
| 1000, 0001 | 0100, 0010 | 5 | 1 |
| 0110 | 1001 | 9 | 2 |
| 1101, 1011 | 1110, 0111 | 11 | 2 |

The two columns are different preparation procedures with identical mean atom number. The position of a vacancy is never supplied.

| Loading | Every rule fails below | Best error one image earlier | Error of the rule at threshold |
| --- | ---: | ---: | ---: |
| Independent | 323 | above 0.050049 | below 0.049916 |
| One uniform vacancy | 61 | about 0.051178 | about 0.049825 |

An optimal decoder with more data can always discard the last image. Thus a lower bound one image earlier suffices. The [replacement argument](square.md) also rules out fewer than 61 trials for any independently repeated exchangeable load law at this readout.

## Exact camera laws

For set M of loaded sites and bright subset Y, expand the input over excitation sets X. Average the common angle, which preserves only equal-weight cross terms.

```math
P(Y\mid M)=4^{-|M|}
\sum_{k=0}^{|M|}
\left|\sum_{\substack{X\subseteq M\\ |X|=k}}
(-1)^{|X\setminus Y|}
e^{i(\Phi(X)-\sum_{u\in X}\gamma_u)}
\right|^2 .
```

The conditional probability is zero unless Y is contained in M. For independent loading the mask mass is $`3^{|M|}/256`$. For one vacancy each three-site load has mass 1/4. The following are numerators **per pattern** under A in score-table order. Use plus for a positive pattern and minus for its partner. B reverses the signs. Neutral patterns have identical probabilities under both maps.

| Class | Independent, denominator 524288 | One vacancy, denominator 1024 |
| --- | ---: | ---: |
| First | $`41808\pm1728\sqrt3`$ | $`84\pm8\sqrt3`$ |
| Second | $`45360\pm3456\sqrt3`$ | $`88\pm16\sqrt3`$ |
| Third | $`18576\pm1728\sqrt3`$ | $`44\pm8\sqrt3`$ |
| All neutral patterns combined | 192032 | 336 |

For independent loading, expand each square into ordered cross terms. Every angle is a multiple of π/6. Twice its cosine has integer coefficients in the basis $`1,\sqrt3`$. Multiplication by $`3^{|M|}2^{10-2|M|}`$ in those units gives the numerator contribution. The [integer checker](../verification/check_hidden_vacancies.py) enumerates the terms.

For one vacancy let i,j be the two atoms in one column and k the lone atom. Let r be +1 when k is on the right and −1 otherwise. The [pair formula](square.md) gives the same-column moment 3/8 and both cross-column moments $`\pm r\sqrt3/8`$. All odd moments vanish. For spin results $`x=+1`$ bright and $`x=-1`$ dark, the joint probability of that load and result is

```math
\frac{1}{32}\left(1+\frac38 x_i x_j
\ \pm\frac{r\sqrt3}{8}x_k(x_i+x_j)\right).
```

Insert a zero bit at the vacancy and sum over its four possible positions.

## One vacancy, 60 versus 61

The last two classes have the same likelihood ratio for equal signs. Under A, the five score probabilities in units of 1/1024 are 336 at zero, $`168\pm16\sqrt3`$ at ±1 and $`176\pm32\sqrt3`$ at ±2. Convolve in two coordinates i,j counting the signed excess of the first and second nonzero magnitudes respectively. At each step multiply by the corresponding numerator and add into the new bin. Start with unit mass at (0,0).

All sequences in a bin have the same likelihood ratio because opposite signs have reciprocal ratios. If its numerator under A after m images is $`u_{ij}+v_{ij}\sqrt3`$, then B negates the second coefficient. The minimum equal-prior error follows from summing half the smaller probability at each bin,

```math
e_m=\frac12\left(1-\frac{\sqrt3}{1024^m}
\sum_{i,j}|v_{ij}|\right).
```

For the score rule replace the absolute value by $`\mathrm{sign}(i+2j)v_{ij}`$. The [exact recurrence](../verification/one_vacancy.py) compares $`300G^2`$ to $`(9\cdot1024^m)^2`$ for the corresponding nonnegative sum G. The optimal sum falls below the target at 60. The score sum exceeds it at 61. Only the displayed decimals use floating point.

## Independent loading, 322 versus 323

**Upper bound.** Aggregate by signed scores 5, 9 and 11, retaining the neutral mass. Convolve 323 times, starting with a point mass at zero. Round each probability upward in units of $`10^{-16}`$, using rational enclosures of the square root. The negative tail plus half the tie mass is below 0.049916.

**Lower bound.** Let P,Q be the two one-image laws. Set $`Z=\sum_y\sqrt{P(y)Q(y)}`$, $`R(y)=\sqrt{P(y)Q(y)}/Z`$ and $`L(y)=\log(P(y)/Q(y))`$. Taking the smaller product probability at each sequence gives the optimal error

```math
e_m=\frac{Z^m}{2}\mathbb E_{R^m}
\exp\!\left(-\frac12\left|\sum_{r=1}^m L_r\right|\right).
```

Use a second score W with signed weights 41, 76, 93 and zero on ties, purely for bounding this expression. Set $`c=0.0034951312`$. Under R, $`L-cW`$ has mean zero by reflection. The checker bounds its root mean square by $`10^{-4}`$ using the mass table. For a class numerator $`u\pm v\sqrt3`$, put $`t=v\sqrt3/u`$. Sum $`2\sum_{j=0}^{10} t^{2j+1}/(2j+1)`$ and bound the positive tail by $`2t^{23}/(23(1-t^2))`$. This encloses the log ratio.

Replacing L by cW in the expectation costs at most $`Z^m\sqrt m\,10^{-4}/4`$ in the error, by independence, Cauchy–Schwarz and the 1/2-Lipschitz property of $`e^{-|x|/2}`$. At 322 the correction is below 0.000117. The checker convolves the unnormalized square-root masses with rounding downward, exploiting reflection symmetry. It lower-bounds $`e^{-c/2}`$ by its cubic Taylor polynomial and evaluates the weighted sum by Horner's rule. Even after subtracting the correction the result exceeds 0.050049. All inequalities use integer or rational arithmetic.
