# Learning from final images

The [two-map test](square.md) uses one analyzer profile. Here the phases are unknown and the analyzer varies. An inversion takes **probability distributions** as inputs. Each setting needs many trials. The [sample bounds](rates.md) address finite data in the independent model.

## Measurement model

Place sites 1 to 4 at (0,0), (1,1), (1,0) and (0,1). In each independent trial draw a set M of loaded sites. Keep the [preparation and readout](square.md) but allow arbitrary fixed pair phases and local shifts, so the phase on string n is

```math
\Phi(n)=\sum_i\alpha_i n_i+\sum_{i\lt j}\theta_{ij}n_i n_j .
```

The local phases can fluctuate together, independently of M and the settings, with the same distribution in every trial. Write $`V_{ik}=\mathbb E e^{i(\alpha_i-\alpha_k)}`$. Late survival at site i has probability $`s_i`$ and is independent across sites and of the state, load and phases. Each trial returns just the final bits $`y_i`$ and the programmed offsets. A fresh uniform common angle is discarded. There are no false bright counts.

**Nine profiles.** Take $`\gamma_i=g\cdot r_i`$ with the two components of g independently uniform in $`\{0,2\pi/3,4\pi/3\}`$. Equivalently, average the nine laws with equal weights. A harmonic is the coefficient of a complex exponential in the angular dependence of a probability. To select the exchange between i and k, multiply by $`e^{i(\gamma_i-\gamma_k)}`$ and average.

For a subset S let $`Y_S=\prod_{u\in S}y_u`$. Define the constant and oriented coefficients by the full angular expansion before sampling,

```math
C_S=\Pr(S\subseteq M)\prod_{u\in S}\frac{s_u}{2},
\qquad H_{ik}(S)=[e^{-i(\gamma_i-\gamma_k)}]\,\mathbb E[Y_S\mid\gamma].
```

The brackets select a coefficient. For $`|S|\le3`$, the nine profiles give the true constant by averaging and the true exchange coefficients by the weighted averages above. Indeed the uniform common rotation permits only equal numbers of opposite flips in the bright projectors. At most one exchange is possible on a triple. Its six ordered displacements are distinct nonzero vectors modulo three. Four-site averages need [extra care](correlated.md).

For $`i,k\in S`$, put

```math
\Delta_h=\theta_{ih}-\theta_{kh},\qquad
f_h=\frac{1+e^{i\Delta_h}}2.
```

The following identity holds for **any** loading distribution when $`C_S\ne0`$.

```math
\frac{H_{ik}(S)}{C_S}=
\frac{V_{ik}}{4}\,\mathbb E\!\left[
\prod_{h\in M\setminus\{i,k\}} f_h
\ \middle|\ S\subseteq M\right].
```

**Proof.** The specified bright outcomes require every site in S to have loaded and survived. Each projector contributes a factor 1/2. The constant uses only identities. For the specified exchange, the two computational strings on i and k are 10 and 01, supplying weight 1/4 from the input. Their mutual phase cancels. Every other loaded atom has the same bit on both sides of the matrix element. Averaging its two equally likely values gives $`f_h`$. Local phases on spectators cancel. Averaging the remaining local phase difference and conditioning the load gives the formula. This applies the [Ising correlation calculation](../references/README.md) to a hidden load.

## Independent loading

Let sites load independently with probabilities $`0\lt p_i\lt 1`$. For a fixed ordered pair i,k and spectator j write

```math
B_j=C_{\{j\}},\qquad D=H_{ik}(\{i,k\}),\qquad
T=H_{ik}(\{i,k,j\}).
```

Set $`F_h=1-p_h+p_h f_h`$. For the remaining site ℓ, independence gives

```math
B_j=p_js_j/2,\quad
K=B_iB_k V_{ik}F_\ell/4,\quad D=KF_j,\quad T=B_jK f_j .
```

The triple requires j to have been present. All other factors agree.

- **Known loading.** Since $`D-T/B_j=(1-p_j)K`$, recover $`f_j=(1-p_j)T/(B_jD-T)`$ and $`e^{i\Delta_j}=2f_j-1`$. This works even at $`f_j=0`$ provided $`B_jK\ne0`$.
- **Unknown loading.** When T is nonzero, take the ratio below. The unknown complex visibility cancels. Its predicted real part is one, a diagnostic for systematic errors.

```math
\frac{B_jD}{T}=\frac{F_j}{f_j}
=1-i(1-p_j)\tan\!\left(\frac{\theta_{ij}-\theta_{kj}}2\right).
```

## Three comparisons determine one vacancy probability

Fix j. Define $`w_{ik}=-\mathrm{Im}(B_jD/T)`$, and let the three remaining sites be i,k,ℓ in a chosen order. Put $`x=w_{ik},\ y=w_{k\ell},\ z=w_{i\ell}`$. Write $`q_j=1-p_j`$. The underlying phase differences add modulo $`2\pi`$. Tangent addition gives $`z(1-xy/q_j^2)=x+y`$. Hence

```math
q_j=\sqrt{\frac{xyz}{z-x-y}},\qquad
s_j=\frac{2B_j}{1-q_j},\qquad
\Delta_j=2\arctan(w_{ik}/q_j)\pmod{2\pi}.
```

Take the positive root. Require positive survival, nonzero pair visibility and incident phase differences neither zero nor π modulo a turn. The tangents are nonzero and finite, and $`z-x-y=xyz/q_j^2`$ is nonzero. Repeat at every site. The twelve comparisons connect all six pair phases. Two edges that share an endpoint are compared directly. Disjoint edges can be compared through a third edge. The [common shift](square.md) is the only remaining ambiguity in the pair phases. Converting phases into physical coupling strengths also requires an interaction time, a branch choice to undo wrapping and a reference for that shift.

**Example.** For A take j = 1, with peers 3, 2, 4. The two successive differences are π/3 and the total is 2π/3. At loading 0.65 and survival 0.80, the bright mean is 0.26 and the three values are approximately 0.202073, 0.202073 and 0.606218. The positive root gives a vacancy probability of 0.35, separating the two rates. An individual dark bit remains ambiguous.

## When the assumptions change

The independent ratio can fail under correlated loading. [Different conditioning](correlated.md) handles that case. Dependence of local phases on the load is more serious. On a fixed M, complex conjugation followed by flipping every loaded bit sends the phase to $`-\Phi(1-n)`$ on M. It fixes all equatorial projectors while transforming the parameters, up to a constant, as

```math
\theta_{ij}\mapsto-\theta_{ij},\qquad
\alpha_i\mapsto\alpha_i+\sum_{j\in M\setminus\{i\}}\theta_{ij}.
```

After dropping the common shift, the signed square has at most one positive and one negative incident edge per site. Load-dependent local shifts of magnitude at most a can therefore make the opposite maps perfectly indistinguishable even with recorded masks. The [pulse design and controls](experiment.md) address this objection.
