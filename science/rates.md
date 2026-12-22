# How many final images?

These estimates concern four sites, independent trials, equal superpositions, equatorial measurements and the discarded uniform common phase of the [model](reconstruction.md). The first problem estimates phases with known loading. The second estimates loading with unknown phases. Neither is the fixed two-hypothesis [decision problem](decision.md).

## Known loading and ideal survival

Let every site load independently with known probability $`0\lt p\lt1`$. Require $`|V_{ik} F_\ell|\ge v`$ for every choice of baseline and remaining spectator in the independent inversion, with fixed $`0\lt v\lt1`$. Estimate every phase relative to one fixed bond, simultaneously to circular error ε with failure probability at most $`0\lt\delta\le1/4`$.

For sufficiently small ε the minimax trial counts satisfy

```math
M_{\mathrm{hidden}}=\Theta_v\!\left(
\frac{\log(1/\delta)}{p^3(1-p)^2\epsilon^2}\right),
\qquad
M_{\mathrm{recorded}}=\Theta_v\!\left(
\frac{\log(1/\delta)}{p^3(1-p)\epsilon^2}\right).
```

The second decoder receives the initial occupancy mask without disturbance. It still gets just one final spin measurement per trial. These rates count trials and exclude the cost of that extra information.

### Upper bounds

Use the nine profiles. For hidden loads, estimate the pair and triple coefficients D and T by sample means. In the [independent formula](reconstruction.md),

```math
D-2T=(1-p)K,\qquad
f_j=\frac{2(1-p)T}{p(D-2T)},\qquad
|K|\ge vp^2/16 .
```

The complex summands have modulus at most one and second moments at most $`p^2`$ and $`p^3`$, since two or three sites must have loaded. Demand errors at most $`c v\epsilon p^2(1-p)`$ for D and $`c v\epsilon p^3(1-p)`$ for T. For small absolute c the denominator changes by at most half its magnitude. Subtracting the two fractions and using $`|f_j|\le1`$ bounds the error in $`2f_j-1`$ by a constant times $`c\epsilon`$. The argument is stable on a disk of radius 1/2 around a unit number. Use an error budget of ε/2 per comparison because any two bonds connect in at most two comparisons.

For clarity, a real sample mean of centered variables bounded by two with variance at most V has tail at tolerance t bounded by $`2\exp[-mt^2/(2V+4t/3)]`$ by Bernstein's inequality. Apply this to both quadratures and sum the failure probabilities over the fixed number of moments. The triple requirement gives the stated hidden rate.

With masks, take the same pair harmonic conditional on i and k having loaded, once with j absent and once with j present. The conditional values are $`V_{ik} F_\ell/16`$ and that number times $`f_j`$. The event probabilities are $`p^2(1-p)`$ and $`p^3`$. Weight by the event indicator divided by its probability. The new second moment and modulus are at most the reciprocal event probability. Estimating both to a small constant times $`v\epsilon`$ and dividing gives the recorded rate, since the two reciprocal probabilities sum to $`1/[p^3(1-p)]`$.

### Matching obstructions

Take the [two sign maps](square.md) with $`a=4\epsilon`$, retaining the common offset and zero local shifts. For small ε the contrast bound holds uniformly in p by continuity at zero. Relative to any chosen bond, some difference separates the alternatives by more than $`2\epsilon`$. Accurate estimation therefore decodes the sign.

Only loads of size three can differ. For each such load the probability difference per pattern is $`O(a)`$ uniformly in analyzer offsets by the finite trigonometric expansion. Every possible outcome on a specified load has probability at least $`4^{-|M|}`$ from the empty excitation sector in the [camera law](decision.md). Relative entropy is bounded above by the sum of squared probability differences divided by the second law, omitting common zeros.

- With masks, average the conditional relative entropies over the common mask law. This gives $`O(p^3(1-p)a^2)`$.
- Without masks, each probability difference is $`O(p^3(1-p)a)`$. A pattern with k bright sites has probability at least $`p^k/256`$ by summing over all containing loads. The all-bright pattern agrees. The remaining k are at most three. This gives $`O(p^3(1-p)^2 a^2)`$.

The bounds hold at every offset, so the relative entropy chain rule sums them even when settings depend on past data. By data processing, a binary decision with error at most δ on each map requires relative entropy at least $`(1-2\delta)\log((1-\delta)/\delta)`$. This proves the claimed orders.

## Unknown loading with weak interactions

Let the four independent loading and survival probabilities vary in fixed interior intervals of positive width. Suppose all absolute incident phase differences lie between fixed positive multiples of λ as λ tends to zero, in a small unwrapped range with room for a common rescaling. Allow unknown load-independent local phase distributions with every $`|V_{ik}|`$ at least a sufficiently small fixed constant. Use a fixed unknown interaction per shot, with no amplification by extending its duration.

At fixed confidence above one half, the worst-case number of images needed for a sufficiently small **fixed absolute error in loading** has order $`\Theta(\lambda^{-6})`$. This is a nuisance-dependent rate. It need not describe a device with calibrated visibility.

**Upper bound.** The required triple harmonics are bounded away from zero. In the [triangle](reconstruction.md) each of x,y,z has magnitude of order λ. Both the product xyz and the difference $`z-x-y`$ have magnitude of order $`\lambda^3`$ by the exact identity. Estimating bounded moments to a sufficiently small multiple of $`\lambda^3`$ keeps the ratio within a desired fixed tolerance. Concentration at fixed confidence gives the upper bound.

**Lower bound.** Scale a generic phase map of size λ by a fixed c close to one, different from one. Replace each vacancy probability q by $`q/c`$ and adjust survival to keep every $`B_j`$ unchanged, starting strictly inside the parameter intervals. The loading gap is constant. Each scaled tangent w changes by only $`O(\lambda^3)`$, because its linear term is unchanged.

Choose a different nuisance distribution in each alternative. Relative to uniform measure on the four phase circles, use the density

```math
1+2\,\mathrm{Re}\sum_{i\lt k}v_{ik}e^{-i(\alpha_i-\alpha_k)},
\qquad \sum_{i\lt k}|v_{ik}|\lt1/2 .
```

It is positive, gives $`V_{ik}=v_{ik}`$ and kills all double exchanges by Fourier orthogonality. The oriented pair coefficient D is linear in its own $`v_{ik}`$, with a multiplier tending to $`B_i B_k/4`$. Choose the same sufficiently small nonzero D for each corresponding pair in both models. The six coefficients can be chosen independently and stay bounded away from zero.

For any subset of bright sites the true constant is the product of its B values. Each surviving pair harmonic is its D times one factor $`B_j/(1-iw_{ik})`$ per other selected site j, with w taken at pivot j. This follows by replacing each independent spectator factor $`F_j`$ by $`B_j f_j`$. All subset moments and hence all pattern probabilities change by only $`O(\lambda^3)`$, uniformly in the angles. Every pattern has probability bounded below by the event that exactly its bright sites loaded, all survived and all projected bright, using the empty sector again. The per-trial relative entropy is $`O(\lambda^6)`$. Testing loading values separated by more than twice the target error proves the matching lower bound.

No rate here is asserted for the [correlated inversion](correlated.md), additional measurement bases or a choice of multiple interaction durations.
