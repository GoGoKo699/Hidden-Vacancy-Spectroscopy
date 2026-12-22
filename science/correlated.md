# Recovering correlated vacancies with nine gradients

The four sites may load together in arbitrary proportions. The [measurement model](reconstruction.md) still assumes independent late survival and a load-independent distribution of local phases. The joint law of the four loading bits now has 15 free probabilities.

**Result.** The nine gradient profiles generically determine all 16 load masses, the four survival probabilities and the six pair phases up to a common shift and whole turns. This is an exact identification result for population probabilities. The exclusions are given below.

## Condition on the other three sites

Let U contain all four sites, and write $`S_j=U\setminus\{j\}`$. Let $`p_j^*`$ be the probability that j loaded given that all three other sites loaded. Set $`q_j^*=1-p_j^*`$. For baseline i,k, let j and ℓ be the remaining sites. Use the constants and oriented coefficients from the [general identity](reconstruction.md). Write

```math
b=C_U,\quad H=H_{ik}(U),\qquad
Z_j=H_{ik}(S_j)/C_{S_j}.
```

Conditioning forces ℓ to be present. Only j can be missing. This removes every other loading correlation from the ratio.

```math
Z_j=\frac{V_{ik}}4 f_\ell(q_j^*+p_j^* f_j),\qquad
\frac{H}{b}=\frac{V_{ik}}4 f_\ell f_j .
```

Thus the two complex numbers for this baseline obey

```math
Z_j\, b/H=1-i q_j^*\tan(\Delta_j/2),
\qquad
Z_\ell\, b/H=1-i q_\ell^*\tan(\Delta_\ell/2).
```

The vacancy probability for j is the **same for every choice of baseline among its three peers**. The tangent triangle therefore applies. The obstacle is access to the full-set coefficient H.

## Untangling the nine profiles

For sets of size at most three, averaging gives the true constant and selecting an ordered displacement gives its true coefficient. On U, single exchanges on parallel edges can share a displacement. Two simultaneous exchanges can contribute displacements

```math
(0,0),\quad (\pm2,0),\quad(0,\pm2).
```

Indeed one subtracts the sum of two opposite-flip positions from the sum of the other two. Pairing opposite corners gives zero. Pairing neighboring corners gives an axial displacement of magnitude two. The naive full-set average can therefore be wrong, and on the grid modulo three so can the axial harmonics.

1. **Use a diagonal to recover b.** Each oriented diagonal has a unique displacement with both coordinates nonzero modulo three. No double exchange can contaminate it. For such an i,k, measure H directly and set $`b=1/\mathrm{Re}(Z_j/H)`$. The other spectator and the other diagonal give consistency checks.
2. **Recover the four side coefficients indirectly.** For a side, solve for $`u=b/H`$ using the two equations $`\mathrm{Re}(Z_j u)=\mathrm{Re}(Z_\ell u)=1`$. This uses only triple data. When the determinant is nonzero the unique solution is $`u=i\,\overline{(Z_j-Z_\ell)}/\mathrm{Im}(Z_j\overline{Z_\ell})`$.
3. **Apply the triangle at each pivot.** Use $`w_{ik}=-\mathrm{Im}(Z_j u)`$ and the [positive root](reconstruction.md) to recover $`q_j^*`$ and the phase differences. For diagonals use the directly measured H in u.
4. **Undo late loss.** Since $`b/C_{S_j}=s_j p_j^*/2`$, the survival is $`s_j=2b/(C_{S_j}p_j^*)`$. These are survival probabilities conditional on loading. The marginal loading rate is $`2C_{\{j\}}/s_j`$.
5. **Recover the law.** Compute $`L_S=C_S\prod_{i\in S}(2/s_i)`$, using the corrected b for U and one for the empty set. This is the probability that every site in S loaded. Inclusion and exclusion yields every exact mass.

```math
\Pr(M=S)=\sum_{A\supseteq S}(-1)^{|A|-|S|} L_A .
```

## Conditions and counterexamples

Require positive survival, nonzero pair visibilities, positive probabilities for the full load and each exact three-site load, and every difference between two phases incident at the same site distinct from zero and π modulo a turn. Also require $`\mathrm{Im}(Z_j\overline{Z_\ell})\ne0`$ on each side. This last condition says that the two scaled tangents on that side differ. These are open conditions. For the square maps the two spectator differences are nonzero opposites, so even unequal positive conditional vacancy rates pass. Equality of the scaled tangents is a proper algebraic constraint in the load probabilities and half-angle tangents. The excluded equalities have measure zero in the interior.

If every trial has one vacancy, H vanishes. That is the best exchangeable design for the [binary decision](decision.md) but this reconstruction cannot use it. At equal independent loading, phases of the form $`\theta_{ik}=a_i+a_k`$ give identical normalized triples on a side. This second obstruction has a remedy.

## Nineteen profiles for direct separation

With an additional site phase control choose the following offsets in site order for m from 0 through 18.

```math
(\gamma_1,\gamma_2,\gamma_3,\gamma_4)
=\frac{2\pi m}{19}(0,1,3,8).
```

This is a gradient with components 3 and 8 plus an extra 9 at site 2, in the same angular units. The twelve oriented single exchanges occupy residues $`\pm\{1,2,3,5,7,8\}`$. The six double exchanges occupy $`\pm\{4,6,9\}`$. All are distinct and nonzero. Discrete Fourier averaging therefore measures every H and the true b directly. Use steps 3–5 with $`u=b/H`$ on all six baselines. This removes the side determinant condition. It still requires the other nondegeneracy assumptions.

The [reference implementation](../verification/reconstruct.py) tests both inversions, including the collinear case. Small determinants, weak visibility, small full-load probability and small differences of tangents amplify sampling noise. The [independent-model rates](rates.md) do not automatically apply here. A finite-data fit should report its uncertainty, check the redundant equations and test held-out settings. Rounding unphysical probabilities to zero can hide a model violation.
