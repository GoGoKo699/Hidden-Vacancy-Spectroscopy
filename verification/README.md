# Reproducing the calculations

Use CPython 3.10 or later, standard library only. Run from the repository root without `-O` or `PYTHONOPTIMIZE` so that assertions are enabled. The checks generate their own inputs. No experimental data are included.

```sh
python3 verification/check_hidden_vacancies.py
python3 verification/one_vacancy.py
python3 verification/test_score.py
python3 verification/reconstruct.py
python3 verification/pulse_check.py
```

## Which evidence supports each claim?

| File | Calculation | Expected result |
| --- | --- | --- |
| [Independent loading](check_hidden_vacancies.py) | Direct Born probabilities, total variation, marginals, independent inversion and an integer certificate | At 322 images the best error exceeds 0.050049. The 323-image score has error below 0.049916. |
| [Exactly three atoms](one_vacancy.py) | Exact 16-pattern table and convolution in two signed counts | Best error at 60 is about 0.051178. Score error at 61 is about 0.049825. |
| [Scorer tests](test_score.py) | Both sets of 16 patterns against the exact masses, ties and bad inputs | Three tests pass. |
| [Correlated loading](reconstruct.py) | Reconstruct known load masses, survival and all twelve bond comparisons from simulated distributions | All accepted examples agree within 1e−9. Only the 19-profile scan resolves the collinear example with these formulas. Both reject the single-vacancy example. |
| [Blockade sequence](pulse_check.py) | Propagate the driven amplitudes for both maps and every load and input | All 162 cases pass, with 1e−11 tolerance on boundary excitation norm, return amplitude error and coherence error. |

The two [decision certificates](../science/decision.md) use exact comparisons to 5%. The Born calculations, inversions, divergence examples and pulse propagation use floating point. The analytical [rate proofs](../science/rates.md) establish the scaling. A few printed divergences illustrate one family of hard cases.

## Score a fixed batch

Choose the preparation before collecting data. Save one line per trial, with four bits in site order **1, 2, 3, 4**. For example, `1101` means sites 1, 2 and 4 bright. Include all dark images. Use one command for the appropriate design.

```sh
python3 verification/score.py independent images323.txt
python3 verification/score.py one-vacancy images61.txt
```

The file argument is optional when using standard input. The [scorer](score.py) rejects malformed bit strings or the wrong sample count. It reports a signed total and picks A for positive or B for negative. A zero gives an explicitly labeled fair random choice. The rule assumes the [fixed setting](../science/square.md) and perfect survival. Optional stopping and screening out dark images change the error guarantee.

## Supply probability laws to the inverse

From the verification directory, import `profiles` and `recover` from `reconstruct`. Use `profiles(9)` or `profiles(19)` to get ordered lists of four offsets in radians. Form one row of 16 normalized image probabilities at each setting. Call `masses, survival, delta = recover(rows)`.

- Site 1 is bit 0 internally. A text image `1101` has index 11. Masses use the same indexing, with a set bit meaning loaded.
- Site indices in Python start at zero. The key `(j, i, k)` with i less than k gives the phase on ij minus that on kj in radians modulo a full turn.
- The code assumes [generic population data](../science/correlated.md). A 1e−12 guard rejects small denominators. This can reject a theoretically identifiable instance. Passing the guard does not validate the model or give a confidence interval for noisy frequencies.

The [square diagram](square.svg) is vector source. Its edge styles and labels encode the phase table in [the model](../science/square.md).
