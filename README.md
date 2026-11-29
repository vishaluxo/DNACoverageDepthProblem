# Coverage depth of DNA-based data storage

SageMath code for computing the noiseless and noisy coverage depth of linear codes.

## Files

| File | Content |
|---|---|
| `load_all.sage` | loads all files below in order |
| `src/settings.sage` | the 38 settings `(m, l)` and the globals `m`, `l`, `T` |
| `src/visibility.sage` | helper for the optimized versions |
| `src/00_noiseless_formulas.sage` | noiseless formulas for MDS, simplex and Hamming codes |
| `src/01_noiseless_estimate.sage` | noiseless estimate (simulation) |
| `src/02_noisy_estimate.sage` | noisy estimate (simulation), original and optimized |
| `src/03_check1_upper_bound.sage` | Check 1 |
| `src/04_check2_exact_expectation.sage` | Check 2, original and optimized |
| `src/05_function_piecewise_lagrange.sage` | function creation, piecewise Lagrange interpolation |
| `src/06_function_pchip.sage` | function creation, PCHIP per code family |
| `src/07_average_best_ratio.sage` | Average/Best ratio and best code of a class |
| `src/code_examples.sage` | generator matrices of the code examples |
| `examples/` | scripts that run each part |

## Requirements

- SageMath 10.x
- Python packages in Sage's Python: `numpy`, `scipy`, `komm`, and optionally `numba`

```bash
sage -pip install -r requirements.txt
```

## How to run

Run from the repository root.

```bash
sage examples/run_noiseless.sage           # noiseless estimate against the formulas
sage examples/run_noisy_and_checks.sage    # noisy estimate, Check 1 and Check 2 for one code
sage examples/run_function_lagrange.sage   # piecewise Lagrange function
sage examples/run_function_pchip.sage      # PCHIP function (collects family_data.csv first)
sage examples/run_average_best.sage        # Average/Best ratio of a class
```

Or in an interactive Sage session:

```python
load("load_all.sage")
m, l, T = 5, 1, 3                              # globals used by the noisy estimate and Check 1
compute_estimate(gmsimplex, 30000)             # noiseless estimate (reads)
compute_estimate_noisy(gmsimplex, 10000)       # noisy estimate (clusters)
compute_estimate_noisy_fast(gmsimplex, 10000)  # noisy estimate, optimized (clusters)
check_validity_noisy_one(gmsimplex)            # Check 1, Bound(T) (clusters)
compute_E_tau(gmsimplex, 5, 1)[0]              # Check 2 (clusters)
compute_E_tau_stable(gmsimplex, 5, 1)          # Check 2, optimized (clusters)
F(6.0, 5, 1)                                   # piecewise Lagrange function (reads)
avg_best_result_generation(5, 3, 2)            # Average/Best ratio of the class [5,3]_2
```

Notes:

- Set the globals `m`, `l` and `T` before calling the noisy estimate and Check 1. The other functions take `m` and `l` as arguments.
- The noisy estimate and Check 2 return clusters. Multiply by `m` for reads.
- `avg_best_result_generation` writes one CSV file per class.
