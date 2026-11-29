# Noisy estimate, Check 1 and Check 2 for one code, original and optimized versions
load("load_all.sage")

G = gmsimplex                       # Simplex [7,3,4]_2; any small code of code_examples.sage
trials_noisy = 10000

for (m, l) in [(1, 0), (3, 1), (5, 1), (5, 2)]:    # m and l are the globals read by 02 and 03
    noisy = float(compute_estimate_noisy(G, trials_noisy))             # original, clusters
    noisy_fast = float(compute_estimate_noisy_fast(G, trials_noisy))   # optimized, clusters

    # Check 1: the smallest bound with Bound(T) >= noisy estimate, T = 1..9
    bounds = []
    for T in range(1, 10):                                             # T is the global read by 03
        bounds.append((T, float(check_validity_noisy_one(G))))
    valid = [(b - noisy, T, b) for T, b in bounds if b >= noisy]
    T_opt, bound = (min(valid)[1], min(valid)[2]) if valid else (None, None)

    # Check 2: exact value, original and optimized
    exact = float(compute_E_tau(G, m, l)[0])
    exact_fast = compute_E_tau_stable(G, m, l)

    print(f"(m,l)=({m},{l})  noisy {noisy:.5f} / optimized {noisy_fast:.5f} clusters   "
          f"Check 1: T*={T_opt}, Bound/noisy={bound / noisy if bound else float('nan'):.4f}   "
          f"Check 2: exact {exact:.5f} / optimized {exact_fast:.5f}")
