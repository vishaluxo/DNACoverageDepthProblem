# Average/Best ratio (original concept): average Check 2 value over all codes of a class [n,k]_q divided by
# the smallest one; the code with the smallest value (best code) is described by describe_code.
# Uses compute_E_tau_stable (Check 2, optimized) from 04_check2_exact_expectation.sage.
from sage.combinat.q_analogues import q_binomial

# The 38 settings (m, l), as in fast_noisy_jump.sage
SETTINGS = [(1,0),(3,1),(4,1),(5,1),(5,2),(6,1),(6,2),(7,1),(7,2),(7,3),(8,1),(8,2),(8,3),(9,1),(9,2),(9,3),(9,4),
            (10,1),(10,2),(10,3),(10,4),(11,1),(11,2),(11,3),(11,4),(11,5),(12,1),(12,2),(12,3),(12,4),(12,5),
            (13,1),(13,2),(13,3),(13,4),(13,5),(13,6),(14,1)]

_we_cache = {}        # cleared by avg_best_result_generation together with the visibility caches
_theta_cache = {}


#Avg/Best ratio testing for all codes of a given (n,k,q) and all settings (m,l)
import numpy as np
from collections import Counter


def describe_code(G, q):
    """Structure of a generator matrix: d, weight distribution, columns, family."""
    k, n = G.nrows(), G.ncols()
    C = LinearCode(G)
    d = C.minimum_distance()
    wd = tuple(C.weight_distribution())

    # columns up to scalar multiples (= projective points)
    cols = G.columns()
    zero_cols = sum(1 for c in cols if c.is_zero())
    norm = []
    for c in cols:
        if not c.is_zero():
            piv = next(x for x in c if x != 0)
            norm.append(tuple(c / piv))
    mult = Counter(norm)
    repeated = sum(v - 1 for v in mult.values())        # columns that repeat another up to a scalar
    projective = (zero_cols == 0 and repeated == 0)

    family = []
    if d == n - k + 1:
        family.append("MDS")
    if projective and n == (q**k - 1) // (q - 1):
        family.append("simplex")
    r = n - k
    if r >= 2:
        H = C.parity_check_matrix()
        hcols = [h for h in H.columns() if not h.is_zero()]
        hnorm = Counter(tuple(h / next(x for x in h if x != 0)) for h in hcols)
        if len(hcols) == n and max(hnorm.values()) == 1 and n == (q**r - 1) // (q - 1):
            family.append("Hamming")

    signature = (d, wd, zero_cols, tuple(sorted(mult.values())))
    return dict(d=d, wd=wd, zero_cols=zero_cols, repeated=repeated,
                projective=projective, family=family or ["none"], signature=signature)



# nkq=[(5,3,2),(6,2,2),(6,3,2),(6,4,2),(7,3,2),(8,3,2),(6,3,3),(5,2,5)]
nkq=[(8,3,2)] #8,3,2 have to be done

def avg_best_result_generation(n,k,q, SETTINGS=SETTINGS):
    _vis_cache.clear()
    _visT_cache.clear()
    _we_cache.clear()
    _theta_cache.clear()
    Fq = GF(q)
    total_codes = int(q_binomial(n, k, q))            # 33,880

    # all generator matrices, in memory
    V = VectorSpace(Fq, n)
    gens = [W.basis_matrix() for W in V.subspaces(k)]
    assert len(gens) == total_codes
    print(f"\n\nn:{n}, k:{k}, q:{q} - codes: {len(gens)}")

    summary = []
    best_signatures = []
    for (mm, ll) in SETTINGS:
        m, l = mm, ll
        values = np.full(total_codes, np.nan)
        for i, G in enumerate(gens):
            values[i] = float(compute_E_tau_stable(G, mm, ll))
        assert not np.isnan(values).any()

        average = float(values.mean())
        best_i = int(values.argmin()); best = float(values[best_i])

        # all codes that reach the minimum (up to floating-point error)
        ties = np.where(values <= best * (1 + 1e-9))[0]
        tie_sigs = Counter(describe_code(gens[int(j)], q)["signature"] for j in ties)
        info = describe_code(gens[best_i], q)
        best_signatures.append(info["signature"])

        print(f"({mm},{ll})  Average={average:.8g}  Best={best:.8g}  ratio={average/best:.8g}")
        print(f"   best code (index {best_i}):")
        print(gens[best_i])
        print(f"   d={info['d']}  weight distribution={info['wd']}")
        print(f"   zero columns={info['zero_cols']}  repeated columns={info['repeated']}  "
              f"projective={info['projective']}  family={info['family']}")
        print(f"   {len(ties)} codes reach the minimum, {len(tie_sigs)} different structure(s) among them")

        best_str = ";".join(" ".join(str(x) for x in row) for row in gens[best_i].rows())
        summary.append((mm, ll, total_codes, average, best, average / best, best_i,
                        best_str, info["d"], "/".join(info["family"]), len(ties), len(tie_sigs)))

    same = len(set(best_signatures)) == 1
    print(f"\nSame best structure at all settings: {same}")

    import csv
    with open(f"avg_best_n{n}k{k}q{q}_all38.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["m", "l", "codes", "Average", "Best", "Average/Best", "Best index",
                    "Best G (rows)", "d", "family", "ties", "tie structures"])
        w.writerows(summary)

