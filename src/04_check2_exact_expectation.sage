# Check 2 gives the exact noisy estimate in clusters, E[tau_empty], by dynamic programming over all
# subsets U of the projective points, from the full set (E = 0) down to the empty set
import itertools
import math
import numpy as np


# Check 2, probabilities p_R (original concept): share of the n^m ordered clusters that separate exactly R
def compute_all_pR(gmatrix, m, l):
    F = gmatrix.base_ring()
    k = gmatrix.nrows()
    n = gmatrix.ncols()
    cols = gmatrix.columns()
    threshold = 2*l + 1

    P = ProjectiveSpace(k-1, F)
    proj_points = [vector(F, list(pt)) for pt in P.rational_points()]

    outcome_counts = {}
    for Z in itertools.product(range(n), repeat=m):
        AZ = matrix(F, [cols[j] for j in Z]).transpose()
        Sep_Z = [u for u in proj_points if (u*AZ).hamming_weight() >= threshold]
        R = frozenset(tuple(u) for u in Sep_Z)
        outcome_counts[R] = outcome_counts.get(R, 0) + 1

    total = n**m
    return {R: c/total for R, c in outcome_counts.items()}, proj_points


# Check 2 computation (original concept): E[tau_U] = (1 + sum_{R not in U} p_R E[tau_{U u R}]) / (1 - sum_{R in U} p_R)
def compute_E_tau(gmatrix, m, l):
    p_R, proj_points = compute_all_pR(gmatrix, m, l)
    full_set = frozenset(tuple(u) for u in proj_points)
    N = len(proj_points)

    all_points = list(full_set)
    all_subsets = []
    for size in range(N+1):
        for combo in itertools.combinations(all_points, size):
            all_subsets.append(frozenset(combo))

    all_subsets.sort(key=len, reverse=True)          # decreasing |U|

    E = {}
    p_R={R: float(pr) for R, pr in p_R.items()}
    E[full_set] = 0.0

    for U in all_subsets:
        if U == full_set:
            continue
        num_sum = 0                                   # over R not contained in U
        den_sum = 0                                   # over R contained in U
        for R, pr in p_R.items():
            if R.issubset(U):
                den_sum += pr
            else:
                num_sum += pr * E[U | R]
        E[U] = (1 + num_sum) / (1 - den_sum)

    return E[frozenset()], E


# Check 2, probabilities p_R (optimized): clusters counted as multisets, each weighted by its number
# of orderings m!/prod(run lengths!), so C(n+m-1, m) instead of n^m clusters; same counts
def _pR_masks(gmatrix, mm, ll, block=100000):
    visT, n = _get_visT(gmatrix)
    N = int(visT.shape[1]); thr = int(2*ll + 1); mm = int(mm); n = int(n)
    if N > 62:
        raise ValueError(f"N={N} > 62: Check 2 is infeasible for this code (2**N states)")
    visT16 = visT.astype(np.int16)
    pow2 = (np.int64(1) << np.arange(N, dtype=np.int64))
    fact_m = math.factorial(int(mm))
    gen = itertools.combinations_with_replacement(range(int(n)), int(mm))
    acc = {}
    while True:
        flat = np.fromiter(itertools.chain.from_iterable(itertools.islice(gen, block)), dtype=np.int16)
        if flat.size == 0: break
        combos = flat.reshape(-1, int(mm))
        hits = visT16[combos].sum(axis=1, dtype=np.int16)
        masks = (hits >= thr).astype(np.int64) @ pow2
        rank = np.ones(combos.shape, dtype=np.int64)
        for i in range(1, int(mm)):
            same = combos[:, i] == combos[:, i-1]
            rank[:, i] = np.where(same, rank[:, i-1] + 1, 1)
        weight = fact_m // np.prod(rank, axis=1)
        order = np.argsort(masks, kind='stable')
        ms, ws = masks[order], weight[order]
        starts = np.concatenate((np.array([0], dtype=np.int64), np.flatnonzero(ms[1:] != ms[:-1]) + 1))
        sums = np.add.reduceat(ws, starts)
        for mk, s in zip(ms[starts].tolist(), sums.tolist()):
            acc[mk] = acc.get(mk, 0) + s
    return acc, N

def _pR_arrays(gmatrix, mm, ll):
    acc, N = _pR_masks(gmatrix, mm, ll)
    total = float(int(gmatrix.ncols())**int(mm))
    R = np.array(sorted(acc), dtype=np.int64)
    p = np.array([acc[int(r)] / total for r in R], dtype=np.float64)
    return R, p, int(N)

# only the subsets U reachable from the empty set are needed
def _reachable_states(R_masks, N):
    N = int(N)
    G = np.zeros(int(1) << N, dtype=np.int64)
    Rm = np.array(R_masks, dtype=np.int64)
    G[Rm] = Rm
    idx = np.arange(int(1) << N, dtype=np.int64)
    for b in range(N):
        has = ((idx >> b) & 1) == 1
        G[has] |= G[np.bitwise_xor(idx[has], np.int64(1) << np.int64(b))]
    return np.flatnonzero(G == idx).astype(np.int64)

# the denominator 1 - sum_{R in U} p_R is computed as sum_{R not in U} p_R, which avoids round-off
_STABLE_DP_SRC = """
def _dp_stable_nb(states_desc, R_arr, p_arr, E):
    K = R_arr.shape[0]
    for s in range(states_desc.shape[0]):
        U = states_desc[s]
        num = 0.0
        prog = 0.0
        for r in range(K):
            R = R_arr[r]
            if (R & U) != R:
                prog += p_arr[r]
                num += p_arr[r] * E[U | R]
        E[U] = (1.0 + num) / prog
"""

def _dp_stable_py(states_desc, R_arr, p_arr, E):
    for U in states_desc:
        prog = (R_arr & U) != R_arr
        E[U] = (1.0 + float(np.dot(p_arr[prog], E[U | R_arr[prog]]))) / float(p_arr[prog].sum())

_dp_stable = _dp_stable_py
try:
    from numba import njit
    _ns = {}
    exec(_STABLE_DP_SRC, {}, _ns)
    _dp_stable = njit(_ns["_dp_stable_nb"])
except Exception:
    _dp_stable = _dp_stable_py

# Check 2 computation (optimized): subsets as bitmasks, same recursion and same decreasing-|U| order
def compute_E_tau_stable(gmatrix, mm, ll):
    R, p, N = _pR_arrays(gmatrix, mm, ll)
    full = (1 << N) - 1
    states = _reachable_states(R.tolist(), N)
    states = states[states != full]
    pc = np.array([bin(int(x)).count('1') for x in states], dtype=np.int64)
    states_desc = np.ascontiguousarray(states[np.argsort(-pc, kind='stable')])
    E = np.zeros(1 << N, dtype=np.float64)
    try:
        _dp_stable(states_desc, R, p, E)
    except Exception:
        E[:] = 0.0
        _dp_stable_py(states_desc, R, p, E)
    return float(E[0])
