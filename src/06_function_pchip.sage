# Function creation, approach 2 (original concept): one PCHIP function per group of a code family
# (simplex, MDS, Hamming), continued by a straight line beyond the largest code of the group.
#   collect(family)                   simulates the data points (x, y) into src/family_data.csv
#   F_pchip(family, q, k, m, l, x)    noisy estimate (reads) of a code of the family
#   test_F(family, ...)               leave-one-out test of one group
import csv, os, time
import numpy as np
from scipy.interpolate import PchipInterpolator

# ---------------------------------------------------------------- 1. code examples
# Code examples of the three families; a group ("series") is a set of codes of one family sharing one parameter
def _simplex(q, k):  return codes.HammingCode(GF(q), k).parity_check_matrix()     # columns = all points of P^(k-1)
def _hamming(q, r):  return codes.HammingCode(GF(q), r).generator_matrix()
def _mds(q, n, k):
    if n == k + 1 and q == 2:                                       # binary parity-check code [k+1, k, 2]_2
        return codes.ParityCheckCode(GF(2), k).generator_matrix()
    if n <= q:                                                      # Reed-Solomon [n, k, n-k+1]_q
        return codes.GeneralizedReedSolomonCode(GF(q).list()[:n], k).generator_matrix()
    F_ = GF(q)                                                      # n = q+1: doubly-extended RS
    return matrix(F_, [[a**i for a in F_.list()] + [1 if i == k - 1 else 0] for i in range(k)])

SIMPLEX_K    = {2: range(2, 13), 3: range(2, 10), 4: range(2, 9), 5: range(2, 8)}     # field q -> k values
SIMPLEX_K2_Q = [2, 3, 4, 5, 7, 8, 11, 13, 17, 19, 23, 31, 47, 127, 251]
MDS_N = {2: [3, 4, 5, 6, 7, 8, 9, 10, 12, 14, 17, 20, 24, 32, 48, 64, 128, 252],          # k -> lengths n
         3: [4, 5, 6, 7, 8, 9, 10, 12, 14, 18, 24, 32, 48],
         4: [5, 6, 7, 8, 9, 10, 12, 14, 18, 24, 32],
         5: [6, 7, 8, 9, 10, 12, 13, 14, 18]}
MDS_Q = {(6, 2): 7, (8, 2): 11}                     # fields of the 41-code examples [6,2,5]_7 and [8,2,7]_11
def _mds_q(n, k): return MDS_Q.get((n, k), 2 if n == k + 1 else next_prime(n - 2))
HAMMING_R2_Q = [2, 3, 4, 5, 7, 8]
HAMMING_Q2_R = [2, 3, 4]

FAMILIES = {
    "simplex": [(f"q{q}", f"Simplex [{(q**k - 1) // (q - 1)},{k},{q**(k - 1)}]_{q}", _simplex(q, k))
                for q, ks in SIMPLEX_K.items() for k in ks] +
               [("k2", f"Simplex [{q + 1},2,{q}]_{q}", _simplex(q, 2)) for q in SIMPLEX_K2_Q],
    "mds":     [(f"k{k}", f"MDS [{n},{k},{n - k + 1}]_{_mds_q(n, k)}", _mds(_mds_q(n, k), n, k))
                for k, ns in MDS_N.items() for n in ns],
    "hamming": [("r2", f"Hamming [{q + 1},{q - 1},3]_{q}", _hamming(q, 2)) for q in HAMMING_R2_Q] +
               [("q2", f"Hamming [{2**r - 1},{2**r - 1 - r},3]_2", _hamming(2, r)) for r in HAMMING_Q2_R],
}
SETTINGS = [(1, 0)] + [(a, b) for a in range(3, 14) for b in range(1, (a - 1) // 2 + 1)] + [(14, 1)]

# ---------------------------------------------------------------- noiseless x (formula where known)
def noiseless_x(fam, G):
    q, k, n = G.base_ring().order(), G.nrows(), G.ncols()
    H = lambda t: sum(1.0 / i for i in range(1, t + 1))
    if fam == "simplex":
        return float(sum(QQ(n) / (n - (q**i - 1) // (q - 1)) for i in range(k)))
    if fam == "mds" or k == n - 2:                     # Hamming r = 2 codes are MDS
        return n * (H(n) - H(n - k))
    return float(compute_estimate(G, trials=100000))   # other Hamming codes: your simulation

# ---------------------------------------------------------------- fast noisy simulation (no Check 2)
exec('''
try:
    from numba import njit
except ImportError:
    njit = lambda f: f
@njit
def _sim_numba(visT, m, thr, trials, seed):
    np.random.seed(seed)
    n = visT.shape[0]; N = visT.shape[1]
    out = np.empty(trials); unsat = np.empty(N, np.int64); Z = np.empty(m, np.int64)
    for tr in range(trials):
        for u in range(N):
            unsat[u] = u
        r = N; t = 0
        while r > 0:                          # one cluster per loop
            t += 1
            for i in range(m):
                Z[i] = np.random.randint(n)
            w = 0
            for idx in range(r):              # only directions not yet separated
                u = unsat[idx]; c = 0
                for i in range(m):
                    c += visT[Z[i], u]
                if c < thr:
                    unsat[w] = u; w += 1
            r = w
        out[tr] = t
    return out
''', globals())

def visibility_table(G, chunk_bytes=int(5e7)):
    """uint8 array (n, N): 1 iff column j is not in the hyperplane of point u"""
    F = G.base_ring(); k = int(G.nrows()); n = int(G.ncols())
    elems = F.list(); idx = {e: i for i, e in enumerate(elems)}; zero = idx[F(0)]
    ADD = np.array([[idx[a + b] for b in elems] for a in elems], dtype=np.int64)
    MUL = np.array([[idx[a * b] for b in elems] for a in elems], dtype=np.int64)
    Pn = np.array([[idx[a] for a in list(p)] for p in ProjectiveSpace(k - 1, F).rational_points()], dtype=np.int64)
    Gn = np.array([[idx[a] for a in r] for r in G.rows()], dtype=np.int64)
    N = int(Pn.shape[0])
    V = np.empty((n, N), dtype=np.uint8)
    step = max(1, int(chunk_bytes) // (8 * N))
    for j0 in range(0, n, step):
        j1 = min(n, j0 + step)
        acc = np.full((N, j1 - j0), zero, dtype=np.int64)
        for i in range(k):                                    # acc = sum_i P[:, i] * G[i, j0:j1]
            acc = ADD[acc, MUL[Pn[:, i][:, None], Gn[i, j0:j1][None, :]]]
        V[j0:j1, :] = (acc != zero).T
    return V

def noisy_reads(V, mm, ll, seconds=10, min_trials=50, max_trials=20000):
    """noisy estimate in reads; trials adapted so one call takes about `seconds`"""
    mm, thr = int(mm), int(2 * ll + 1)
    # every number passed to _sim_numba must be a plain Python int (Sage turns literals into Integer)
    t0 = time.time(); _sim_numba(V, mm, thr, int(3), int(0)); per = max(float(time.time() - t0) / 3, 1e-7)
    T = int(min(int(max_trials), max(int(min_trials), float(seconds) / per)))
    return mm * float(_sim_numba(V, mm, thr, T, int(12345)).mean())

# ---------------------------------------------------------------- 2. collect data
def estimated_clusters(fam, G, mm, ll):
    """Rough number of clusters ONE trial needs, from the lowest-weight codewords:
       p = P(Bin(m, d/n) >= 2l+1) is the chance one cluster separates such a direction,
       about (ln N + 0.58)/(-ln(1-p)) clusters are needed.  Used only to skip hopeless cells."""
    from math import comb, log
    q, k, n = int(G.base_ring().order()), int(G.nrows()), int(G.ncols())
    d = q**(k - 1) if fam == "simplex" else (n - k + 1 if fam == "mds" else 3)   # Hamming: d = 3
    N = (q**k - 1) // (q - 1); f = float(d) / n; mm, ll = int(mm), int(ll)
    p = sum(comb(mm, i) * f**i * (1 - f)**(mm - i) for i in range(2 * ll + 1, mm + 1))
    if p <= 0: return float("inf")
    if p >= 1: return 1.0
    return (log(N) + 0.58) / (-log(1 - p))

def collect(fam, settings=SETTINGS, path="src/family_data.csv", seconds_per_cell=10, use_own=False, trials=20000,
            max_clusters=2e5, max_work=2e9):
    """use_own=True: use your compute_estimate_noisy instead of the fast simulation (much slower).
    A cell is skipped (written with empty y) if one trial needs more than max_clusters clusters
    or more than max_work elementary checks (clusters x m x N); about 1e9 checks = 1 s per trial."""
    global m, l
    done, x_known = set(), {}
    if os.path.exists(path):
        for r in csv.DictReader(open(path)):
            done.add((r["series"], r["code"], r["m"], r["l"]))     # series too: the same code may sit in two series
            x_known.setdefault(r["code"], float(r["x"]))           # reuse x, so a re-run gives the SAME x
    new = not os.path.exists(path)
    with open(path, "a", newline="") as fh:
        w = csv.writer(fh)
        if new: w.writerow(["family", "series", "code", "x", "m", "l", "y"])
        for series, name, G in FAMILIES[fam]:
            todo = [s for s in settings if (series, name, str(s[0]), str(s[1])) not in done]
            if not todo: continue
            t_code = time.time(); x = x_known.get(name) or noiseless_x(fam, G)
            V = None if use_own else visibility_table(G)
            for (mm, ll) in todo:
                est = estimated_clusters(fam, G, mm, ll)
                q_ = int(G.base_ring().order()); N_ = (q_**int(G.nrows()) - 1) // (q_ - 1)
                if (mm, ll) == (1, 0):
                    y = x
                elif est > max_clusters or est * mm * N_ > max_work:
                    print(f"  skip {name} ({mm},{ll}): about {est:.2g} clusters, {est*mm*N_:.2g} checks per trial")
                    y = ""
                elif use_own:
                    m, l = mm, ll
                    y = mm * float(compute_estimate_noisy(G, trials=trials))
                else:
                    y = noisy_reads(V, mm, ll, seconds=seconds_per_cell)
                w.writerow([fam, series, name, x, mm, ll, y]); fh.flush()
            print(f"done {name}  x = {x:.4f}  ({time.time() - t_code:.0f} s)")

# ---------------------------------------------------------------- 3. the function
_DATA = {}
def _load(path):
    if path not in _DATA:
        rows = list(csv.DictReader(open(path)))
        x_of = {}                                      # one x per code (first row wins): a code that was
        for r in rows:                                 # simulated twice stays ONE point on the curve
            x_of.setdefault(r["code"], float(r["x"]))
        d = {}
        for r in rows:
            if not r["y"]: continue                    # skipped cells
            key = (r["family"], r["series"], int(r["m"]), int(r["l"]))
            d.setdefault(key, {}).setdefault(r["code"], []).append(float(r["y"]))
        _DATA[path] = {key: sorted((x_of[c], sum(ys) / len(ys)) for c, ys in codes.items())   # repeats: y averaged
                       for key, codes in d.items()}
    return _DATA[path]

def _pick_series(fam, x, q, series, path):
    """Which curve of the family to use when only (fam, x, m, l) are given:
       simplex -> GF(2);  hamming -> r = 2;  mds -> the dimension k whose x range contains x.
       Raises a clear error when the curve cannot be decided (and lists the possible curves)."""
    if series: return series
    if q: return f"q{q}"
    if fam == "simplex": return "q2"
    if fam == "hamming": return "r2"
    ranges = {k[1]: (v[0][0], v[-1][0]) for k, v in _load(path).items() if k[0] == fam and k[2:] == (1, 0)}
    fit = [s for s, (a, b) in sorted(ranges.items()) if a <= x <= b]
    if len(fit) == 1: return fit[0]
    opts = ", ".join(f'series="{s}" (x {a:.2f} to {b:.2f})' for s, (a, b) in sorted(ranges.items()))
    if fit:
        raise ValueError(f"x = {x} lies on more than one {fam} curve ({', '.join(fit)}); give the dimension, "
                         f"e.g. F_ml(\"{fam}\", {x}, m, l, series=\"{fit[0]}\").  Curves: {opts}")
    raise ValueError(f"no {fam} curve contains x = {x}; give series= to extrapolate one of: {opts}")

def F_ml(fam, x, m_, l_, q=None, series=None, path="src/family_data.csv", n_tail=4, exclude=()):
    """noisy estimate (reads) for a code of family `fam` with noiseless estimate x at setting (m_, l_).
    q / series are optional: without them simplex uses GF(2), hamming r = 2, and mds picks k from x."""
    x, m_, l_ = float(x), int(m_), int(l_)
    if (m_, l_) == (1, 0): return x
    series = _pick_series(fam, x, q, series, path)
    if (fam, series, m_, l_) not in _load(path):
        have = sorted({k[1] for k in _load(path) if k[0] == fam})
        raise ValueError(f"no data for {fam} curve '{series}' at (m,l) = ({m_},{l_}). "
                         f"Curves for {fam}: {have}; (m,l) must be one of the 38 settings.")
    pts = [p for p in _load(path)[(fam, series, m_, l_)] if p[0] not in exclude]
    xs = np.array([p[0] for p in pts]); ys = np.array([p[1] for p in pts])
    logy = fam in ("mds", "hamming")                   # MDS/Hamming grow ~exponentially in x
    if logy: ys = np.log(ys)
    if x <= xs[0]:    y = ys[0]                                            # below the smallest code
    elif x <= xs[-1]: y = float(PchipInterpolator(xs, ys)(x))              # inside: PCHIP spline
    else:                                                                  # beyond: straight line
        t = min(n_tail, len(xs)); y = ys[-1] + np.polyfit(xs[-t:], ys[-t:], 1)[0] * (x - xs[-1])
    return max(float(m_), float(np.exp(y) if logy else y))

# ---------------------------------------------------------------- 4. tests of F
def test_F(fam, q=None, series=None, x_train_max=None, path="src/family_data.csv"):
    """leave-one-out (inside the data) and, if x_train_max is given, extrapolation beyond it"""
    _DATA.pop(path, None)                              # re-read the CSV (new rows from collect)
    series = series or (f"q{q}" if q else "r2")
    data = {k[2:]: v for k, v in _load(path).items() if k[0] == fam and k[1] == series and k[2:] != (1, 0)}
    def report(title, errs):
        if not errs: print(title, ": nothing to test"); return
        e = np.array([a for a, _ in errs]); worst = max(errs)
        print(f"{title}: median {np.median(e):.2f}%  90th pct {np.percentile(e, 90):.2f}%  max {e.max():.1f}% at {worst[1]}")
    loo = [(abs(F_ml(fam, x, *s, series=series, path=path, exclude=(x,)) - y) / y * 100, s)
           for s, pts in data.items() for x, y in pts[1:-1]]
    report(f"{fam} {series} leave-one-out", loo)
    if x_train_max is not None:
        ext = []
        for s, pts in data.items():
            test = tuple(x for x, y in pts if x > x_train_max)
            ext += [(abs(F_ml(fam, x, *s, series=series, path=path, exclude=test) - y) / y * 100, s)
                    for x, y in pts if x > x_train_max]
        report(f"{fam} {series} extrapolation beyond x = {x_train_max}", ext)

def _hamming_r(q, k):
    """redundancy r of the Hamming code with field q and dimension k"""
    for r in range(2, 40):
        n = (q**r - 1) // (q - 1)
        if n - r == k: return r
        if n - r > k: break
    raise ValueError(f"no Hamming code over GF({q}) has dimension k = {k}")

def F_pchip(fam, q, k, m_, l_, x=None, path="src/family_data.csv"):
    """noisy estimate (reads) from q, k, the setting (m_, l_) and the noiseless estimate x.
    x may be left out for simplex codes and for Hamming codes with r = 2 (formula value)."""
    q, k = int(q), int(k)
    have = {key[1] for key in _load(path) if key[0] == fam}
    if fam == "simplex":
        series = f"q{q}" if f"q{q}" in have else ("k2" if k == 2 else None)
        if x is None:
            n = (q**k - 1) // (q - 1)
            x = float(sum(QQ(n) / (n - (q**i - 1) // (q - 1)) for i in range(k)))
    elif fam == "mds":
        series = f"k{k}" if f"k{k}" in have else None
    elif fam == "hamming":
        r = _hamming_r(q, k)
        series = "r2" if r == 2 else ("q2" if q == 2 else None)
        if x is None and r == 2:
            n = q + 1
            x = n * sum(1.0 / i for i in range(n - k + 1, n + 1))
    else:
        raise ValueError("family must be simplex, mds or hamming")
    if series is None:
        raise ValueError(f"no {fam} curve for q = {q}, k = {k}. Curves available: {sorted(have)}")
    if x is None:
        raise ValueError("give the noiseless estimate x for this code")
    return F_ml(fam, x, m_, l_, series=series, path=path)
