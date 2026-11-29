# Both versions read the global m and l (settings.sage); the result is in clusters (times m for reads)
import math
import numpy as np


# Noisy estimate, one trial (original concept): draw clusters of m columns until (1) rank k is reached
# and (2) every non-zero codeword has weight >= 2l+1 on at least one cluster
def noisy_case(gmatrix, trials=50000):
    columns_collected=[]
    k=gmatrix.nrows()
    n=gmatrix.ncols()
    F=gmatrix.base_ring()
    cols=gmatrix.columns()
    clusternum=0
    while True:
        clusternum+=1
        for i in range(m):
            columns_collected.append(cols[randint(0, n-1)])
        M= matrix(F, columns_collected).transpose()

        if M.rank() == k:                          # condition 1
            maxes = []
            for cw in M.row_space():
                if cw.is_zero():                   # skip all-zero codeword
                    continue
                nn = []
                for c in range(clusternum):
                    piece = cw[(c*m):((c+1)*m)]
                    nn.append(piece.hamming_weight())
                maxes.append(max(nn))              # max over clusters, per codeword
            answer = min(maxes)                    # min over nonzero codewords

            if answer >= (2*l + 1):                # condition 2
                return clusternum


# Noisy estimate (original concept): average number of clusters over many trials
def compute_estimate_noisy(gmatrix, trials=1000):
    total=sum(noisy_case(gmatrix) for _ in range(trials))
    estimate=total/trials
    return estimate


# Noisy estimate (optimized): same process, tracked per projective point with the visibility table.
# All trials advance together; once the points left in a trial are rare, the clusters that separate
# nothing are skipped in one geometric step, so the time no longer grows with the estimate.
def _theta_vec(visT, n, mm, ll):
    w = visT.sum(axis=0).astype(np.int64)                     # weight of every point
    thr = int(2*ll + 1); mm = int(mm); n = int(n)
    thw, tb = {}, {}
    for x in np.unique(w).tolist():
        q = float(x) / n
        ks = np.arange(thr, mm + 1)
        pk = np.array([math.comb(mm, int(kk)) * q**int(kk) * (1.0 - q)**(mm - int(kk)) for kk in ks])
        thw[int(x)] = float(pk.sum())
        tb[int(x)] = (ks, pk / pk.sum())
    th = np.array([thw[int(x)] for x in w.tolist()], dtype=np.float64)
    return w, th, tb

def compute_estimate_noisy_fast(gmatrix, trials=35000, chunk=5000, lam_switch=0.5):
    visT, n = _get_visT(gmatrix)
    n = int(n); N = int(visT.shape[1]); thr = int(2*l + 1); mm_ = int(m)
    trials = int(trials); chunk = int(chunk); lam_switch = float(lam_switch)
    if thr > mm_:
        raise ValueError(f"(m,l)=({m},{l}) invalid: 2l+1 > m, the process never terminates")
    visf = visT.astype(np.float32)
    w, th, tb = _theta_vec(visT, n, mm_, int(l))
    supp = [np.flatnonzero(visT[:, u]) for u in range(N)]
    comp = [np.flatnonzero(visT[:, u] == 0) for u in range(N)]
    total = 0.0
    for start in range(0, trials, chunk):
        B = min(chunk, trials - start)
        sep = np.zeros((B, N), dtype=bool)
        rem = np.full(B, N, dtype=np.int64)
        active = np.arange(B)
        alive = np.arange(N)
        count = 0
        while active.size:
            # phase 1: one cluster for every active trial
            count += 1
            BA = int(active.size)
            Z = _rng.integers(0, n, size=(BA, mm_))
            Cnt = np.bincount((Z + n*np.arange(BA)[:, None]).ravel(),
                              minlength=BA*n).reshape(BA, n).astype(np.float32)
            hits = Cnt @ visf[:, alive]
            sub = sep[np.ix_(active, alive)]
            new = (hits >= thr) & ~sub
            sep[np.ix_(active, alive)] = sub | new
            rem[active] -= new.sum(axis=1)
            fin = rem[active] == 0
            total += float(count) * float(fin.sum())
            # phase 2: finish the trials whose remaining points are rare
            lam = (~sep[np.ix_(active, alive)]).astype(np.float64) @ th[alive]
            jmp = (~fin) & (lam <= lam_switch)
            for t in active[jmp].tolist():
                left = np.flatnonzero(~sep[t]); cl = float(count)
                while left.size:
                    pu = th[left]; L = float(pu.sum())
                    cl += float(_rng.geometric(min(L, 1.0)))              # clusters to the next candidate
                    u = int(left[_rng.choice(left.size, p=pu / L)])
                    ks, pk = tb[int(w[u])]
                    K = int(_rng.choice(ks, p=pk))
                    cols = _rng.choice(supp[u], K)
                    if mm_ - K > 0:
                        cols = np.concatenate([cols, _rng.choice(comp[u], mm_ - K)])
                    cnt = np.bincount(cols, minlength=n)
                    hitset = left[(cnt @ visT[:, left]) >= thr]
                    if _rng.random() < 1.0 / hitset.size:                 # accept the candidate
                        left = np.setdiff1d(left, hitset, assume_unique=True)
                total += cl
            active = active[~(fin | jmp)]
            if active.size:
                alive = alive[~sep[np.ix_(active, alive)].all(axis=0)]
    return float(total) / float(trials)
