# Visibility table (used by the optimized noisy estimate and Check 2): entry [u][j] is 1 when the
# codeword of projective point u is non-zero at column j of G
import numpy as np

_rng = np.random.default_rng()

_vis_cache = {}
def _get_visibility(gmatrix):
    key = id(gmatrix)
    if key not in _vis_cache:
        F = gmatrix.base_ring(); k = gmatrix.nrows(); n = gmatrix.ncols()
        cols = gmatrix.columns()
        P = ProjectiveSpace(k-1, F)
        proj_points = [vector(F, list(pt)) for pt in P.rational_points()]
        vis = [[1 if u.dot_product(c) != 0 else 0 for c in cols] for u in proj_points]
        _vis_cache[key] = (vis, n)
    return _vis_cache[key]

_visT_cache = {}
def _get_visT(gmatrix):
    key = id(gmatrix)
    if key not in _visT_cache:
        vis, n = _get_visibility(gmatrix)
        _visT_cache[key] = (np.ascontiguousarray(np.array(vis, dtype=np.uint8).T), n)   # n x N
    return _visT_cache[key]
