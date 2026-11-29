# Noiseless estimate: direct simulation compared with the closed formulas (thesis Section 5.1)
load("load_all.sage")

trials = 30000
examples = [
    ("MDS [4,2,3]_3",      gmmds1,     mds_expreadcheck(4, 2, 3)),
    ("MDS [8,4,5]_7",      gmmds2,     mds_expreadcheck(8, 4, 7)),
    ("Simplex [7,3,4]_2",  gmsimplex,  simplex_code(7, 3, 2)),
    ("Hamming [7,4,3]_2",  gmhamming1, hamming_code(2, 3)),
]
for name, G, formula in examples:
    sim = float(compute_estimate(G, trials))
    print(f"{name:20s} simulated {sim:.5f}   formula {formula:.5f}   error {abs(sim - formula) / formula * 100:.3f} %")
