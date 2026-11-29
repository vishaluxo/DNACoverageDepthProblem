# Function creation, approach 1: piecewise Lagrange interpolation (thesis Sections 4.6.1, 5.5.1)
load("load_all.sage")

# the 21 equations for one setting
equations(5, 1)

# noisy estimate (reads) predicted from a noiseless estimate x, at a setting (m, l)
print(F(6.41667, 5, 1))          # MDS [5,4,2]_2 at (5,1): table value 41.0305
print(F(6.0, 5, 1, "log"))       # the log variant

# test on a code that is not used to build F: simulate x and y, compare with F(x, m, l)
G = codes.HammingCode(GF(2), 2).dual_code().generator_matrix()   # [3,2,2]_2, not among the 40 codes
x = float(compute_estimate(G, 30000))
for (m, l) in [(3, 1), (5, 1), (6, 1)]:
    y = m * float(compute_estimate_noisy(G, 5000))                  # reads
    f = F(min(max(x, 2.0), 12.0), m, l)
    print(f"(m,l)=({m},{l})  x={x:.5f}  simulated y={y:.4f}  F={f:.4f}  relative error {abs(f - y) / y * 100:.2f} %")
