# Function creation, approach 2: PCHIP interpolation per code family
load("load_all.sage")

# 1. data points (x, y) of the codes, stored in src/family_data.csv (included in the repository).
#    Uncomment to simulate them again; rows already in the file are skipped.
# collect("simplex")
# collect("mds")
# collect("hamming")

# 2. noisy estimate (reads) from the family, q, k, the setting and the noiseless estimate x
print(F_pchip("simplex", 2, 4, 5, 1))          # simplex [15,4,8]_2 at (5,1), x from the formula
print(F_ml("mds", 3.5, 5, 1, series="k3"))      # MDS of dimension 3 with noiseless estimate 3.5
print(F_ml("hamming", 4.0, 5, 1))               # Hamming r = 2

# 3. leave-one-out test of one group
test_F("simplex", q=2)
