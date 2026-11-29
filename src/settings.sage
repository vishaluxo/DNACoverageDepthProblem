# The 38 settings (m, l): (1,0), all pairs with 3 <= m <= 13 and 1 <= l <= (m-1)/2, and (14,1)
SETTINGS = [(1, 0)] + [(a, b) for a in range(3, 14) for b in range(1, (a - 1) // 2 + 1)] + [(14, 1)]

# Global parameters read by the noisy estimate (m, l) and Check 1 (m, l, T)
m = 1
l = 0
T = 3
