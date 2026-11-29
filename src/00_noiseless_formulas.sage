# Noiseless estimate from the closed formulas (formula values)

# Harmonic number H_m
def harmonic(m):
	return sum(1/i for i in range(1,m+1))
	


# MDS [n,k,n-k+1]_q (needs q >= n-1): n (H_n - H_{n-k})
def mds_expreadcheck(n,k,q):
	if q<(n-1):
		raise ValueError(
			f"No [{n},{k}]_{q} MDS Code expected (need q >= n-1);"
            	"this value is only the lower bound, not attained."
		)
	return float(QQ(n)*(harmonic(n)-harmonic(n-k)))
	
# Same MDS formula from n and k only, as a sum: sum_{i=0}^{k-1} n/(n-i)
def mds_expected_reads_normal(n,k):
	if not(n>=k>=2):
		raise ValueError("need 2 <= k <= n")
	return sum(QQ(n)/(n-i) for i in range(k))
	
# Simplex code, n = (q^k-1)/(q-1): k + sum_{i=1}^{k} (q^(i-1)-1)/(q^k-q^(i-1))
def simplex_code(n,k,q):
	exp_val=k
	if (n==(((q^k)-1)/(q-1))):
		for i in range(1,k+1):
			exp_val+=(QQ((q^(i-1))-1)/((q^k)-(q^(i-1))))
		return float(exp_val)
	else:
		raise ValueError("n must equal (q^k -1)/(q-1)")
		
		
		
# Hamming code of redundancy r: n H_n - sum_{l=1}^{r} prod_{i<l}((q^r-q^i)/(q-1)) / (l! C(n-1,n-l))
def hamming_code(q,r):
	if r<2:
		raise ValueError("need r>=2")
	
	n=(((q^r)-1)/(q-1))
	total=QQ(n)*harmonic(n)
	
	for l in range(1,r+1):
		prodval=prod(QQ(q^r-q^i)/QQ(q-1) for i in range(l)) / factorial(l)
		total-= (prodval / binomial (n-1, n-l))
	return float(total)

