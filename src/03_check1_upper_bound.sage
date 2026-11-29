# Check 1 computation (original concept): Bound(T) = T + 1/(q-1) sum_w A_w (1-theta_w)^T / theta_w,
# with theta_w = P(Bin(m, w/n) >= 2l+1); reads the global m, l and T, result in clusters
def check_validity_noisy_one(gmatrix):
    n=gmatrix.ncols()
    k=gmatrix.nrows()
    F=gmatrix.base_ring()
    we={i:0 for i in range(0,n+1)}
    C_space=gmatrix.row_space().list()
    for i in range(0,n+1):
        swe=0
        for cw in C_space:
            if cw.hamming_weight()==i:
                swe+=1
        we[i]=swe
    print(f"\nWeight enumerator of the code:\n{we}\n")
    sumweightenum=sum(we.values())
    if sumweightenum==F.order()**k:
        print("Weight enumerator is valid, sum of weights equals the size of the code:",sumweightenum)
    else:
        print("Weight enumerator is invalid, sum of weights does not equal the size of the code:",sumweightenum)


    d = min(i for i in we if i > 0 and we[i] > 0)
    print("Minimum distance d =", d)

    thetae={w:0 for w in range(d,n+1)}
    for w in range(d,n+1):
        sumtheta=0
        p=w/n
        threshold=((2*l)+1)
        for i in range(threshold,m+1):
            sumtheta+=(binomial(m,i)*(p**i)*((1-p)**(m-i)))
        thetae[w]=sumtheta

    print("\n",thetae)


    finalupperboundcheckval= T + ((1/(F.order()-1)) * sum((we[w]*((1-thetae[w])**T))/thetae[w] for w in range(d,n+1)))
    return finalupperboundcheckval
