# Noiseless estimate, one trial (original concept): draw columns of G until they have rank k
def one_trial(gmatrix):
    k=gmatrix.nrows()
    n=gmatrix.ncols()
    F=gmatrix.base_ring()
    cols=gmatrix.columns()
    column_collected=[]
    while True:
        column_collected.append(cols[randint(0, n - 1)])
        M = matrix(F, column_collected).transpose()
        if M.rank() == k:
            return len(column_collected)


# Noiseless estimate (original concept): average number of draws over many trials, in reads
def compute_estimate(gmatrix, trials=100000):
    total=sum(one_trial(gmatrix) for _ in range(trials))
    estimate=total/trials
    return estimate
