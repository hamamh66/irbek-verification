"""IRBEK on random inconsistent Gaussian systems. H. Hamam.
For each size, 50 seeded runs from x0 = 0 until ||e|| <= 1e-6 ||x*||.
Reports error increases, the smallest realized fraction delta, the a priori
constant mu of the two-step theorem and the observed geometric two-step factor."""
import numpy as np
from numpy.linalg import norm, pinv, lstsq, eigvalsh

def kmeans(A, k, rng, it=50):
    C = A[rng.choice(len(A), k, replace=False)]
    for _ in range(it):
        lab = np.argmin(((A[:, None, :]-C[None])**2).sum(2), 1)
        C = np.array([A[lab == j].mean(0) if np.any(lab == j) else C[j] for j in range(k)])
    return [np.where(lab == j)[0] for j in range(k) if np.any(lab == j)]

def mu_constant(A, rows):
    U = np.array([A[r].mean(0)/norm(A[r].mean(0)) for r in rows])
    W = (1-np.abs(U@U.T))**2
    W[W.sum(1) == 0] = 1
    P = W/W.sum(1, keepdims=True)
    T = [A[r].T@A[r]/norm(A[r], 2)**2 for r in rows]
    L = P+P@P
    return min(eigvalsh(sum(w*t for w, t in zip(row, T)))[0] for row in L), W

def run(m, n, k, q, seed, tol=1e-6, cap=20000):
    rng = np.random.default_rng(seed)
    A = rng.standard_normal((m, n))
    b = A@rng.standard_normal(n)+0.5*rng.standard_normal(m)
    xstar = lstsq(A, b, rcond=None)[0]
    rows = kmeans(A, k, rng)
    cols = np.array_split(rng.permutation(n), q)
    mu, W = mu_constant(A, rows)
    x, z, nu = np.zeros(n), b.copy(), rng.integers(len(rows))
    errs, inc, dmin = [norm(xstar)**2], 0, 1.0
    for j in range(1, cap+1):
        C = A[:, cols[j % q]]
        z = z-C@(pinv(C)@z)
        w = W[nu]
        nu = rng.choice(len(rows), p=w/w.sum())
        B = A[rows[nu]]
        r = (b-z-A@x)[rows[nu]]
        g = B.T@r
        e0 = x-xstar
        if norm(g) > 1e-14:
            x = x+(r@r)/(g@g)*g
            Pe = B.T@lstsq(B.T, e0, rcond=None)[0]
            dmin = min(dmin, (Pe@Pe)/(e0@e0))
        e1 = x-xstar
        inc += (e1@e1) > (e0@e0)
        errs.append(e1@e1)
        if norm(e1) <= tol*norm(xstar):
            break
    two = (errs[-1]/errs[0])**(2/(len(errs)-1))
    relative_error = np.sqrt(errs[-1]/errs[0])
    if relative_error > tol:
        raise RuntimeError(f"Tolerance missed at seed {seed}")
    return inc, dmin, mu, two, len(errs)-1, relative_error

def reproduce():
    import csv
    records = []
    print("size        runs_with_increase  median_min_delta  smallest_delta  mu_median  1-mu/5  observed_two_step  steps")
    for m, n, k, q in [(200, 50, 4, 5), (500, 100, 8, 10), (1000, 200, 10, 10)]:
        R = np.array([run(m, n, k, q, s) for s in range(50)])
        for seed, (inc, delta, mu, factor, steps, error) in enumerate(R):
            records.append([m,n,k,q,seed,int(inc),delta,mu,1-mu/5,factor,int(steps),error])
        print(f"{m}x{n},k={k},q={q}  {int((R[:,0]>0).sum()):2d}/50  {np.median(R[:,1]):.1e}  {R[:,1].min():.1e}"
              f"  {np.median(R[:,2]):.3f}  {1-np.median(R[:,2])/5:.3f}  {np.median(R[:,3]):.3f}  {int(np.median(R[:,4]))}", flush=True)

    assert len(records) == 150
    assert sum(row[5] > 0 for row in records) == 49
    with open("runs.csv","w",newline="",encoding="utf-8") as stream:
        writer = csv.writer(stream,lineterminator="\n")
        writer.writerow("m n k q seed increases min_delta mu bound_coefficient observed_factor steps final_relative_error".split())
        writer.writerows(records)

if __name__ == "__main__":
    reproduce()
