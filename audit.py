"""Deterministic numerical checks of the two-step inequality. H. Hamam.
Run with Python 3 and NumPy. The checks illustrate the analytic proof."""
import numpy as np
from itertools import product
from numpy.linalg import norm, svd, pinv, eigvalsh

rng = np.random.default_rng(1729)
def audit(blocks):
    A = np.vstack(blocks)
    k = len(blocks)
    u = np.array([B.mean(0)/norm(B.mean(0)) for B in blocks])
    W = (1-np.abs(u@u.T))**2
    W[W < 1.e-26] = 0  # exact parallel directions in these examples
    W[W.sum(1)==0] = 1
    P = W / W.sum(1, keepdims=True)
    L = P + P@P
    assert np.all(L > 0)
    T = np.array([B.T@B/norm(B,2)**2 for B in blocks])
    mu = min(eigvalsh(sum(w*t for w,t in zip(row,T)))[0] for row in L)
    s = min(min(x for x in svd(B,compute_uv=False) if x>1.e-10) for B in blocks)
    assert 0 < mu <= 2+1.e-12
    cols = [c[:,None] for c in A.T]
    I = np.eye(len(A))
    Q = [I-C@pinv(C) for C in cols]
    U = np.linalg.qr(A)[0]
    assert norm(np.linalg.multi_dot([*Q[::-1],U]),2) < 1
    cuts = np.cumsum([len(B) for B in blocks])[:-1]
    def update(e,h,j):
        B = blocks[j]
        r = -B@e-np.split(h,cuts)[j]
        g = B.T@r
        if norm(r)<1.e-12:
            return e
        w = (r@r)/(g@g)
        y = e+w*g
        assert abs(y@y-e@e+w*norm(B@e)**2-w*norm(np.split(h,cuts)[j])**2)<1.e-9
        return y
    for trial in range(40):
        e = rng.normal(size=A.shape[1])
        h = A@rng.normal(size=A.shape[1])
        if trial%4==0: h *= 0
        if trial%5==0: e *= 0
        h1 = Q[trial%len(Q)]@h
        h2 = Q[(trial+1)%len(Q)]@h1
        for a in range(k):
            total = 0
            for i,j in product(range(k), repeat=2):
                weight=P[a,i]*P[i,j]
                if weight:
                    y=update(update(e,h1,i),h2,j)
                    total += weight*(y@y)
            assert total <= (1-mu/5)*(e@e)+14/(5*s*s)*(h@h)+1.e-9
    print(k, "blocks,", 40*k, "conditional tests passed. mu =", round(mu,10))
    return mu

cases = [
    [[[1,1],[1,1]],[[0,1]]],
    [[[1,1],[1,-1],[1,0]]],
    [[[1,1],[1,-1]],[[-2,0]]],
    [[[1,0]], [[-1,0]], [[0,1]], [[1,1]]],
    [[[1,0,0],[1,0,0]],[[1,1,0]],[[0,1,1],[0,0,1]]],
]
for index,case in enumerate(cases):
    mu=audit([np.array(B,dtype=float) for B in case])
    if index==0: assert abs(mu-(1-1/np.sqrt(2))) < 1.e-12
