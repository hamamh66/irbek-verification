"""Exact rational check of the three-equation example (Section 3)."""
from fractions import Fraction as F

def dot(x, y):
    return sum(a*b for a, b in zip(x, y))

def step(x, t, y):
    return tuple(a+t*b for a, b in zip(x, y))

A = ((1, 1), (1, 1), (0, 1))
b, x, target = (3, 1, 1), (2, 1), (1, 1)
perp = step(b, -1, [dot(row, target) for row in A])
assert all(dot(col, perp) == 0 for col in zip(*A))
h0 = step(b, -1, perp)
# Two distinct row directions: starting at block U, block V has probability one.
u, v = A[0], A[2]
assert A[0] == A[1] and dot(u, v)**2 < dot(u, u)*dot(v, v)
col = tuple(row[0] for row in A)
z = step(b, -F(dot(col, b), dot(col, col)), col)
h = step(z, -1, perp)
e = step(x, -1, target)
r = b[2]-z[2]-dot(v, x)
g = tuple(r*t for t in v)
w = F(r*r, dot(g, g))
y = step(x, w, g)
f = step(y, -1, target)
assert z != b and r != 0 and dot(v, e) == 0          # effective step, delta_0 = 0
beta = min(2*dot(u, u), dot(v, v))                   # rank-one blocks, xi = 1
assert (dot(e, e), dot(f, f), dot(h, h), beta) == (1, 2, 1, 1)
print("delta_0 = 0, w_1 =", w, ", beta =", beta)
print("Squared error:", dot(e, e), "->", dot(f, f))

# The conditional specialization uses the fraction actually projected.
rho = F(dot(h0,col)**2,dot(col,col)*dot(h0,h0))
assert rho == F(8,9) and dot(h0,h0) == 9
assert dot(f,f) == dot(e,e)+(1-rho)*dot(h0,h0)/beta
print("Conditional RHS minus squared error = -alpha (also at alpha = rho).")
# Enumerate the two initial centroids and both singleton column orders.
for col in zip(*A):
    z = step(b,-F(dot(col,b),dot(col,col)),col)
    errors=[]
    for rows in ((2,), (0,1)):
        r = tuple(b[i]-z[i]-dot(A[i],x) for i in rows)
        g = tuple(dot(t,r) for t in zip(*(A[i] for i in rows)))
        y = step(x,F(dot(r,r),dot(g,g)),g)
        f = step(y,-1,target)
        errors.append(dot(f,f))
    expected = (2,F(1,2)) if col[-1]==0 else (F(13,9),F(5,9))
    assert tuple(errors)==expected
    print("First column vector", col, "errors for starts U,V:", *errors,
          "uniform mean:",sum(errors)/2)
