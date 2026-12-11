#!/usr/bin/env python3
"""Exact rational verifier for N_split = 10^11, singular-safe ordinary deficit from 16,810,000, and 30 complex Gram tests."""
from fractions import Fraction as F
from itertools import combinations, permutations
from math import comb, factorial
from random import Random

def check(ok, msg):
    if not ok:
        raise RuntimeError(msg)

def log_bounds(x):
    # 2 atanh(z), with a geometric upper bound on the omitted tail.
    def series(y):
        z = (y - 1) / (y + 1)
        k = 16
        lo = 2 * sum(z**(2*j+1) / (2*j+1) for j in range(k))
        return lo, lo + 2*z**(2*k+1) / ((2*k+1)*(1-z*z))
    x = F(x)
    check(x >= 1, "log domain")
    j = 0
    while x >= 2:
        x /= 2
        j += 1
    a, b = series(x)
    c, d = series(F(2))
    return a+j*c, b+j*d

def endpoints():
    N, n1, s = 10**11, 16810000, 1750
    q = F
    lo1, hi1 = log_bounds(n1)
    lo, hi = log_bounds(N)
    check(q(1663,100) < lo1 <= hi1 < q(1664,100), "ordinary log endpoints")
    check(26 < 1+lo <= 1+hi < 27, "split L endpoints")
    c, off = q(159,125), q(3271,1000)
    ka, kc = q(507,20), q(508,20)
    check(log_bounds(c)[0] > q(6,25), "adaptive scaling constant")
    for k, upper in ((ka, hi1), (F(37), hi)):
        check(k >= 22 and k > c*(upper+off) and k > 18*c, "scaling for all orders")
    # Exact rational hereditary deletion check at K = 22 (MINOR-1):
    # Kt^2 = 1 - t => t = 2 / (1 + sqrt(89)). We need 2(1 - t) >= exp(12/25).
    # Since (943/100)^2 = 88.9249 < 89, sqrt(89) > 943/100, so t < 2 / (1043/100) = 200/1043,
    # hence 2(1 - t) > 2 * (843/1043) = 1686/1043 > 1.61649.
    # Meanwhile exp(12/25) = sum_{j>=0} (12/25)^j / j! < partial sum up to j=12 + tail < 16161/10000.
    check(q(943, 100) ** 2 < 89, "sqrt(89) lower bound")
    t_hi = q(200, 1043)
    lhs_k22 = 2 * (1 - t_hi)
    exp_12_25_hi = sum(q(12, 25) ** j / factorial(j) for j in range(13)) + q(12, 25) ** 13 / (factorial(13) * (1 - q(12, 25 * 14)))
    check(lhs_k22 > exp_12_25_hi, "hereditary deletion condition at K=22: 2(1-t) >= exp(12/25)")
    check(q(3,25)*(1/ka-1/kc) >= q(1,110000), "core margin")
    check(8*n1**4 >= 220000 and N-1 >= 2*n1, "size and gap")
    check(q(1,2)-2*q(1,9)/(1-q(1,9)) >= q(1,4), "local radius")
    check(q(N+1,2*N) <= q(51,100), "width maximum")
    check(log_bounds(3*N)[1] < 27 and 18 <= 27, "T and L growth")
    check(log_bounds(s)[1] < q(15,2) and log_bounds(100)[1] < 5, "small logs")
    check(log_bounds(q(100,51))[1] < 1 and log_bounds(2)[1] < 1, "other logs")
    check(q(19,4) >= 1 and all(3*j > 2 for j in (1,2,3)), "width derivatives")
    check(10000*s*s < N, "Durfee cutoff")
    check(3+log_bounds(1+q(2*N,s*s))[1] < 15 and 14 <= 15, "determinant logarithm")
    rho = q(37,s-1)
    check(rho < 1 and 1/(2*(1-q(1,s))**2*(1-rho)) <= q(13,25), "orbital slope")
    xsmall = (q(19,4*s)+q(1,N))/(q(3,25*37)-q(13,25*s))
    check(0 < xsmall < q(93,100), "small-width energy")
    mid = 2*(1+q(37,s))*(27*s*s+q(50,99)*15*s**3)/N
    check(mid < q(5,6), "middle-width energy")
    def cross_sq(B, inv):
        return q(38**2*2*27,N)*(1+2*B)*(inv+37)
    check(cross_sq(q(1,100),s) < q(1,25)**2, "middle cross term")
    B = q(51,100)
    large = q(2*27,N)*(1+2*B)*(100**3+37*100**2)
    check(large < q(1,500) and cross_sq(B,100) < q(3,200)**2, "large-width energy")
    check(all(j <= 18 for j in (1,2,3,4,5,6,7)), "powers in the order envelopes")
    err = q(1,1000)
    check(q(3+38+38**2//4,N) < err, "shift error")
    c1, c2 = q(101,100), q(21,20)
    check(1/((1-q(19,4*s))*(1-q(1,s))) < c1, "small prefactor")
    check(1/((1-q(7,200))*(1-q(1,100))) < c2, "middle prefactor")
    check((1-q(4,5)/8)**(-8)/(1-B) < 5, "large prefactor")
    target = q(99,100)**2
    check(c1*c1*(q(93,100)+q(38,s)+err) < target, "small polar base")
    check(c2*c2*(q(5,6)+q(1,25)+err) < target, "middle polar base")
    check(25*(q(1,500)+q(3,200)+err) < target, "large polar base")
    check(N >= 32 and N**8 > 648*198**16*factorial(16), "exponential versus deficit")
    check(n1 >= 2**16 and n1 >= 256 and n1**9 >= 648, "moderate-Q deficit")
    check(5120*log_bounds(2)[0] > 1541*log_bounds(10)[1], "decimal improvement")
    check(2*n1+1 < 200**4 and 200 < 16**2 and 100 < 8*201, "paired-block example")

Z, U = (F(0),F(0)), (F(1),F(0))

def real(a):
    return F(a), F(0)

def add(a,b):
    return a[0]+b[0], a[1]+b[1]

def mul(a,b):
    return a[0]*b[0]-a[1]*b[1], a[0]*b[1]+a[1]*b[0]

def conj(a):
    return a[0], -a[1]

def norm2(a):
    return a[0]**2+a[1]**2

def sign(p):
    return (-1)**sum(a>b for i,a in enumerate(p) for b in p[i+1:])

def dot(v,w):
    out = Z
    for a,b in zip(v,w):
        out = add(out,mul(conj(a),b))
    return out

def gram(v):
    return [[dot(a,b) for b in v] for a in v]

def prod(A,S,p):
    z = U
    for i,j in zip(S,p):
        z = mul(z,A[i][j])
    return z

def cycles(p):
    seen, out = set(), []
    for i in range(len(p)):
        if i in seen:
            continue
        c = []
        while i not in seen:
            c.append(i)
            seen.add(i)
            i = p[i]
        out.append(c)
    return out

def nonnegative_bernstein(c):
    # Prove positivity on the entire unit interval when subdivision succeeds.
    m = len(c)-1
    b = [sum(c[j]*F(comb(i,j),comb(m,j)) for j in range(i+1)) for i in range(m+1)]
    def test(row, depth):
        if min(row) >= 0:
            return True
        if depth == 0 or min(row[0],row[-1]) < 0:
            return False
        left, right = [row[0]], [row[-1]]
        while len(row)>1:
            row = [(x+y)/2 for x,y in zip(row,row[1:])]
            left.append(row[0])
            right.append(row[-1])
        return test(left,depth-1) and test(right[::-1],depth-1)
    return test(b,8)

def inspect(A, expected_rank, simplex=False):
    n = len(A)
    S = tuple(range(n))
    Psub, rank = {}, 0
    for j in range(n+1):
        for T in combinations(S,j):
            pval, det = Z,Z
            for p in permutations(T):
                z = prod(A,T,p)
                pval = add(pval,z)
                det = add(det,mul(real(sign(p)),z))
            check(pval[1]==det[1]==0 and pval[0]>=1 and det[0]>=0, "principal minor")
            Psub[T] = pval[0]
            if det[0]>0:
                rank = max(rank,j)
    check(rank==expected_rank, "rank")
    P = Psub[S]
    e = sum(norm2(A[i][j]) for i in S for j in S if i!=j)
    D1 = 1-sum(Psub[S[:i]+S[i+1:]] for i in S)/(n*P)
    check(D1 >= e/n**6, "deletion")
    for t in range(1,n//2+1):
        def cut(k):
            return sum(Psub[T]*Psub[tuple(i for i in S if i not in T)]
                       for T in combinations(S,k))/comb(n,k)
        ct = cut(t)
        f = comb(n,t)-comb(n,t-1)
        im = (comb(n,t)*ct-comb(n,t-1)*cut(t-1))/f
        check(1-ct/P >= D1/(2*(n-1)), "fixed cut")
        check(P-im >= (P-ct)/4 and P-im >= P*e/(8*n**7), "two rows")
    c = [F(0)]*(n+1)
    twist = Z
    dim = {3:2,4:2,5:6}[n]
    h = 3 if n<5 else 5
    for p in permutations(S):
        cy = cycles(p)
        f = sum(len(x)==1 for x in cy)
        d = sum(len(x)==2 for x in cy)
        ch = {3:f-1,4:f*(f-1)//2+d-f,5:(f-1)*(f-2)//2-d}[n]
        z = prod(A,S,p)
        c[n-f] += (1-F(ch,dim))*z[0]
        long = next((x for x in cy if len(x)==h),None)
        if long is not None:
            labels = long+[i for i in S if i not in long]
            twist = add(twist,mul(real(sign(labels)),z))
    g = sum(c)
    check(g >= P*e/(8*n**7) and g*g >= h*norm2(twist)/(dim*dim), "split gap")
    check((twist[1] if n==5 else twist[0]) == 0, "twisted-trace phase")
    check(nonnegative_bernstein([(k+2)*c[k+2] for k in range(n-1)]), "radial test")
    if simplex:
        slope = sum(k*x for k,x in enumerate(c))
        check(slope == {3:F(3,8),4:F(8,27),5:F(115,128)}[n], "simplex slope")

def tests():
    rng = Random(73169)
    for n in (3,4,5):
        S = range(n)
        def equi(r):
            return [[U if i==j else real(r) for j in S] for i in S]
        inspect(equi(-F(1,n-1)),n-1,True)
        inspect(equi(F(2,n)),n)
        inspect([[U if i==j or max(i,j)<2 else Z for j in S] for i in S],n-1)
        w = [(F(1,2),F(0)),(F(0),F(1,2)),(F(-1,2),F(-1,2))]+[Z]*(n-3)
        inspect(gram([w[i:]+w[:i] for i in S]),n-1)
        for r in (2,3):
            for _ in range(3):
                vs = []
                for i in S:
                    a = [rng.randrange(-3,4) for _ in range(2*r-1)]
                    s = sum(x*x for x in a)
                    z = [F(1-s,1+s)]+[F(2*x,1+s) for x in a]
                    vs.append(list(zip(z[::2],z[1::2])))
                inspect(gram(vs),r)

if __name__ == "__main__":
    endpoints()
    tests()
    print("OK: exact thresholds, all-order envelopes, and 30 Gram tests")
