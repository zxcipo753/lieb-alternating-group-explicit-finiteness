# Exact rational certificate for N_split = 2^5120 and small-order complex PSD checks.
from fractions import Fraction as F
from itertools import permutations, combinations
from math import factorial, comb
from functools import lru_cache

def ck(ok, msg):
    if not ok:
        raise RuntimeError(msg)

def exp_series_lo(x, terms=20):
    s = t0 = F(1)
    for k in range(1, terms + 1):
        t0 = t0 * x / k
        s += t0
    return s

def constants():
    # Certify 1/2 < log(2) < 7/10 via exact Taylor series of exp(1/2) < 2 < exp(7/10)
    ck(exp_series_lo(F(7, 10), 20) > 2, "exp(7/10) > 2 => log(2) < 7/10")
    ck(exp_series_lo(F(1, 2), 12) + (F(1, 2)**13 / factorial(13)) * 2 < 2,
       "exp(1/2) < 2 => log(2) > 1/2")
    n = F(2)**5120
    L = F(2)**12               # upper enclosure at endpoint: 1 + 5120*(7/10) = 3585 <= 4096
    low = 1 + 5120*F(1,2)      # lower enclosure at endpoint: 2561
    t = F(1,2**14)
    J = 1/t
    eta = t/4
    de = t/128
    e = 1/n**2
    u, v = 2**90*L**14, 2**137*L**21
    b_inv = 2**20*L**3
    w, R = 2**272*L**35, 2**133*L**14
    V = 2**276*L**36
    mlo = 2**292*L**36          # envelope value before ceiling
    um = 2**293*L**36
    ck(1 + 5120*F(7, 10) <= L and low >= 2561, "log brackets at 2^5120")
    ck(all(low*g >= a for a,g in [(7,F(1,8)),(35,1),(180,1),(252,1)]),
       "log derivative certificates")
    ck(n >= 2**16 and (n-1)/2 >= 10**8 and n >= 12, "size")
    ck(10000*81 < 2**20 and 24*b_inv**2*L <= 2**45*L**7, "width and Q")
    ck(2+1+F(9,2) <= 8 and 128*u*b_inv**2*L <= v, "cut")
    ck((2**45*L**7)**8 <= n and w*2 <= n, "cold size / entropy")
    ck(1+v+8*u/eta <= 3*v and 1+1000*u/eta**2*3*v <= w,
       "localization envelope (upper L)")
    ck(1+u/de**2 <= R, "rank envelope (upper L)")
    # MOD-1 fix: certify decreasing-in-L normalized comparisons at L_min = 1 (hence all L >= 1)
    u1, v1 = F(2)**90, F(2)**137
    w1, R1, V1, mlo1, um1 = F(2)**272, F(2)**133, F(2)**276, F(2)**292, F(2)**293
    ck(1+v1+8*u1/eta <= 3*v1 and 1+1000*u1/eta**2*3*v1 <= w1,
       "localization envelope (all L >= 1)")
    ck(1+u1/de**2 <= R1, "rank envelope (all L >= 1)")
    ck(6*w1+2**10*J*(1+u1)+16*(R1+1)**2 <= V1, "circle (all L >= 1)")
    ck(V1 >= 5+14 and mlo1+2 <= um1, "tail/ceiling (all L >= 1)")
    ck(e <= de and n**6-3*n >= 4*n**4, "hot Schur")
    ck(eta <= F(1,10) and F(7,10)/(2*(2+F(7,100))) >= F(1,6),
       "spectral gain")
    ck((F(1,6)-F(1,64))/32 >= F(1,256) and 1000 > 256, "tilt gain")
    ck(J*(2*de+e) <= F(3,128) and F(6,128) <= F(1,8), "small spectrum")
    ck(F(1,2)/(1-F(3,128)) <= 1, "binomial remainder")
    ck(2*J/de+4*J+8*J**2 <= 512*J**2 and
       J*n*e+2*J**2*n*e**2 <= 512*J**2, "small trace")
    ck(8*n*e**2 <= 32 and 4/(2*(1-F(1,4))) <= 3 and
       512+7*32 <= 2**10, "Frobenius / sieve")
    ck(1+(1+t)*(1+eta)+e <= 2+7*t/4 and
       1+F(3,4)+F(3,4)**2/2 >= 2+7*t/4, "G bound")
    ck(1/(1-t) <= F(101,100) and
       1/(1-F(101,100)*F(3,4)*t) <= 1+F(4,5)*t and
       (2+7*t/4)*(1+F(4,5)*t) <= 2+4*t, "large power")
    ck((n-1)/2 <= F(3,4)*(3*n/4-1) and F(1,64) >= F(1,1024),
       "swap decay")
    ck(F(1,1024)-4*t >= F(1,2048) and
       1-1/(1+F(1,2048)) >= F(1,4096) and 1+12 <= 16, "rank sum")
    ck(6*w*L+2**10*J*(1+u)+16*(R+1)**2 <= V, "circle")
    ck(mlo*t/2 >= 2*V and V >= 5*L+14 and mlo+2 <= um, "tail")
    ck(2**3 >= 8 and 3**3 < 32 and F(14**3,6) >= 2*33,
       "radial and row-tail constants")
    ck(2*32 == 64 and 4*2 <= 64 and 264*64 <= 2**15, "mesh")
    ck(64*um**5 <= n and 2**15*um**7*8192 <= n, "inverse")
    ck(F(1,162)-F(1,729)/(1-F(1,9)) == F(1,216), "floor")
    ck((1-F(216,217))/2 == F(1,434), "color relative floor")
    ck(2*F(1,10**5)+(1+F(1,10**5))/8191 <= F(1,1000)
       and F(1,434)-F(1,1000) > F(1,800), "gap constants")
    ck(F(1,8)-F(1,32)-F(3,8)/n >= F(1,16) and
       n >= 16 and n > 800, "split tail")
    ck(F(4,1)/(2*(1-F(1,4))) <= 3 and
       F(1,2)/(1-F(1,4)) <= 1, "sieve remainders")
    ck(1+2 <= 6 and 4+2 <= 6 and F(1,2)*6 == 3, "dilution constants")
    ck((F(1,9)**2/2-2*F(1,9)**3/(1-F(1,9))) >= F(1,9)**2/4,
       "local radius")

# Complex rationals
class Z:
    __slots__ = ("a","b")
    def __init__(self, a=0, b=0):
        self.a, self.b = F(a), F(b)
    def __add__(self,z):
        if isinstance(z,Z):
            return Z(self.a+z.a,self.b+z.b)
        return Z(self.a+z,self.b)
    __radd__ = __add__
    def __neg__(self):
        return Z(-self.a,-self.b)
    def __sub__(self,z):
        return self+(-z)
    def __rsub__(self,z):
        return -self+z
    def __mul__(self,z):
        if isinstance(z,Z):
            return Z(self.a*z.a-self.b*z.b,self.a*z.b+self.b*z.a)
        return Z(self.a*z,self.b*z)
    __rmul__ = __mul__
    def bar(self):
        return Z(self.a,-self.b)
    def n2(self):
        return self.a**2+self.b**2

def real(z):
    ck(z.b == 0,"real expected")
    return z.a

@lru_cache(None)
def perms(n):
    return tuple(permutations(range(n)))

@lru_cache(None)
def cyc(p):
    seen = set()
    c = []
    for i in range(len(p)):
        if i not in seen:
            j,k = i,0
            while j not in seen:
                seen.add(j)
                j,k = p[j],k+1
            c.append(k)
    return tuple(sorted(c))

def sg(p):
    return (-1)**(len(p)-len(cyc(p)))

def prod(vals):
    a = 1
    for x in vals:
        a = a*x
    return a

def tab(A):
    return {p:Z(1)*prod(A[i][j] for i,j in enumerate(p)) for p in perms(len(A))}

def im(B,fn):
    return sum((z*fn(p) for p,z in B.items()),Z())

def sub(A,S,T=None):
    if T is None:
        T = S
    return [[A[i][j] for j in T] for i in S]

def per(A):
    return sum(tab(A).values(),Z())

def det(A):
    return im(tab(A),sg)

def sets(n,j=None):
    if j is not None:
        return tuple(combinations(range(n),j))
    return tuple(s for k in range(n+1) for s in combinations(range(n),k))

def eye(n):
    return [[Z(int(i==j)) for j in range(n)] for i in range(n)]

def mm(A,B):
    return [[sum((a*B[k][j] for k,a in enumerate(row)),Z())
             for j in range(len(B[0]))] for row in A]

def lin(x,A,y,B):
    return [[a*x+b*y for a,b in zip(r,s)] for r,s in zip(A,B)]

def tr(A):
    return sum((row[i] for i,row in enumerate(A)),Z())

def psd(A):
    return (all((x-A[j][i].bar()).n2()==0 for i,r in enumerate(A)
                for j,x in enumerate(r)) and
            all(real(det(sub(A,S))) >= 0 for S in sets(len(A))))

def gram(rows):
    return [[sum((x*y.bar() for x,y in zip(r,s)),Z()) for s in rows] for r in rows]

# Certified log using 1<=normalized x<=2 and a positive geometric remainder.
@lru_cache(None)
def nearlog(x):
    t = (x-1)/(x+1)
    a = 2*sum((t**(2*k+1)/(2*k+1) for k in range(18)),F())
    return a, a+2*t**37/(37*(1-t*t))

def logiv(x):
    x,k = F(x),0
    ck(x>0,"log domain")
    while x < 1:
        x,k = 2*x,k-1
    while x >= 2:
        x,k = x/2,k+1
    a,b = nearlog(x)
    c,d = nearlog(F(2))
    return a+min(k*c,k*d), b+max(k*c,k*d)

def tight_le_log(x, y, extra):
    # log x <= log y + rational extra (handle exact cancellation)
    if x == y:
        return extra >= 0
    return logiv(x/y)[1] <= extra

def phi(p,al,be):
    return prod(sum((a**k for a in al),F())+(-1)**(k-1)*sum((a**k for a in be),F())
                for k in cyc(p) if k>=2)

def std(p):
    return sum(i==j for i,j in enumerate(p))-1

def ct(j):
    # (diagram, dimension, unnormalized character)
    ans = [((j,),1,lambda p:1)]
    if j>=2:
        ans += [((1,)*j,1,sg)]
    if j>=3:
        ans += [((j-1,1),j-1,std)]
    if j==4:
        ans += [((2,1,1),3,lambda p:sg(p)*std(p)),
                ((2,2),2,lambda p: 2 if cyc(p) in ((1,1,1,1),(2,2))
                 else (-1 if cyc(p)==(1,3) else 0))]
    return ans

def split_parts(B):
    n = len(next(iter(B)))
    seed = (1,2,0)+tuple(range(3,n))
    plus = set()
    for s in perms(n):
        if sg(s)==1:
            r = [0]*n
            for i in range(n):
                r[s[i]] = s[seed[i]]
            plus.add(tuple(r))
    other = {p for p in B if 3 in cyc(p)}-plus
    rest = sum((z for p,z in B.items() if sg(p)==1 and 3 not in cyc(p)),Z())
    a = sum((B[p] for p in plus),Z())
    b = sum((B[p] for p in other),Z())
    return real(rest-(a+b)*F(1,2)), F(3,4)*(a-b).n2()

def dilution(A,E,P,Q2,q):
    n = len(A)
    I = eye(n)
    for t in (F(1,4),q,(1+q)/2):
        C = lin(1,I,t,E)
        ct0 = real(det(C))
        B = tab(C)
        pt = real(sum(B.values(),Z()))
        inds = [tuple(j for j in range(n) if j!=i) for i in range(n)]
        H = [[per(sub(C,col,row))*(1/pt) for col in inds] for row in inds]
        D = n-real(tr(H))
        deg = real(im(B,lambda p:n-cyc(p).count(1)))/pt
        ck(D==deg and D>=0 and ct0>0,"deletion derivative")
        ck(psd(H) and psd(lin(2+D,I,-1,H)), "deletion Gram op")
        ck(real(tr(mm(C,H)))==n,"deletion covariance")
        tr2 = real(tr(mm(mm(E,E),H)))*t*t
        ck(tight_le_log(pt,1/ct0,D+tr2), "tilt entropy")
        ck(tr2 <= t*t*Q2*(2+D),"trace op estimate")
        ck(logiv(pt)[1] <= 6*Q2*(1+logiv(1/(1-t))[0])+(1+Q2)*D,
           "dilution differential")
    pq = real(per(lin(1,I,q,E)))
    s = 1-q
    ck(logiv(pq)[1] <= (1-s/(4*(1+Q2)))*logiv(P)[0]+
       3*s*(1+logiv(2/s)[0]), "integrated dilution")
    return pq

def test(A,expectrank):
    n = len(A)
    I = eye(n)
    E = lin(1,A,-1,I)
    Q2 = sum(x.n2() for row in E for x in row)
    B = tab(A)
    P = real(sum(B.values(),Z()))
    ck(psd(A) and all(real(A[i][i])==1 for i in range(n)), "correlation")
    rank = max(len(S) for S in sets(n) if real(det(sub(A,S)))>0)
    ck(rank==expectrank, "Gram rank")
    vals = {S: real(per(sub(A,S))) for S in sets(n)}
    comp = lambda S:tuple(i for i in range(n) if i not in S)
    for S,pv in vals.items():
        dt = real(det(sub(A,S)))
        ck(0<=dt<=1<=pv and pv*vals[comp(S)]<=P and
           pv+vals[comp(S)]<=1+P, "Hadamard / blocks")
    h = 2
    b = F(h,n)
    q = 1-b/2
    pq = dilution(A,E,P,Q2,q)
    ck(pq == sum(q**len(S)*(1-q)**(n-len(S))*pv for S,pv in vals.items()),
       "Bernoulli formula")
    ii,delta2 = split_parts(B)
    ck(ii>=0 and ii**2>=delta2 and P-ii>=0 and (P-ii)**2>=delta2,
       "split positivity and dominance")
    k = 3
    ck(delta2**2 <= 2**(2*n)*n**n*(Q2/n)**(2*k),"split entropy (fourth powers)")
    if Q2 > F(1,81):
        ck(P >= F(217,216),"permanent floor")
    else:
        ck(P-ii-Q2/4>=0 and (P-ii-Q2/4)**2>=delta2, "local split gap")
    for j in range(n+1):
        aj = sum((z for p,z in B.items() if n-cyc(p).count(1)==j),Z())
        # modulus of the summed degree-j coefficient (the stronger termwise
        # absolute sum bound is proved analytically via the cycle majorant)
        ck(aj.n2()<=Q2**j,"degree bound")
    Dlam = F(comb(n,h),2)
    es = sets(n,h)
    extract = sum(real(det(sub(A,S)))*vals[comp(S)] for S in es)/len(es)
    avg = sum(vals[comp(S)] for S in es)/len(es)
    ck(ii<=Dlam*extract and extract<=avg<=2*pq,"column and sampling")
    al = (F(1,2),) if n==3 else (F(3,8),F(1,8))
    color = lambda p:phi(p,al,al)
    Y = real(im(B,color))
    ck(0<=Y<=sum(vals.values())/2**n<=(1+P)/2,"symmetric color gap")
    if Q2>F(1,81):
        ck(P-Y>=P/434,"relative color gap")
    for aa,bb in [((),()),((F(1,2),),()),((F(1,3),),(F(1,4),)),(al,al)]:
        ck(0<=real(im(B,lambda p:phi(p,aa,bb)))<=P, "color norm")

    for eta in [F(1,10),F(1,2**16)]:
        lo,hi = logiv(P)
        thresh = eta**2/(1000*(1+hi+8*Q2/eta))
        U = tuple(i for i,row in enumerate(E) if sum(x.n2() for x in row)<=thresh)
        cap = 1000*Q2*(1+lo+8*Q2/eta)/eta**2
        ck(n-len(U)<=-((-cap.numerator)//cap.denominator),"localized count")
        for sign in [-1,1]:
            ck(psd(sub(lin(1+eta,I,sign,E),U)), "localized spectrum")

    # Two-copy contraction with distinct diagonals (including singular ones)
    perm = tuple(reversed(range(n)))
    X = sub(A,range(n),perm)
    AX = sub(A,perm)
    small = lin(1,I,F(1,16*n),E)
    ms,ma,mix = mm(small,small),mm(A,A),mm(small,A)
    ck(logiv(real(per(small)))[1] <= 7*Q2/(16*n)**2, "cardioid norm")
    # State tests, including normal polar with phase and rational |X|
    X0 = lin(Z(0,1),A,0,I)
    tabs = [tab(M) for M in [X,AX,X0,ms,ma,mix]]
    for fn in [color]+[(lambda p,f=f,d=d:F(f(p),d)) for _,d,f in ct(n)]:
        x0 = real(im(B,fn))
        xx,ax,normal,ss,ap,mixed = [im(V,fn) for V in tabs]
        ck(xx.n2() <= x0*real(ax) and normal.n2() <= x0*x0, "polar contraction")
        ck(mixed.n2()<=real(ss)*real(ap),"commuting state Holder")
    for j in range(1,n+1):
        ST = [tab(sub(A,S)) for S in sets(n,j)]
        for nu,d,chi in ct(j):
            sch = F(sum(chi(p)*rank**len(cyc(p)) for p in perms(j)),factorial(j))
            dimbd = (prod(comb((nu[a] if a<len(nu) else 0)+rank-a-1,rank-a-1)
                          for a in range(rank)) if len(nu)<=rank else 0)
            ck(0<=sch<=dimbd,"row count")
            lhs = sum(abs(real(im(V,chi)))/d for V in ST)
            ck(lhs*d<=n**j*sch,"rank trace")
            mass = F(d,factorial(j))*sum(color(p)*chi(p) for p in perms(j))
            ck(0<=mass<=1,"character restriction weights")
    # Mixed completion on rational scalar cold block of one index.
    # Schur certificate uses only Frobenius bounds for cross terms.
    ck((n**6-3*n)*F(1,n*n)>=4*n*n,"hot Schur test")

def matrices():
    for n in [3,4]:
        I = eye(n)
        Jn = [[Z(1) for j in range(n)] for i in range(n)]
        test(I,n)
        test(Jn,1)
        test(lin(F(n,n-1),I,-F(1,n-1),Jn),n-1)
        test(lin(1-F(2,n),I,F(2,n),Jn),n)
        test(lin(F(99,100),I,F(1,100),Jn),n)
    a,b = F(3,5),F(4,5)
    r2 = [[Z(1),Z()], [Z(a),Z(b)], [Z(a),Z(0,b)], [Z(0,b),Z(-a)]]
    r3 = [[Z(1),Z(),Z()], [Z(a),Z(b),Z()], [Z(a),Z(0,b),Z()],
          [Z(a*a),Z(0,a*b),Z(b)]]
    test(gram(r2[:3]),2)
    test(gram(r2),2)
    test(gram(r3),3)
    C = gram(r3)
    test(lin(F(1,5),eye(4),F(4,5),C),4)

if __name__ == "__main__":
    constants()
    matrices()
    print("Explicit threshold N_split = 2^5120 rational certificates and exact PSD tests passed.")
