from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import comb, factorial as fac, prod, lcm
import random
import sys

cache = lru_cache(None)

def check(t, msg):
    if not t:
        raise RuntimeError(msg)

def harmonic(i):
    return sum((F(1, j) for j in range(1, i+1)), F(0))

def analytic():
    ehi = F(87, 32)
    check(sum(F(1, fac(j)) for j in range(7)) + F(8, 7*fac(7)) < ehi,
          "e tail")
    check(ehi**4 < 64, "corank 8")
    def jensen(n, r, ub):
        a = n * harmonic(r-1)
        check((F(prod(range(r, r+n)), 1)/ub)**a.denominator >
              ehi**a.numerator, "rank comparison")
    for n, cols in [(8, (3,3,2)), (9, (3,3,3))]:
        jensen(n, 3, F(2*fac(n), 42*prod(map(fac, cols))) *
               (F(n, 3)**3 / comb(n, 3)))
    check(F(11,4)*F(7,4)**3 < 15, "spectral threshold")
    jensen(8, 4, F(16,15)*(1 + F(7,2)*F(7,11)**2))
    check(2*F(9,5)**5 < 70, "rank 5")
    for n, f, H, m, p in [(8,90,7,3,8), (8,42,15,3,27),
                           (9,70,9,4,81), (9,42,15,3,241)]:
        t = ((f*f+1)*p-fac(n))*4**m
        check(t > 0 and H*t*t >= (f*fac(n))**2, "cutoff")
    a = 9
    check(fac(a)**2 > comb(2*a,a)**2*(2*a+1), "pair example")
    r = 55
    check(fac(r)**4 > (comb(2*r,r)*r**r*2**r)**2*r*(2*r+1),
          "Hamilton cycle example")
    check(56 > 48 and ehi < 3, "propagation")
    print("analytic checks OK")

@cache
def parts(n, top=None):
    if not n:
        return ((),)
    t = min(n, n if top is None else top)
    return tuple((k,)+p for k in range(t, 0, -1)
                 for p in parts(n-k, k))

@cache
def join(p, q):
    return tuple(sorted(p+q, reverse=True))

@cache
def size(p):
    return fac(sum(p)) // prod(i**p.count(i)*fac(p.count(i))
                               for i in set(p))

@cache
def chi(lam, typ):
    if not typ:
        return int(not lam)
    a = tuple(x+len(lam)-1-i for i, x in enumerate(lam))
    k = typ[0]
    ans = 0
    for x in a:
        y = x-k
        if y < 0 or y in a:
            continue
        v = sorted([z for z in a if z != x]+[y], reverse=True)
        nu = tuple(q for i,z in enumerate(v) if (q := z-len(v)+1+i))
        ans += (-1)**sum(y < z < x for z in a)*chi(nu, typ[1:])
    return ans

def deg(lam):
    n = sum(lam)
    h = [lam[i]-j+sum(row > j for row in lam[i+1:])
         for i in range(len(lam)) for j in range(lam[i])]
    f = fac(n)//prod(h)
    check(chi(lam, (1,)*n) == f, "degree")
    return f

def splitdata(n):
    for lam in parts(n):
        if tuple(sum(z>i for z in lam) for i in range(lam[0])) == lam:
            h = tuple(2*(v-i)-1 for i,v in enumerate(lam) if v>i)
            yield lam, h, deg(lam)

# Dictionaries of coefficients on class means.
def lin(*terms):
    a = {}
    for k,u in terms:
        for p,x in u.items():
            a[p] = a.get(p,0)+k*x
    return {p:x for p,x in a.items() if x}

def mul(a,b):
    d = {}
    for p,x in a.items():
        for q,y in b.items():
            t = join(p,q)
            d[t] = d.get(t,0)+x*y
    return {p:x for p,x in d.items() if x}

def I(n):
    return {(1,)*n:1}

def W(n,k):
    return {(2,)*k+(1,)*(n-2*k):1}

def PD(n, sign=False):
    return {p:size(p)*((-1)**(n-len(p)) if sign else 1) for p in parts(n)}

def imm(lam):
    f = deg(lam)
    return {p:F(size(p)*v, f) for p in parts(sum(lam))
            if (v := chi(lam,p))}

@cache
def lowers(n):
    # All saved objects are actual nonnegative polynomials, not just rays.
    out = {}
    def put(name,v):
        key = tuple(sorted(v.items()))
        if key and key not in out:
            out[key] = (name,v)
    D = PD(n,True)
    P = PD(n)
    put("I%d"%n,I(n))
    put("D%d"%n,D)
    put("P%d"%n,P)
    put("P-I%d"%n,lin((1,P),(-1,I(n))))
    put("I-D%d"%n,lin((1,I(n)),(-1,D)))
    for k in range(1,n//2+1):
        put("M%d.%d"%(n,k),W(n,k))
        put("L%d.%d"%(n,k),lin((1,P),(-1,mul(PD(k),PD(n-k)))))
        put("F%d.%d"%(n,k),lin((-1,D),(1,mul(PD(k,True),PD(n-k,True)))))
    # Inverse trace-simplex interpolation, descending triangular solve.
    S = {}
    for j in range(n,1,-1):
        def dval(k):
            return F(comb(k,j),comb(n,j))*F(n,k)**j
        u = mul(PD(j,True),I(n-j))
        for k in range(j+1,n+1):
            u = lin((1,u),(-dval(k),S[k]))
        S[j] = lin((1/dval(j),u))
        put("S%d.%d"%(n,j),S[j])
    put("S%d.1"%n,lin((1,I(n)),*((-1,v) for v in S.values())))
    for lam in parts(n):
        v = imm(lam)
        put("X"+str(lam),v)
        put("Schur"+str(lam),lin((1,v),(-1,D)))
        if n <= 7:
            put("gap"+str(lam),lin((1,P),(-1,v)))
    for k in range(1,n//2+1):
        for a,u in lowers(k):
            for b,v in lowers(n-k):
                put("("+a+" * "+b+")",mul(u,v))
    return tuple(out.values())

def commcols(n,m):
    for s in range(m+1):
        for b in range(s//2+1):
            yield (f"comm({s},{b})",
                   lin(*((F((-1)**j*comb(b,j),4**(s-b)),
                          W(n,m-s+b+j)) for j in range(b+1))))

def forestcols(h):
    # For one cycle, a runs of length 1 and b of length 2 fit iff
    # 2a+3b <= length (one separating unused edge per run).
    n = sum(h)
    g = tuple(v for v in h if v>1)
    options = [[(a,b) for b in range(v//3+1)
                for a in range((v-3*b)//2+1)] for v in g]
    for pat in product(*options):
        a = sum(t[0] for t in pat)
        b = sum(t[1] for t in pat)
        vec = mul(I(n-2*a-3*b), W(2*a,a))
        for _ in range(b):
            vec = mul(vec,{(2,1):F(1,2),(3,):F(1,2)})
        yield "forest"+str(pat),vec,[2*(i+2*j)-v
                                     for (i,j),v in zip(pat,g)]

# Exact revised primal simplex with Phase I. Original columns sparse integer;
# RHS rational. 'basis inverse' rows act on the original RHS, including after
# deletion of dependent equations.
def simplex(A,c,b):
    M,N = len(b),len(A)
    b = list(map(F,b))
    sg = [1 if x>=0 else -1 for x in b]
    b = [x*s for x,s in zip(b,sg)]
    def dot(y,u):
        return sum(y[i]*v for i,v in u)
    cols = [[(i,sg[i]*v) for i,v in u] for u in A]
    cols.extend([[(i,1)] for i in range(M)])
    base = list(range(N,N+M))
    T = [[F(i==j) for j in range(M)] for i in range(M)]
    val = list(b)
    def pivot(i,j,w):
        t = w[i]
        row = [x/t for x in T[i]]
        vr = val[i]/t
        for k,q in enumerate(w):
            if k!=i and q:
                T[k] = [x-q*y for x,y in zip(T[k],row)]
                val[k] -= q*vr
        T[i], val[i], base[i] = row,vr,j
    def run(cost):
        seen = set()
        bland = False
        while True:
            sig = tuple(base)
            if sig in seen:
                bland = True
            seen.add(sig)
            y = [sum((cost[j]*T[k][i] for k,j in enumerate(base)
                      if cost[j]),F(0)) for i in range(M)]
            den = lcm(*(z.denominator for z in y))
            z = [int(x*den) for x in y]
            best,j = 0,None
            for l,cl in enumerate(cost):
                red = den*cl-dot(z,cols[l])
                if red>best:
                    best,j = red,l
                    if bland:
                        break
            if j is None:
                obj = sum(v*cost[l] for v,l in zip(val,base))
                check(obj == sum(x*q for x,q in zip(y,b)), "dual value")
                return obj,y
            w = [dot(row,cols[j]) for row in T]
            pos = [i for i,q in enumerate(w) if q>0]
            check(pos, "unbounded LP")
            i = min(pos,key=lambda k:(val[k]/w[k],base[k]))
            pivot(i,j,w)
    obj,y = run([0]*N+[-1]*M)
    if obj<0:
        check(all(dot(y,u)>=0 for u in cols[:N]), "Phase I separator")
        return None,None,[x*s for x,s in zip(y,sg)]
    check(obj==0, "Phase I value")
    i = 0
    while i<len(base):
        if base[i]<N:
            i += 1
            continue
        check(val[i]==0, "positive artificial")
        j = next((k for k,u in enumerate(cols[:N]) if dot(T[i],u)),None)
        if j is None:
            del T[i],val[i],base[i]
        else:
            pivot(i,j,[dot(row,cols[j]) for row in T])
            i += 1
    obj,y = run(c)
    sol = {k:x for k,x in zip(base,val) if x}
    check(all(x>0 for x in sol.values()), "primal sign")
    rec = [F(0)]*M
    for k,x in sol.items():
        for i,q in cols[k]:
            rec[i] += x*q
    check(rec==b and sum(c[k]*x for k,x in sol.items())==obj, "primal")
    check(all(dot(y,u)>=q for u,q in zip(cols,c)), "dual costs")
    return sol,obj,[x*s for x,s in zip(y,sg)]

def test_lp(lam,h,f,mode):
    n,m = sum(h),(sum(h)-len(h))//2
    ps = parts(n)
    ids = {p:i for i,p in enumerate(ps)}
    P,D = PD(n),PD(n,True)
    target = lin((1,P),(-1,imm(lam)))
    extra = 0 if mode=="matching" else sum(v>1 for v in h)
    rhs = [target.get(p,0) for p in ps]+[0]*extra
    cols,c,names,scales = [],[],[],[]
    restricted = mode=="restricted"
    def add(name,u,marg=(),cost=0):
        if not restricted and u.get((1,)*n,0)>0:
            # At I the target vanishes and every column value is >=0.
            return
        a = [(ids[p],v) for p,v in u.items() if v]
        a += [(len(ps)+i,v) for i,v in enumerate(marg) if v]
        den = lcm(*(F(v).denominator for _,v in a))
        cols.append([(i,int(v*den)) for i,v in a])
        c.append(cost*den)
        names.append(name)
        scales.append(den)
    for name,u in lowers(n):
        add(name,u)
    if restricted:
        add("-D on singular set",lin((-1,D)))
        add("below Pass 1 cutoff",
            lin((F(2*fac(n),f*f+2),I(n)),(-1,P)))
        add("outside Frobenius ball",lin((n*(n-1),W(n,1)),(-F(1,4),I(n))))
    if mode=="matching":
        add("maximum matching",W(n,m),cost=1)
    else:
        for name,u,marg in forestcols(h):
            add(name,u,marg,1)
        for i in range(extra):
            add("marginal slack "+str(i),{},[int(i==j) for j in range(extra)])
        if mode!="forests":
            for name,u in commcols(n,m):
                add(name,u,cost=1)
    sol,opt,dual = simplex(cols,c,rhs)
    if sol is None:
        print(n,h,mode,"infeasible; separator",tuple(map(str,dual)),flush=True)
        return False
    ok = opt>=0 and opt**2*f*f*prod(h)>=fac(n)**2
    print(n,h,mode,"beta",opt,"certified",ok,flush=True)
    if ok:
        for k,v in sorted(sol.items()):
            print(" ",v*scales[k],names[k])
    else:
        print(" dual",tuple(map(str,dual)))
    return ok

# Gaussian-integer Gram stress tests. For normalized Gram matrices each
# permutation monomial, including all fixed-point factors, has denominator
# product(raw diagonal).
def cm(x,y):
    a,b = x
    c,d = y
    return a*c-b*d,a*d+b*c

def masks(s):
    while s:
        b = s & -s
        yield b
        s -= b

def idx(b):
    return b.bit_length()-1

def sub(s):
    t = s
    while t:
        yield t
        t = (t-1)&s

def moments(G):
    n = len(G)
    full = (1<<n)-1
    diag = prod(G[i][i][0] for i in range(n))
    @cache
    def path(s,j):
        b = s & -s
        if s==b:
            return 1,0,1,0
        u = s^j
        sign = (-1)**((s//(2*j)).bit_count())
        a=d=p=q=0
        for k in masks(u if u==b else u^b):
            x,y,z,t = path(u,k)
            v = G[idx(k)][idx(j)]
            e,f = cm((x,y),v)
            g,h = cm((z,t),v)
            a+=e
            d+=f
            p+=sign*g
            q+=sign*h
        return a,d,p,q
    @cache
    def cyc(s):
        b = s & -s
        if s==b:
            d = G[idx(b)][idx(b)][0]
            return d,(d,0)
        a=y=p=q=0
        for j in masks(s^b):
            u,v,w,t = path(s,j)
            edge = G[idx(j)][idx(b)]
            c,d = cm((u,v),edge)
            g,h = cm((w,t),edge)
            a+=c
            y+=d
            p+=g
            q+=h
        check(y==0,"cycle reality")
        return a,(p,q)
    @cache
    def sums(s):
        if not s:
            return {():1}
        b = s & -s
        res = {}
        for t in sub(s):
            if t&b:
                v = cyc(t)[0]
                if v:
                    for p,x in sums(s^t).items():
                        k = join((t.bit_count(),),p)
                        res[k] = res.get(k,0)+v*x
        return res
    def alt(s,h):
        if not h:
            return 1,0
        x=y=0
        for t in sub(s):
            if t.bit_count()==h[0]:
                rest = s^t
                sg = (-1)**sum((rest&(b-1)).bit_count() for b in masks(t))
                u,v = cm(cyc(t)[1],alt(rest,h[1:]))
                x+=sg*u
                y+=sg*v
        return x,y
    z = sums(full)
    means = {p:F(z.get(p,0),diag*size(p)) for p in parts(n)}
    q2 = {}
    for _,h,f in splitdata(n):
        x,y = alt(full,h)
        q2[h] = F(prod(h)*(x*x+y*y),(f*diag)**2)
    path.cache_clear()
    cyc.cache_clear()
    sums.cache_clear()
    return means,q2

def sample(i,rng):
    n = 8+i%2
    mode = (i//2)%8
    if mode==0:  # simplex
        return [[(n-1 if j==k else -1,0) for k in range(n)]
                for j in range(n)], n-1
    if mode==1 or mode==2:
        # Either the near-direct-sum example (imaginary cycle perturbation),
        # or a phased hook cycle, diagonally dominant in the latter case.
        d = 10**8 if mode==1 else 2+i%3
        G = [[(d if j==k else
               (51*10**6 if mode==1 and max(j,k)<3 else 0),0)
              for k in range(n)] for j in range(n)]
        for j in range(n):
            k = (j+1)%n
            G[j][k] = (G[j][k][0],1)
            G[k][j] = (G[j][k][0],-1)
        return G,n
    r = (3,4,5,n,2+i%(n-1))[mode-3]
    a = [[(rng.randrange(-3,4),rng.randrange(-3,4)) for _ in range(r)]
         for _ in range(n)]
    for row in a:
        if not any(x or y for x,y in row):
            row[0]=(1,0)
    near = mode==7
    G = []
    for j in range(n):
        row = []
        for k in range(n):
            re=im=0
            for (x,y),(z,t) in zip(a[j],a[k]):
                re+=x*z+y*t
                im+=x*t-y*z
            scale = 10**7 if near else 1
            row.append((re*scale+int(near and j==k),im*scale))
        G.append(row)
    return G,n if near else r

def stress():
    rng = random.Random(173081)
    for i in range(512):
        G,rankub = sample(i,rng)
        n = len(G)
        e,q2 = moments(G)
        def ev(v):
            return sum(x*e[p] for p,x in v.items())
        P = ev(PD(n))
        D = ev(PD(n,True))
        check(P>=1 and D>=0,"Gram diagnostics")
        for lam,h,f in splitdata(n):
            X = ev(imm(lam))
            m,H = (n-len(h))//2,prod(h)
            check(X>=0 and X**2>=q2[h], "split positivity")
            for name,v in commcols(n,m):
                y = ev(v)
                check(y>=0 and (fac(n)*y)**2 >= f*f*H*q2[h],name)
            t = ((f*f+1)*P+D-fac(n))*4**m
            cutoff = t>=0 and H*t*t >= (f*fac(n))**2
            minimal = rankub<=(h[0]+1)//2
            if cutoff or minimal:
                check(P>=X and (P-X)**2>=q2[h],"closure")
            # Also test the desired inequality as a diagnostic outside
            # the proved regimes; this is not used as a proof.
            check(P>=X and (P-X)**2>=q2[h],"dominance stress violation")
    print("512 exact complex Gram tests OK")

def main():
    analytic()
    stress()
    for n in map(int,sys.argv[1:] or ["0"]):
        if n==0:
            continue
        for lam,h,f in splitdata(n):
            for mode in ("matching","forests","cancellation","restricted"):
                if test_lp(lam,h,f,mode):
                    break

if __name__=="__main__":
    main()
