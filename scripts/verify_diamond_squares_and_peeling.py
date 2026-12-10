from fractions import Fraction as F
from functools import lru_cache
from math import factorial as fac, comb, prod

cache = lru_cache(None)

def ck(ok, msg):
    if not ok:
        raise RuntimeError(str(msg))

def parts(n, cap=None):
    if cap is None:
        cap = n
    if n == 0:
        yield ()
    for j in range(min(n, cap), 0, -1):
        for t in parts(n-j, j):
            yield (j,) + t

def trp(a):
    return tuple(sum(x >= j for x in a) for j in range(1, max(a, default=0)+1))

def arms(a):
    return tuple(x-i-1 for i, x in enumerate(a) if x > i)

def hooks(a):
    return tuple(2*b+1 for b in arms(a))

@cache
def dim(a):
    t = trp(a)
    h = prod(x-j+t[j]-i-1 for i,x in enumerate(a) for j in range(x))
    return fac(sum(a)) // h

def up(a):
    out = {}
    for i,x in enumerate(a+(0,)):
        if not i or a[i-1] > x:
            out[a[:i]+(x+1,)+a[i+1:]] = x-i
    return out

def dn(a):
    out = {}
    for i,x in enumerate(a):
        if i+1 == len(a) or x > a[i+1]:
            out[a[:i]+((x-1,) if x > 1 else ())+a[i+1:]] = x-i-1
    return out

def scshape(bs):
    cells = set()
    for i,b in enumerate(bs):
        for j in range(i,i+b+1):
            cells.update(((i,j),(j,i)))
    return tuple(sum(u == i for u,v in cells) for i in range(max(bs)+1))

@cache
def chi(a, typ):
    # Bead-move Murnaghan-Nakayama, with remaining fixed points via dimension.
    if not typ or typ[0] == 1:
        ck(sum(a) == len(typ), "character size")
        return dim(a)
    r, rest = typ[0], typ[1:]
    L = len(a)
    x = [v+L-i-1 for i,v in enumerate(a)]
    ans = 0
    for i,t in enumerate(x):
        y = t-r
        if y < 0 or y in x:
            continue
        z = sorted(x[:i]+x[i+1:]+[y], reverse=True)
        b = tuple(v-L+j+1 for j,v in enumerate(z) if v-L+j+1)
        ans += (-1)**sum(y < v < t for v in x)*chi(b, rest)
    return ans

def ztype(t):
    return prod(j**t.count(j)*fac(t.count(j)) for j in set(t))

def parity(word):
    return (-1)**sum(a>b for i,a in enumerate(word) for b in word[i+1:])

def twisted_check(a):
    # Base permutation uses each adjacent interchange within each cycle once,
    # in increasing application order. A subword taking T to T^t must swap
    # just disjoint adjacent pairs: a consecutive run of l selected generators
    # gives a cycle of length l+1. Enumerate exactly the contributing tableaux.
    h = hooks(a)
    n = sum(a)
    cuts = {sum(h[:j]) for j in range(1,len(h))}
    boxes = [(i,j) for i,x in enumerate(a) for j in range(x)]
    used = set()
    def ready(p):
        i,j = p
        return (p not in used and (not i or (i-1,j) in used)
                and (not j or (i,j-1) in used))
    def rec(seq):
        if len(seq) == n:
            u = list(seq)
            v = F(parity(seq))
            for k in range(n-1):
                if k+1 in cuts:
                    continue
                i,j = u[k]
                p,q = u[k+1]
                if i == q and j == p:
                    u[k],u[k+1] = u[k+1],u[k]
                else:
                    v /= q-p-(j-i)
            ck(u == [(j,i) for i,j in seq], "twisted endpoint")
            return v
        tot = F(0)
        for i,j in boxes:
            if j < i or not ready((i,j)):
                continue
            if i == j:
                opts = [((i,i),)]
            else:
                if len(seq)+1 in cuts or not ready((j,i)):
                    continue
                opts = [((i,j),(j,i)), ((j,i),(i,j))]
            for opt in opts:
                used.update(opt)
                tot += rec(seq+opt)
                used.difference_update(opt)
        return tot
    R = rec(())
    R2 = prod(1-F(1,4*(j-i)**2) for i,j in boxes if i<j)
    ck(R*R*R2 == prod(h), ("twisted magnitude",a))
    # The squared norm on this S_n class alone now exhausts Schur orthogonality.
    ck(ztype(h) == prod(h), "exceptional class size")

# Q(i,sqrt(3)), basis indexed by a bit for i and a bit for sqrt(3)
def K(x):
    return (F(x), F(0), F(0), F(0))
one,zero = K(1),K(0)
ii = (0,1,0,0)
rt = (0,0,1,0)
def plus(a,b):
    return tuple(x+y for x,y in zip(a,b))
def mul(a,b):
    out = list(zero)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            out[i^j] += x*y*(-1 if i&j&1 else 1)*(3 if i&j&2 else 1)
    return tuple(out)
def cj(a):
    return (a[0],-a[1],a[2],-a[3])
def mm(A,B):
    return [[plus(mul(A[i][0],B[0][j]),mul(A[i][1],B[1][j]))
             for j in range(2)] for i in range(2)]
def adj(A):
    return [[cj(A[j][i]) for j in range(2)] for i in range(2)]
def trace(A):
    return plus(A[0][0],A[1][1])
def diag(a,b):
    return [[a,zero],[zero,b]]

def show(label, v):
    print(label, [(k,str(x)) for k,x in v.items() if x])

def one_rows(lam, verbose=False):
    a = next((x for x,c in dn(lam).items() if c == 0), None)
    if a is None:
        return []
    out = []
    for beta,c in dn(a).items():
        if c <= 0:
            continue
        # Basis pairs T,J_alpha T, with T on beta. The compression of the
        # last swap to the alpha block is diagonal on these pairs.
        J = [[zero,one],[one,zero]]
        E = diag(one,zero)
        row = {}
        for nu,b in up(a).items():
            S = diag(K(F(1,b-c)), K(F(1,b+c)))
            for sign in [-1,1]:
                H = [[K(F(1,2)),K(F(sign,2))],[K(F(sign,2)),K(F(1,2))]]
                W = mm(E,H)
                Z = mm(mm(H,E),S)
                V = mm(mm(adj(W),S),W)
                tr = K(F(1,2*(b-c)))
                ck(trace(Z)==trace(V)==tr, ("one ordinary",nu,c))
                if nu==trp(nu):
                    ck(nu == lam and b == 0, "one self extension")
                    # J restricted to this parent up to an overall sign
                    ck(trace(mm(J,Z))==trace(mm(J,V))==mul(K(sign),tr),
                       ("one split",nu,c))
            if b:
                row[nu] = F(c*dim(nu),dim(lam)*(b-c))
        ck(sum(row.values())==1, "one identity coefficient")
        if verbose:
            show(("one",lam,c),row)
        out.append(row)
    return out

L = (4,4,4,3)
P,Q = (5,4,4,2),(4,4,4,2,1)
Pt,Qt = trp(P),trp(Q)
order = (P,Q,Qt,Pt)
A1 = dict(zip(order,[F(27,11),-F(15,11),F(5,44),-F(9,44)]))
A2 = dict(zip(order,[F(57,40),-F(19,24),F(25,24),-F(27,40)]))

def diamond():
    a = (4,4,4,2)
    ap,beta = trp(a),(4,4,3,2)
    ck((dim(L),dim(beta),dim(a)) == (24024,8580,12012),"diamond dimensions")
    ck(dn(a)[beta] == 1 and dn(ap)[beta] == -1, "diamond contents")
    row = {}
    for nu in parts(15):
        # All Young paths not on one of the two selected branches give zero
        # ordinary trace. Transposing the path is required for a split trace.
        tr = F(0)
        if nu in up(a):
            tr += F(dim(beta),up(a)[nu]-1)
        if nu in up(ap):
            tr += F(dim(beta),12*(up(ap)[nu]+1))
        if nu==trp(nu) and (nu in up(a) or nu in up(ap)):
            ck(nu==L, "diamond self extension")
        if nu != L:
            if tr:
                row[nu] = tr*dim(nu)*F(24,11*dim(beta)*dim(L))
            continue
        S = [[K(-F(1,2)),mul(rt,K(F(1,2)))],
             [mul(rt,K(F(1,2))),K(F(1,2))]]
        for e in [-1,1]:  # eigenvalue of the prefix J
            J = [[zero,mul(K(-e),ii)],[mul(K(e),ii),zero]]
            ck(mm(J,J)==mm(S,S)==diag(one,one), "Young involutions")
            ck(all(plus(mm(J,S)[i][j],mm(S,J)[i][j])==zero
                   for i in range(2) for j in range(2)), "Young signs")
            for sg in [-1,1]:
                W = diag(one,mul(mul(ii,rt),K(F(e*sg,6))))
                V = mm(mm(adj(W),S),W)
                ck(trace(V)==K(tr/dim(beta)), "diamond ordinary L")
                ck(trace(mm(J,V))==K(-F(sg,2)), "diamond split L")
        ck(tr/dim(beta)==-F(11,24), "diamond normalization")
    ck(row==A1 and sum(row.values())==1, "diamond row")
    show("diamond, pays 12/11",row)
    # Branch the square row at A direct sum [1].
    square = (4,)*4
    sqrow, = one_rows(square)
    r = {}
    for nu,x in sqrow.items():
        for parent in dn(nu):
            r[parent] = r.get(parent,F(0))+x*F(dim(parent),dim(nu))
    c = r.pop(L)
    ck(c==F(2,15), "upward L coefficient")
    r[P] += c*F(9,4)
    r[Q] -= c*F(5,4)
    ck(r==A2 and sum(r.values())==1, "upward row")
    show("upward",r)

def peel_check(a):
    bs = up(a)
    cs = list(dn(a).values())
    p = {b:F(dim(x),(sum(a)+1)*dim(a)) for x,b in bs.items()}
    b0 = min(p)
    coeff = {c:-F(prod(c-b for b in p if b!=b0),
                  prod(c-v for v in cs if v!=c)) for c in cs}
    for c,t in coeff.items():
        ck(t>0 and sum(x/(b-c) for b,x in p.items())==0, "peel contraction")
    for b in p:
        ck(1-sum(x/(b-c) for c,x in coeff.items())==
           (1/p[b] if b==b0 else 0), "peel interpolation")

# Integer complex arithmetic for exact Gram samples
def gmul(x,y):
    a,b = x
    c,d = y
    return (a*c-b*d,a*d+b*c)
def gbar(x):
    return (x[0],-x[1])
def gadd(x,y):
    return (x[0]+y[0],x[1]+y[1])

class Data:
    def __init__(self,lam,lengths,seed):
        n = sum(lam)
        self.n,self.lam = n,lam
        # Independent edge coordinates plus private coordinates. On an edge
        # the two incident columns have entries 1 and z. Store their Gram.
        G = [{} for i in range(n)]
        for i in range(n):
            G[i][i] = ((1+(i+seed)%2)**2,0)
        def edge(i,j,z):
            G[i][i] = gadd(G[i][i],(1,0))
            G[j][j] = gadd(G[j][j],(z[0]**2+z[1]**2,0))
            G[i][j] = gadd(G[i].get(j,(0,0)),z)
            G[j][i] = gbar(G[i][j])
        start = 0
        for l in lengths:
            if l>=3:
                for k in range(l):
                    z = ((1+seed,1) if k==0 else (1+(k%2),0))
                    edge(start+k,start+(k+1)%l,z)
                if seed==2 and l>=4:
                    edge(start,start+2,(1,-2))
            if l==2:
                edge(start,start+1,(seed,1))
            start += l
        ck(start<=n, "Gram size")
        active = [i for i in range(n) if len(G[i])>1]
        self.scale = prod(G[i][i][0] for i in active)
        self.u2 = sum(F(z[0]**2+z[1]**2,G[i][i][0]*G[j][j][0])
                      for i in active for j,z in G[i].items() if i!=j)
        self.data = {}
        signed = [0,0]
        typ0 = hooks(lam)
        perm = list(range(n))
        def rec(k,used,z):
            if k < len(active):
                i = active[k]
                for j,t in G[i].items():
                    if j not in used:
                        perm[i] = j
                        used.add(j)
                        rec(k+1,used,gmul(z,t))
                        used.remove(j)
                return
            seen = set()
            cycs = []
            for i in active:
                if i not in seen:
                    cyc = []
                    j = i
                    while j not in seen:
                        seen.add(j)
                        cyc.append(j)
                        j = perm[j]
                    if len(cyc)>1:
                        cycs.append(cyc)
            cycs.sort(key=len,reverse=True)
            mv = tuple(map(len,cycs))
            typ = mv+(1,)*(n-sum(mv))
            self.data[typ] = gadd(self.data.get(typ,(0,0)),z)
            if typ==typ0:
                flat = [j for cyc in cycs for j in cyc]
                e = parity(flat+[j for j in range(n) if j not in flat])
                signed[0] += e*z[0]
                signed[1] += e*z[1]
        rec(0,set(),(1,0))
        ck(all(y==0 for x,y in self.data.values()),"Hermitian class sums")
        self.data = {t:F(x,self.scale) for t,(x,y) in self.data.items()}
        self.delta2 = F(prod(typ0)*sum(v*v for v in signed),
                        (self.scale*dim(lam))**2)
        self.per = sum(self.data.values())
        self.det = sum((-1)**(n-len(t))*x for t,x in self.data.items())
        self.iv = {}
        ck(0<=1-self.det<=min(self.u2,1), "det estimate")
        ck(self.per-1>=F(7,66)*min(self.u2,1), "per estimate")
    def I(self,a):
        if a not in self.iv:
            self.iv[a] = sum(x*chi(a,t) for t,x in self.data.items())/dim(a)
            ck(self.iv[a]>=self.det, "immanant-det")
        return self.iv[a]

def avg(D,blocks):
    # blocks = [(size, ordinary shape or None), ...].
    # None means diagonal product only. Average over ordered set partitions.
    sizes = [l for l,_ in blocks]
    ck(sum(sizes)==D.n,"induction size")
    factor = F(prod(fac(l) for l in sizes),fac(D.n))
    ans = F(0)
    for typ,x in D.data.items():
        moved = [v for v in typ if v>1]
        free = sizes[:]
        ts = [[] for l in sizes]
        def rec(i):
            if i==len(moved):
                w = F(fac(D.n-sum(moved)),prod(fac(l) for l in free))
                for j,(k,a) in enumerate(blocks):
                    if a is not None:
                        w *= F(chi(a,tuple(ts[j])+(1,)*free[j]),dim(a))
                return w
            v = moved[i]
            y = F(0)
            for j,(k,a) in enumerate(blocks):
                if a is not None and free[j]>=v:
                    free[j] -= v
                    ts[j].append(v)
                    y += rec(i+1)
                    ts[j].pop()
                    free[j] += v
            return y
        ans += x*factor*rec(0)
    return ans

def gapcheck(D,r,q=F(1)):
    gap = sum(x*D.I(a) for a,x in r.items())-D.I(D.lam)
    ck(gap>=0 and gap**2>=q*q*D.delta2,("linear Gram",D.lam,r))

def gram_split_tests(lam):
    rs = one_rows(lam)
    for seed in [1,2]:
        lengths = hooks(lam) if sum(lam)<=16 else (5,3,2)
        D = Data(lam,lengths,seed)
        if sum(lam)<=16 and seed==1:
            ck(D.delta2>0,"missing nonreal/split test")
        for r in rs:
            gapcheck(D,r)
        if lam==L:
            gapcheck(D,A1,F(12,11))
            gapcheck(D,A2)
            dp = 9*D.I(P)-5*D.I(Q)-4*D.I(L)
            dm = 4*D.I(L)+5*D.I(Qt)-9*D.I(Pt)
            ck(min(dp,dm)>=0 and dp*dm>=48*D.delta2, "diamond quadratic")
        g = D.per-D.I(lam)
        ck(g>=0 and g*g>=D.delta2, "sample dominance")

def induced_check(a,bs):
    # Check multiplicity by exact class inner product, in a small instance.
    lam = scshape((a,)+bs)
    rho,th = scshape((a,)),scshape(bs)
    p,m = sum(rho),sum(th)
    ck(sum(F(chi(rho,u)*chi(th,v)*chi(lam,tuple(sorted(u+v,reverse=True))),
             ztype(u)*ztype(v)) for u in parts(p) for v in parts(m))==1,
       "LR multiplicity")

def outer_test(a,bs,lengths=None):
    lam = scshape((a,)+bs)
    rho,th = scshape((a,)),scshape(bs)
    p,m,n = sum(rho),sum(th),sum(lam)
    q = F(dim(lam),comb(n,m)*dim(rho)*dim(th))
    k = a+1
    ck(q==prod(F(a-b,a+b+1)**2 for b in bs) and 1-q<=F(2*m,k),
       "outer dimensions")
    D = Data(lam,hooks(lam) if lengths is None else lengths,1)
    H = avg(D,[(p,rho),(m,th)])
    B = avg(D,[(p,rho),(m,(m,))])
    T = avg(D,[(k,(k,)),(m,(m,)),(p-k,None)])
    ck(H>=q*D.I(lam)+(1-q)*D.det, "ordinary residual")
    ck(B>=H and (B-H)**2>=q*q*D.delta2 and T>=B,"inner closure and peeling")
    res = T-q*D.I(lam)-(1-q)*D.det
    ck(res>=0 and res*res>=q*q*D.delta2,"outer split bound")
    s = k//m
    if s:
        ck(T-1<=(F(1,2)+F(1,2*s))*(D.per-1),"packing")
    if k>=43*m:
        ck((1-q)*F(73,7)<=(1-F(1,s))/2,"threshold instance")
        gap = D.per-D.I(lam)
        ck(gap>=0 and gap**2>=D.delta2,"outer threshold dominance")

def main():
    ck(F(1,2)-F(12,11)/6==F(7,22) and F(7,22)/3==F(7,66)
       and F(1,3)**2/(2*(1-F(1,3)))==F(1,12)
       and F(1,3)/(3*(1-F(1,3)))==F(1,6) and 42>=4*F(73,7),
       "threshold constants")
    for n in range(1,16):
        for a in parts(n):
            peel_check(a)
    diamond()
    h1 = (6,3,3,1,1,1)
    one_rows(h1,True)
    for d in range(3,11):
        sq = (d,)*d
        r, = one_rows(sq)
        nu = (d+1,)+(d,)*(d-2)+(d-1,)
        ck(r=={nu:F(d+1,2),trp(nu):-F(d-1,2)}, "square dimensions")
    for a in [L,h1,(3,)*3,(4,)*4]:
        twisted_check(a)
        gram_split_tests(a)
    for d in [5,6]:
        gram_split_tests((d,)*d)
    for a,bs in [(3,(1,)),(4,(1,0)),(4,(2,))]:
        induced_check(a,bs)
        outer_test(a,bs)
    for bs in [(1,), (1,0), (2,)]:
        outer_test(43*sum(scshape(bs))-1,bs,(4,3,2))
    print("exact checks passed (not a classical LP certificate)")

if __name__ == "__main__":
    main()
