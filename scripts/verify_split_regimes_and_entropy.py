from fractions import Fraction as F
from math import factorial, comb, prod
from itertools import permutations, product
from functools import lru_cache

def check(ok, msg):
    if not ok:
        raise RuntimeError(msg)

def exp_bounds(x):
    s = t = F(1)
    for j in range(1, 41):
        t = t*x/j
        s += t
    return s, s + (t*x/41)/(1-x/42)

def certificate():
    n0 = 10**12
    check(exp_bounds(F("2.30"))[1] < 10 < exp_bounds(F("2.303"))[0],
          "endpoint log 10")
    check(exp_bounds(F(".5"))[1] < 2 < exp_bounds(F(".7"))[0], "log 2")
    kl, ku = 250, 258
    check(9*(1+12*F("2.30")) >= kl and 9*(1+12*F("2.303")) <= ku, "K0")
    a = F(1,10000*kl**2)
    ak = F(1,10000*kl)
    rho = 2*ak/(1-a)
    check(rho < 1 and 2*(1-a)**2*(1-rho) >= 1, "cap slope")
    check(1+F(1,2)+1/(1-a) <= 4 and 1/(1-a)<=4, "cap intercept")
    check(2/(1-a)+4*a <= 3 and 48/(1-12*ak)<=50, "F slopes")
    check(4 <= kl and 151*16*4 <= 10000, "Cauchy cap")
    check(F(2,10000) <= F(1,8)**4, "Wishart fourth root")
    check((F(1,8)+F(9,32))**2/(1-F(1,16*kl)) <= F(1,6), "B0")
    check((F(1,2)+F(4,3)*F(1,2))/36 <= F(kl,24), "small support exp")
    # n/K^2 increases since 1+log(n)>2.  K increases.
    check(1+12*F("2.30")>2 and F(n0,16*ku**2)>=1000, "J/K envelope")
    check(768*240000 <= 1000**3 and F(1,100)/(1-F(1,100*kl)) < F(1,12),
          "tail and tiny F")
    check(F(1,2)-2*F(1,9)/(1-F(1,9)) == F(1,4), "local")
    check(exp_bounds(F(2))[0] > 4 and exp_bounds(F(1,4))[1] < 4,
          "column constants")
    check(4 >= 1+2 and n0>=2**16 and F(n0,32)>=F(5,2), "entropy powers")
    check(32*10000**2 * 9**4 < 10**14, "log-power constant")
    check(1+1024*F(".5") > 56 and
          10**14*(1+1024*F(".7"))**7 <= 2**128, "log-power envelope")

# Gaussian integers, no floating point
Z, U = (0,0), (1,0)
def add(a,b): return a[0]+b[0],a[1]+b[1]
def sc(t,a): return t*a[0],t*a[1]
def cj(a): return a[0],-a[1]
def mul(a,b): return a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]
def sq(a): return a[0]**2+a[1]**2
def sm(seq):
    x=y=0
    for i,j in seq:
        x+=i
        y+=j
    return x,y

@lru_cache(None)
def parts(n, cap):
    if not n: return ((),)
    return tuple((i,)+p for i in range(1,min(n,cap)+1)
                 for p in parts(n-i,i))
def cells(l):
    return {(i,j) for i,k in enumerate(l) for j in range(k)}
@lru_cache(None)
def chi(l,t):
    if not t: return int(not l)
    m=sum(l)-t[0]
    if m<0: return 0
    v=0
    B=cells(l)
    for b in parts(m,max(l,default=0)):
        A=cells(b)
        if not A<=B: continue
        R=B-A
        if any({(i+1,j),(i,j+1),(i+1,j+1)}<=R for i,j in R): continue
        seen={next(iter(R))}
        todo=list(seen)
        while todo:
            i,j=todo.pop()
            for a in ((i-1,j),(i+1,j),(i,j-1),(i,j+1)):
                if a in R and a not in seen:
                    seen.add(a)
                    todo.append(a)
        if seen==R:
            v+=(-1)**(len({i for i,j in R})-1)*chi(b,t[1:])
    return v

def blocks(p):
    out=[]
    used=set()
    for i in range(len(p)):
        if i in used: continue
        cyc=[]
        while i not in used:
            used.add(i)
            cyc.append(i)
            i=p[i]
        out.append(cyc)
    return out

def char_checks(l):
    n=sum(l)
    f=chi(l,(1,)*n)
    check(prod(x**(2*x) for x in l)<=n**n, "cell entropy")
    for t in parts(n,n):
        r=chi(l,t)
        check(abs(r)<=f and ((n-len(t))%2==0 or r==0), "character parity")
    for t in ((2,),(3,),(2,2),(4,)):
        k=sum(t)
        pi=[]
        for a in t:
            j=len(pi)
            pi.extend(list(range(j+1,j+a))+[j])
        W=0
        for p in permutations(range(k)):
            cols=blocks(p)
            rows=blocks(tuple(p.index(j) for j in pi))
            for rr in product(range(len(l)),repeat=len(rows)):
                lab=[0]*k
                for R,i in zip(rows,rr):
                    for j in R: lab[j]=l[i]
                W+=prod(min(lab[j] for j in C) for C in cols)
        check(factorial(n)//factorial(n-k)*abs(chi(l,t+(1,)*(n-k))) <= W*f,
              "masked Wishart count")

def indices(M):
    while M:
        u=M & -M
        yield u.bit_length()-1
        M^=u

# Ordinary type sums and relabeling-alternating oriented cycle sums.
def evaluate(A,l,tests=False,den=None):
    n=len(A)
    allm=(1<<n)-1
    W=[Z]*(1<<n)
    Y=W[:]
    for j0 in range(n):
        @lru_cache(None)
        def path(M,j):
            if j==j0:
                return (U,U) if M==1<<j0 else (Z,Z)
            B=M^(1<<j)
            a=b=Z
            for k in indices(B):
                if A[k][j]!=Z:
                    c,d=path(B,k)
                    a=add(a,mul(c,A[k][j]))
                    b=add(b,mul(d,A[k][j]))
            return a,sc((-1)**((B>>(j+1)).bit_count()),b)
        for sub in range(1<<(n-j0-1)):
            M=(1<<j0)+(sub<<(j0+1))
            for j in indices(M):
                if A[j][j0]!=Z:
                    a,b=path(M,j)
                    W[M]=add(W[M],mul(a,A[j][j0]))
                    Y[M]=add(Y[M],mul(b,A[j][j0]))
        path.cache_clear()
    @lru_cache(None)
    def types(M):
        if not M: return {():U}
        L=M & -M
        T=M^L
        out={}
        S=T
        while True:
            B=L|S
            if W[B]!=Z:
                for tau,v in types(M^B).items():
                    t=tuple(sorted(tau+(B.bit_count(),),reverse=True))
                    out[t]=add(out.get(t,Z),mul(W[B],v))
            if not S: break
            S=(S-1)&T
        return out
    def val(M,lam):
        return sm(sc(chi(lam,t),v) for t,v in types(M).items())
    def det(M):
        return sm(sc((-1)**(M.bit_count()-len(t)),v) for t,v in types(M).items())
    def per(M): return sm(types(M).values())
    hooks=tuple(2*(k-i)-1 for i,k in enumerate(l) if k>i)
    z=prod(hooks)
    @lru_cache(None)
    def alt(M,i):
        if not M: return U
        S=M
        tot=Z
        while S:
            if S.bit_count()==hooks[i] and Y[S]!=Z:
                T=M^S
                inv=sum((T & ((1<<j)-1)).bit_count() for j in indices(S))
                tot=add(tot,sc((-1)**inv,mul(Y[S],alt(T,i+1))))
            S=(S-1)&M
        return tot
    raw=alt(allm,0)
    if (n-len(hooks))%4==2: raw=mul((0,1),raw)
    f=chi(l,(1,)*n)
    o=val(allm,l)
    if tests:
        d=den
        p=per(allm)
        g=det(allm)
        check(p[1]==o[1]==g[1]==raw[1]==0, "Hermitian real")
        p=p[0]
        gap=f*p-o[0]
        check(g[0]>=0 and gap>=0 and gap**2>=z*sq(raw), "split PD tests")
        check(o[0]>=0 and o[0]**2>=z*sq(raw), "split positivity")
        F2=sum(sq(A[i][j]) for i in range(n) for j in range(n) if i!=j)
        check(gap*n*n*d*d >= f*g[0]*F2, "determinant slack")
        q2=F(F2,d*d)
        k=n-int(hooks[-1]==1)
        delta2=F(z*sq(raw),(f*d**n)**2)
        check(delta2**2 <= 4**n*q2**(2*k)*F(n)**(n-2*k),"polar entropy")
        if q2 <= F(1,81):
            margin=F(gap,f*d**n)-q2/4
            check(margin>=0 and margin**2>=delta2,"local deficit")
        op=max(sum(abs(x)+abs(y) for j,(x,y) in enumerate(row) if i!=j)
               for i,row in enumerate(A))
        for t,v in types(allm).items():
            s=tuple(j for j in t if j>1)
            k2=sum(s)
            central=prod(j**s.count(j)*factorial(s.count(j)) for j in set(s))
            B=(2**(k2-2*s.count(2))*F2**len(s)*op**(k2-2*len(s))*d**(n-k2))
            check(sq(v)*central**2<=B**2, "cardioid sieve test")
        h=len(l)
        mu=tuple(j-1 for j in l if j>1)
        m=n-h
        f0=chi(mu,(1,)*m)
        D=prod(1+F(l[i]-1,h-i) for i in range(h))
        check(D==F(comb(n,h)*f0,f), "column dimension ratio")
        avg=0
        avdet=0
        for S in range(1<<n):
            if S.bit_count()!=h: continue
            a=det(S)[0]
            avdet+=a
            v=val(allm^S,mu)
            check(0<=v[0]<=f0*per(allm^S)[0] and v[1]==0,"complement")
            avg+=a*v[0]
        check(avg>=o[0], "induced occurrence")
        check(F(o[0],f)<=D*p*F(avdet,comb(n,h)*d**h), "column comparison")
        # Bernoulli mean determinant, multiplied by (2n)^n d^n
        mix=sum(h**S.bit_count()*(2*n-h)**(n-S.bit_count())*
                d**(n-S.bit_count())*det(S)[0] for S in range(1<<n))
        check(avdet*(2*n)**n*d**(n-h)<=2*comb(n,h)*mix, "Bernoulli bound")
    types.cache_clear()
    alt.cache_clear()
    return o,raw,z,f

def circulant(n):
    # nI-J plus a norm <= 2 Hermitian circulation killing the ones.
    return [[(n-1,0) if i==j else
             (-1,int((j-i)%n==1)-int((i-j)%n==1))
             for j in range(n)] for i in range(n)]

def gram(n,r):
    rows=[]
    for i in range(n):
        v=[Z]*r
        if i<r: v[i]=(5,0)
        else:
            v[i%r]=(3,0)
            v[(i+1)%r]=((4,0),(0,4),(-4,0),(0,-4))[i%4]
        rows.append(v)
    return [[sm(mul(cj(x),y) for x,y in zip(a,b)) for b in rows] for a in rows]

def cycle_graph(l):
    n=sum(l)
    A=[[(6,0) if i==j else Z for j in range(n)] for i in range(n)]
    a=0
    for i,h in enumerate(l):
        k=2*(h-i)-1
        if k<=0: break
        if k>1:
            for j in range(k):
                x,y=a+j,a+(j+1)%k
                A[x][y]=(1,int(j==0))
                A[y][x]=cj(A[x][y])
        a+=k
    return A

def matrix_checks(l):
    n=sum(l)
    char_checks(l)
    A=cycle_graph(l)
    o,u,z,f=evaluate(A,l,True,6)
    check(u!=Z, "nonzero split correction on oriented test")
    idx=[1,0]+list(range(2,n))
    v,d,_,_=evaluate([[A[i][j] for j in idx] for i in idx],l)
    check(v==o and d==sc(-1,u), "odd relabel")
    tiny=[[(600,0) if i==j else A[i][j] for j in range(n)] for i in range(n)]
    evaluate(tiny,l,True,600)
    for r in (2,3):
        B=gram(n,r)
        evaluate(B,l,True,25)
    B=circulant(n)
    den=n-1
    evaluate(B,l,True,den)
    # Real non-PSD polar test: M=I+2R has eigenvalue -1 on ones,
    # positive spectrum on its complement. Use common denominator n*den.
    M=[[sc(n,add(sc(2,x),(-den*int(i==j),0))) for j,x in enumerate(row)]
       for i,row in enumerate(B)]
    H=[[add(x,(2*den,0)) for x in row] for row in M]
    v,d,_,_=evaluate(M,l)
    w,e,_,_=evaluate(H,l)
    for sig in (1,-1):
        b=w[0]+sig*v[0]
        check(w[1]==v[1]==d[1]==e[1]==0 and b>=0 and
              b*b>=z*(e[0]+sig*d[0])**2, "exact polar, real parameter")
    # Complex parameter: R Hermitian, zero diagonal, R^2=I,
    # M=I+(3i/4)R, |M|=5I/4.  Entries below scaled by 4.
    check(n%2==0, "test uses even order")
    M=[[(4,0) if i==j else Z for j in range(n)] for i in range(n)]
    for i in range(0,n,2):
        M[i][i+1]=(-3,0)
        M[i+1][i]=(3,0)
    v,d,_,_=evaluate(M,l)
    b=(5**n*f)**2-sq(v)-z*sq(d)
    h=2*(v[0]*d[0]+v[1]*d[1])
    check(b>=0 and b*b>=z*h*h, "exact polar, imaginary parameter")

if __name__=="__main__":
    certificate()
    for l in ((3,2,1),(3,3,2),(4,2,1,1),(4,3,2,1),(5,2,1,1,1)):
        matrix_checks(l)
    print("Split regimes (i)-(iii) and entropy bound rational certificate and matrix tests passed.")
