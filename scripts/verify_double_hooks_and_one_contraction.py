from fractions import Fraction as F
from functools import lru_cache
from math import factorial as fac, comb, prod
from itertools import permutations
from random import Random
import sys

rng = Random(9287741)
cache = lru_cache(None)

def ck(ok, message):
    if not ok:
        raise RuntimeError(message)

def ge_root(x, q, message):
    ck(q >= 0 and x >= 0 and x*x >= q, message)

def add(a,b):
    return (a[0]+b[0], a[1]+b[1])

def mul(a,b):
    x,y=a
    u,v=b
    return (x*u-y*v, x*v+y*u)

def conj(a):
    return (a[0],-a[1])

def scale(c,a):
    return (c*a[0],c*a[1])

def abs2(a):
    return a[0]*a[0]+a[1]*a[1]

zero=(0,0)
one=(1,0)

def bits(s):
    while s:
        b=s & -s
        yield b.bit_length()-1
        s-=b

def subs(s):
    x=s
    while True:
        yield x
        if not x:
            break
        x=(x-1)&s

def shuffle(s,t):
    return (-1)**(sum((t % (1<<i)).bit_count() for i in bits(s)) % 2)

def parity(seq):
    return (-1)**(sum(x>y for i,x in enumerate(seq) for y in seq[i+1:])%2)

def detint(M):
    a=[row[:] for row in M]
    n=len(a)
    sign=1
    prev=1
    for i in range(n-1):
        j=next((j for j in range(i,n) if a[j][i]), None)
        if j is None:
            return 0
        if i!=j:
            a[j],a[i]=a[i],a[j]
            sign=-sign
        p=a[i][i]
        for u in range(i+1,n):
            for v in range(i+1,n):
                a[u][v]=(a[u][v]*p-a[u][i]*a[i][v])//prev
        prev=p
    return sign*a[-1][-1]

def modrank(B):
    # Reduction in Z[i] with i -> 10 in F_101.
    a=[[(x+10*y)%101 for x,y in row] for row in B]
    r=0
    for j in range(len(B[0])):
        h=next((i for i in range(r,len(a)) if a[i][j]),None)
        if h is None:
            continue
        a[r],a[h]=a[h],a[r]
        d=pow(a[r][j],99,101)
        for i in range(r+1,len(a)):
            c=a[i][j]*d%101
            if c:
                a[i]=[(u-c*v)%101 for u,v in zip(a[i],a[r])]
        r+=1
    return r

def grams(B):
    return [[(sum(x*u+y*v for (x,y),(u,v) in zip(a,b)),
              sum(x*v-y*u for (x,y),(u,v) in zip(a,b)))
             for b in B] for a in B]

def dense(n,r,near=False):
    while True:
        B=[[(rng.randint(-2,2)+(1000 if near and i==j else 0),
             rng.randint(-2,2)) for j in range(r)] for i in range(n)]
        if all(any(z!=zero for z in row) for row in B) and modrank(B)==r:
            return B

def sample(n,r,kind):
    if kind=="dense" or kind=="near":
        return grams(dense(n,r,kind=="near"))
    if kind=="circ" or kind=="singcirc":
        B=[[zero]*n for _ in range(n)]
        for j in range(n):
            B[j][j]=(1,0) if kind=="singcirc" else (4,0)
            B[j][(j+1)%n]=(-1,0) if kind=="singcirc" else (1,1)
        ck(modrank(B)==r,"circulant rank")
        return grams(B)
    # Independent orthogonal components, with generic low-rank Grams
    # inside each; rank exactly r, also after shuffling the labels.
    widths=[]
    left=r
    while left:
        w=rng.randint(1,min(left,3 if kind=="block" else 1))
        widths.append(w)
        left-=w
    sizes=widths[:]
    for _ in range(n-r):
        sizes[rng.randrange(len(sizes))]+=1
    B=[]
    pos=0
    for m,w in zip(sizes,widths):
        for row in dense(m,w):
            B.append([zero]*pos+row+[zero]*(r-w-pos))
        pos+=w
    rng.shuffle(B)
    return grams(B)

@cache
def char(lam,typ):
    # Murnaghan--Nakayama, beta-number form.
    if not typ:
        return int(not lam)
    r=len(lam)
    a=tuple(x+r-1-i for i,x in enumerate(lam))
    h=typ[0]
    ans=0
    for i,x in enumerate(a):
        y=x-h
        if y<0 or y in a:
            continue
        b=sorted(a[:i]+(y,)+a[i+1:],reverse=True)
        mu=tuple(v for j,z in enumerate(b) if (v:=z-(r-1-j))>0)
        ans+=(-1)**sum(y<z<x for z in a)*char(mu,typ[1:])
    return ans

@cache
def partitions(n,m):
    if not n:
        return ((),)
    return tuple((j,)+b for j in range(1,min(n,m)+1)
                 for b in partitions(n-j,j))

def verify_giambelli(k):
    n=2*k
    lam=(k,2)+(1,)*(k-2)
    eta=(k,)+(1,)*(k-1)
    for ty in partitions(n,n):
        # Character of h_k e_k: choose cycles on the sign side.
        s=[1]+[0]*k
        for j in ty:
            for v in range(k,j-1,-1):
                s[v]+=(-1)**(j-1)*s[v-j]
        term=0
        if 1 in ty:
            term=ty.count(1)*char(eta,ty[:-1])
        ck(char(lam,ty)==term-s[k],"Giambelli character")

def engine(A):
    n=len(A)
    full=(1<<n)-1
    diag=[A[i][i][0] for i in range(n)]
    # Exact complex multiplication can be packed modulo b^2+1, i -> b.
    # Every decoded coefficient of a cycle sum has magnitude < b/4.
    m=max(abs(x)+abs(y) for row in A for x,y in row)
    b=1<<(4*fac(n)*max(m,1)**n).bit_length()
    mod=b*b+1
    enc=[[(x+b*y)%mod for x,y in row] for row in A]
    def dec(z):
        z%=mod
        if 2*z>mod:
            z-=mod
        x=z%b
        if 2*x>b:
            x-=b
        return (x,(z-x)//b)
    @cache
    def vol(s):
        if not s:
            return 1
        t=s & -s
        return diag[t.bit_length()-1]*vol(s-t)
    cm=[0]*n
    rankone={}
    for i in range(n):
        if cm[i]:
            continue
        todo=[i]
        mask=1<<i
        while todo:
            u=todo.pop()
            for v in range(n):
                if not (mask>>v & 1) and A[u][v]!=zero:
                    mask|=1<<v
                    todo.append(v)
        for u in bits(mask):
            cm[u]=mask
        rankone[mask]=all(abs2(A[u][v])==diag[u]*diag[v]
                          for u in bits(mask) for v in bits(mask))
    @cache
    def path(s,j):
        # All paths starting at the minimum, ending at j; unsigned and
        # signed by the parity of the order of vertices on the path.
        L=s & -s
        if s==L:
            return (1,1)
        if L==1<<j:
            return (0,0)
        t=s-(1<<j)
        z=w=0
        for h in bits(t):
            c,d=path(t,h)
            u=enc[h][j]
            z+=c*u
            w+=d*u
        return z%mod, ((-w if (s>>(j+1)).bit_count()%2 else w)%mod)
    @cache
    def cyc(s):
        # Sum of cycles; sum signed using the increasing order on s.
        L=s & -s
        i=L.bit_length()-1
        h=s.bit_count()
        C=cm[i]
        if s & ~C:
            return (0,zero)
        if rankone[C] or h==1:
            z=fac(h-1)*vol(s)
            return (z,(z if h<=2 else 0,0))
        z=w=0
        for j in bits(s-L):
            c,d=path(s,j)
            u=enc[j][i]
            z+=c*u
            w+=d*u
        v=dec(z)
        ck(v[1]==0,"nonreal cycle sum")
        return v[0],dec(w)
    @cache
    def pd(s):
        if not s:
            return (1,1)
        L=s & -s
        C=cm[L.bit_length()-1]
        if s & ~C:
            p,d=pd(s&C)
            q,e=pd(s&~C)
            return (p*q,d*e)
        if rankone[C]:
            h=s.bit_count()
            return (fac(h)*vol(s),vol(s) if h==1 else 0)
        p=d=0
        for t in subs(s-L):
            c=cyc(L+t)[0]
            if c:
                q,e=pd(s-L-t)
                p+=c*q
                d+=(-c if t.bit_count()%2 else c)*e
        return (p,d)
    @cache
    def types(s):
        if not s:
            return {():1}
        L=s & -s
        out={}
        for t in subs(s-L):
            c=cyc(L+t)[0]
            if c:
                h=t.bit_count()+1
                for ty,v in types(s-L-t).items():
                    q=tuple(sorted((h,)+ty,reverse=True))
                    out[q]=out.get(q,0)+c*v
        return out
    return diag,vol,cyc,pd,types

@cache
def lists9(h):
    return tuple(s for s in range(512) if s.bit_count()==h)

def explicit_alt(A,s):
    a=list(bits(s))
    z=zero
    for tail in permutations(a[1:]):
        order=(a[0],)+tail
        u=one
        for j,x in enumerate(order):
            u=mul(u,A[x][order[(j+1)%len(a)]])
        z=add(z,scale(parity(tail),u))
    return z

def nine(A,r):
    diag,vol,cyc,pd,types=engine(A)
    full=511
    norm=vol(full)
    M=types(full)
    def imm(lam):
        return F(sum(v*char(lam,q) for q,v in M.items()),
                 char(lam,(1,)*9))
    I=imm((3,3,3))
    X=imm((4,3,2))
    Z=imm((3,3,2,1))
    P=pd(full)[0]
    ck(P==sum(M.values()),"per type expansion")
    # Direct split conjugator signs by cycle orders, versus the
    # normalized product of the two smaller twisted cycle sums.
    direct={s:explicit_alt(A,s) for h in (3,5) for s in lists9(h)}
    z=zero
    small=F(0)
    for s in lists9(5):
        for j in bits(full-s):
            u=1<<j
            t=full-s-u
            sign=shuffle(s,t)*shuffle(s|t,u)
            z=add(z,scale(sign*diag[j],mul(direct[s],direct[t])))
            a,b=cyc(s)[1],cyc(t)[1]
            ck(a[1]==b[0]==0,"hook parity")
            small+=F(sign*diag[j]*a[0]*b[1],6*2)
    ck(z[0]==0 and F(z[1],42)==144*small/504,"5+3+1 product")
    dsq=15*F(z[1],42)**2
    ge_root(I,dsq,"split positivity")
    ge_root(2*X-Z-I,dsq,"one-contraction split bound")
    d={s:F(pd(s)[1],vol(s)) for s in lists9(3)}
    ck(all(0<=v<=1 for v in d.values()),"triple determinant")
    V2=F(detint([[abs2(u) for u in row] for row in A]),norm*norm)
    S=W=F(0)
    for s in lists9(3):
        if r<=3:
            inds=list(bits(s))
            t=sum(F(abs2(A[i][j]),diag[i]*diag[j])
                  for i in inds for j in inds if i<j)
            ck(t*(1-t/3)<=F(6,5)*(1-d[s]),"triple t estimate")
        for t in lists9(3):
            if s&t:
                continue
            u=full-s-t
            f=d[s]*d[t]
            W+=f
            S+=f*d[u]
            if r<=3:
                # Exact (6), squared.
                ck(V2<=F(12,25)*(3-d[s]-d[t]-d[u])**2,"contrast volume")
    ck(I<=norm*S/42 and S<=1680,"column sign cut")
    ge_root(80*norm-I,dsq,"large P cutoff cost")
    if r<=3:
        ck(I==norm*S/42,"rank three column equality")
        ck(dsq==F(fac(9),42**3)*norm**2*V2,"rank three volume identity")
        ck(V2<=3*F(3,4)**8,"eight contrasts")
        ck(W<=216 and S<=W,"Cauchy-Binet budget")
        ge_root(216-S,F(100,441)*S*S*V2,"rank three slack")
        ck(P>27*norm,"rank three permanent")
        ge_root(F(P,5)-I,dsq,"factor five")
    if r<=4:
        ge_root(P-I,dsq,"rank four closure")
    # Probe actual dominance also in the unresolved range.
    ge_root(P-I,dsq,"counterexample to square dominance")
    return int(P+Z<2*X)

def constants(k):
    p=F(k*k,(k-1)**2)
    t=F(k,k-1)**(k-1)/k
    rho2=F(2*k-1,4*k*((k-1)//2+1))*(k*t)
    return p,t,p*p*rho2

def even(A):
    n=len(A)
    k=n//2
    diag,vol,cyc,pd,types=engine(A)
    full=(1<<n)-1
    P=pd(full)[0]
    f0=comb(n-2,k-1)
    p,t,alpha2=constants(k)
    fbar=ps=db=0
    tw=zero
    for j in range(n):
        s=full-(1<<j)
        ps+=diag[j]*pd(s)[0]
        # Invert e_h h_(m-h) = hook_h + hook_(h-1)
        # by alternating summation, up to h=k-1.
        vals=[0]*k
        for l in subs(s):
            h=l.bit_count()
            if h<k:
                vals[h]+=pd(l)[1]*pd(s-l)[0]
        fbar+=diag[j]*sum((-1)**(k-1-h)*a for h,a in enumerate(vals))
        db+=diag[j]*vals[-1]
        tw=add(tw,scale((-1)**j*diag[j],cyc(s)[1]))
    barP=F(ps,n)
    barI=F(fbar,n*f0)
    D=F(db,n*comb(n-1,k-1))
    E=0
    for s in range(full+1):
        if s.bit_count()!=k:
            continue
        d=pd(s)[1]
        a=F(sum(diag[i]*pd(s-(1<<i))[1] for i in bits(s)),k)
        ck(a<=t*vol(s)+(1-t)*d,"simplex minor bound")
        E+=d*pd(full-s)[0]
    E=F(E,comb(n,k))
    I=p*barI-(p-1)*E
    dsq=p*p*F((n-1)*abs2(tw),(n*f0)**2)
    ck(barI<=D<=barP<=P,"hook or Lieb comparison")
    ge_root(barP-D,dsq/alpha2,"fixed-point cost")
    c=t/(1-t)
    ck(D-E<=c*(P-D),"deletion det slack")
    ck(P-I>=(1-(p-1)*c)*(P-D),"ordinary double-hook gap")
    if k>=7:
        ge_root(P-I,alpha2*(P-D)**2,"all-orders cost")
    ge_root(P-I,dsq,"even split dominance")
    return int(D<I)

def numeric_lemmas():
    ck(F(6,5)**2>1,"rational arithmetic")
    ck(F(fac(9),42**3)<F(9,4)**2,"volume coefficient")
    ck(3*F(3,4)**8 < F(9,16)**2,"volume interval")
    ck(F(12,25)<F(7,10)**2,"contrast constant")
    for v in (F(0),F(9,16)):
        ck(F(36,7)/(1+10*v/21)+9*v/4<F(27,5),"convex endpoints")
    etop=sum(F(1,fac(j)) for j in range(6))+F(1,fac(6))*F(7,6)
    ck(etop<F(68,25) and F(68,25)**27<F(prod(range(3,12)),27)**2,
       "Wick-Jensen constant")
    ck(F(comb(11,9),comb(12,9))==F(1,4) and
       comb(6,3)==20,"projection dimensions")
    p,t,al=constants(7)
    a=1-(p-1)*t/(1-t)
    ck(a>0 and a*a>al,"k=7 exact comparison")
    ck(F(64,49)**2*F(3,8)<F(40,49)**2 and
       (F(64,49)-1)*F(3,5)==F(9,49),"k>=8 constants")
    for k in range(8,101):
        p,t,al=constants(k)
        ge_root(1-(p-1)*t/(1-t),al,"sampled all-k constants")

def main():
    numeric_lemmas()
    for k in (5,6,7,8):
        verify_giambelli(k)
    for n in (9,10,12,14,16):
        seen=set()
        probe=0
        count=0
        def run(r,kind):
            nonlocal count,probe
            A=sample(n,r,kind)
            ck(all(A[i][i][0]>0 for i in range(n)),"zero row")
            probe+=(nine(A,r) if n==9 else even(A))
            count+=1
            seen.add(r)
        # Both dense and reducible tests. The bulk tests at large
        # orders use components to keep exact enumeration practical.
        full_sweep = "--full" in sys.argv
        extra_n = 216 if full_sweep else 36
        for r in range(1,n+1):
            run(r,"dense" if n<=12 or (full_sweep and n<=14) or r in (1,n//2,n) else "block")
        if n<=14 or full_sweep:
            run(n,"circ")
            run(n-1,"singcirc")
            run(n,"near")
        for j in range(extra_n):
            r=j%n+1
            kind=("dense" if n==9 and j%3 else
                  "block" if (j%3 or n==9) else "rays")
            run(r,kind)
        ck(seen==set(range(1,n+1)) and count>=n+extra_n,"rank sweep")
        print("n =",n,"checked =",count,
              "diagnostic virtual-gap failures" if n==9 else
              "diagnostic Dbar<I count",probe,flush=True)

if __name__=="__main__":
    main()
