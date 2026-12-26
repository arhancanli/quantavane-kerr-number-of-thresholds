"""The identities of complete.py and sectors.py again, by another method (Section 8 of the paper): no common code, coordinates in place of the frame, and without the formulas S20, S21 of Dias and Santos (2610.40780).
Arithmetic modulo the prime p=2147483629 (= 1 mod 4, so i exists), truncated power series at a random point (x0,y0); x = r, kappa = M, c = a, field mass 1. An argument sets the random numbers.
PART 1. Unknown: the 6 coordinate components h_xx,h_xy,h_yy,h_tt,h_tf,h_ff of a class S tensor on Kerr (coordinates t,x,y=cos,phi), Taylor coefficients up to order 5: 126 numbers.
 Conditions: trace 0 (order<=5), divergence 0 (order<=4), linearised Ricci tensor (from the variation of the Christoffel symbols) 2dRic+h=0 (order<=3).
 Claim: on the solutions of these linear conditions the three rows d_x[(D_x+K2)O]+2K1 O-4x O vanish at the point. Test: the rank does not grow when the rows are added.
 Controls: with 5x the rank grows; the component h_ll and the rows omega_1, omega_2 are not 0 on the solutions.
PART 2. K1K2=K2K1 and K1(K1^4-(5nu+4)K1^2+4nu^2+10nu+4-18c^2)=0 on solutions of K2 g=nu g, by power series in y. Control 17.
PART 3. Radial chain G_2..G_-2 for a random lam, nu, kappa, c^2 from the quartic: Op_2 G_-2=4G_-1 and first integral of G_-2 with -lam. Control +lam.
LIMITS: all exact zeros; every control nonzero."""
import numpy as np, sys, time, random
p=2147483629; t0=time.time(); random.seed(int(sys.argv[1]) if len(sys.argv)>1 else 7); R=lambda:random.randrange(2,p-2)
while True:
    I=pow(R(),(p-1)//4,p)
    if I*I%p==p-1: break
inv=lambda a:pow(int(a)%p,p-2,p); n=5; hf=inv(2)
def mul(a,b):
    if a is None or b is None: return None
    out=np.zeros(np.broadcast_shapes(a.shape,b.shape),dtype=np.int64)
    if a.ndim>b.ndim: a,b=b,a
    for i in range(n+1):
        for j in range(n+1-i):
            c=a[...,i,j]
            if np.any(c): out[...,i:,j:]=(out[...,i:,j:]+c[...,None,None]*b[...,:n+1-i,:n+1-j]%p)%p
    for i in range(n+1): out[...,i,n+1-i:]=0
    return out
def add(*L):
    r=None
    for c,a in L:
        if a is None: continue
        r=(c%p)*a%p if r is None else (r+(c%p)*a%p)%p
    return r
def dv(a,v):
    if a is None or v in (0,3): return None
    o=np.zeros_like(a)
    if v==1: o[...,:-1,:]=a[...,1:,:]*np.arange(1,n+1)[:,None]%p
    else: o[...,:,:-1]=a[...,:,1:]*np.arange(1,n+1)%p
    return o
def cst(c): a=np.zeros((n+1,n+1),dtype=np.int64); a[0,0]=c%p; return a
def recip(a):
    r=cst(inv(a[0,0]))
    for _ in range(3): r=mul(r,add((2,cst(1)),(-1,mul(a,r))))
    return r
x0,y0,k,c=R(),R(),R(),R(); X=cst(x0); X[1,0]=1; Y=cst(y0); Y[0,1]=1; one=cst(1)
De=add((1,mul(X,X)),(-2*k,X),(c*c,one)); D=add((1,one),(-1,mul(Y,Y))); Sg=add((1,mul(X,X)),(c*c,mul(Y,Y))); iS,iDe,iD=recip(Sg),recip(De),recip(D)
w0=[one,None,None,add((-c,D))]; w3=[cst(-c),None,None,add((1,mul(X,X)),(c*c,one))]
g=[[add((-1,mul(mul(De,iS),mul(w0[a],w0[b]))),(1,mul(mul(D,iS),mul(w3[a],w3[b])))) for b in range(4)] for a in range(4)]; g[1][1]=mul(Sg,iDe); g[2][2]=mul(Sg,iD)
det=recip(add((1,mul(g[0][0],g[3][3])),(-1,mul(g[0][3],g[0][3])))); gi=[[None]*4 for _ in range(4)]
gi[0][0]=mul(g[3][3],det); gi[3][3]=mul(g[0][0],det); gi[0][3]=gi[3][0]=add((-1,mul(g[0][3],det))); gi[1][1]=mul(De,iS); gi[2][2]=mul(D,iS); R4=range(4)
Gam=[[[add(*[(hf,mul(gi[q][d],add((1,dv(g[d][b],a)),(1,dv(g[d][a],b)),(-1,dv(g[a][b],d))))) for d in R4]) for b in R4] for a in R4] for q in R4]   # Gam[q][a][b]
nz=lambda a:a is not None and np.any(a)
def ricci(G,dG=None):
    """Ricci tensor of G, or its first variation along dG"""
    o=[[None]*4 for _ in R4]; H=G if dG is None else dG
    for a in R4:
        for b in R4:
            L=[(1,dv(H[q][a][b],q)) for q in R4]+[(-1,dv(H[q][q][a],b)) for q in R4]
            for q in R4:
                for d in R4:
                    L.append((1,mul(G[q][q][d],H[d][a][b]))); L.append((-1,mul(G[q][b][d],H[d][q][a])))
                    if dG is not None: L.append((1,mul(H[q][q][d],G[d][a][b]))); L.append((-1,mul(H[q][b][d],G[d][q][a])))
            o[a][b]=add(*L)
    return o
low=lambda a,m:[(i,j) for i in range(m+1) for j in range(m+1-i)]
bg=ricci(Gam); flat=all(a is None or not any(a[i,j] for i,j in low(a,n-2)) for r in bg for a in r); print('Kerr metric Ricci flat:',flat)
# basis of h
mon=low(None,n); B=6*len(mon); h=[[None]*4 for _ in R4]; idx=0
for (a,b) in ((1,1),(1,2),(2,2),(0,0),(0,3),(3,3)):
    A=np.zeros((B,n+1,n+1),dtype=np.int64)
    for i,j in mon: A[idx,i,j]=1; idx+=1
    h[a][b]=h[b][a]=A
Dh=[[[add((1,dv(h[a][b],q)),*[(-1,mul(Gam[d][q][a],h[d][b])) for d in R4],*[(-1,mul(Gam[d][q][b],h[a][d])) for d in R4]) for b in R4] for a in R4] for q in R4]
dG=[[[add(*[(hf,mul(gi[q][d],add((1,Dh[a][d][b]),(1,Dh[b][d][a]),(-1,Dh[d][a][b])))) for d in R4]) for b in R4] for a in R4] for q in R4]
dR=ricci(Gam,dG); tr=add(*[(1,mul(gi[a][b],h[a][b])) for a in R4 for b in R4]); Z=[add(*[(1,mul(gi[a][d],Dh[a][d][b])) for a in R4 for d in R4]) for b in R4]
C=[tr[:,i,j] for i,j in mon]
for z in Z:
    if z is not None: C+=[z[:,i,j] for i,j in low(z,n-1)]
for a in R4:
    for b in range(a,4):
        e=add((2,dR[a][b]),(1,h[a][b]))
        if e is not None: C+=[e[:,i,j] for i,j in low(e,n-2)]
C=np.array(C)%p
def rank(M):
    M=M.copy()%p; r=0
    for col in range(M.shape[1]):
        piv=np.nonzero(M[r:,col])[0]
        if len(piv)==0: continue
        q=r+piv[0]; M[[r,q]]=M[[q,r]]; M[r]=M[r]*inv(M[r,col])%p
        for i in np.nonzero(M[:,col])[0]:
            if i!=r: M[i]=(M[i]-M[i,col]*M[r]%p)%p
        r+=1
        if r==M.shape[0]: break
    return r
# frame quantities
l=[mul(add((1,mul(X,X)),(c*c,one)),iDe),one,None,add((c,iDe))]
def comp(s):
    """s=+1: with M=sqrt2 zetabar sin m; s=-1: with its conjugate. returns (omega_1, omega_2)"""
    J=s*I%p; zb=add((1,X),(J*c,Y)); izb=recip(zb); M=[add((J*c,D)),None,add((-1,D)),cst(J)]
    F=lambda a,b,d:add((1,Dh[a][b][d]),(-1,Dh[b][a][d]))
    con=lambda u,v,w:add(*[(1,mul(mul(mul(u[a],v[b]),w[d]),F(a,b,d))) for a in R4 for b in R4 for d in R4 if u[a] is not None and v[b] is not None and w[d] is not None])
    o1=mul(con(l,M,l),mul(izb,iD)); Fm=mul(con(l,M,M),add((hf,mul(mul(iD,iD),mul(izb,izb)))))
    return o1,add((-hf,mul(izb,dv(o1,2))),(-1,dv(Fm,1)),(-1,mul(izb,Fm)))
o0=add(*[(1,mul(mul(l[a],l[b]),h[a][b])) for a in R4 for b in R4 if l[a] is not None and l[b] is not None]); o1,o2=comp(1); b1,b2=comp(-1); e=I*c%p
def K1(o,Y,D,d,mul):
    o2,o1,o0,b1,b2=o
    return (add((-2*e,mul(Y,o2)),(-1,d(o1))),add((4,mul(Y,o2)),(-1,mul(D,d(o2))),(-e,mul(Y,o1)),(3*hf,d(o0))),add((-2,mul(Y,add((1,o1),(1,b1)))),(1,mul(D,add((1,d(o1)),(1,d(b1)))))),
            add((4,mul(Y,b2)),(-1,mul(D,d(b2))),(e,mul(Y,b1)),(3*hf,d(o0))),add((2*e,mul(Y,b2)),(-1,d(b1))))
def K2(o,Y,D,d,mul):
    o2,o1,o0,b1,b2=o
    L=lambda g,s:add((1,mul(D,d(d(g)))),(-2*(s+1),mul(Y,d(g))),(-s*(s+1),g),(e*e,mul(mul(Y,Y),g)))
    return (add((1,L(o2,2)),(-2*e,o1)),add((1,L(o1,1)),(2*e,mul(D,o2)),(3*e,o0)),add((1,L(o0,0)),(-2*e,mul(D,o1)),(2*e,mul(D,b1))),add((1,L(b1,1)),(-2*e,mul(D,b2)),(-3*e,o0)),add((1,L(b2,2)),(2*e,b1)))
dy_=lambda a:dv(a,2); om=(o2,o1,o0,b1,b2); k1,k2=K1(om,Y,D,dy_,mul),K2(om,Y,D,dy_,mul); Dp=add((2,X),(-2*k,one))
def rows(q):
    out=[]
    for f,a,b in zip(om,k1,k2):
        f1=dv(f,1); G=add((1,mul(De,dv(f1,1))),(3,mul(Dp,f1)),(6,f),(-1,mul(mul(X,X),f)),(1,b)); out.append(add((1,dv(G,1)),(2,a),(-q,mul(X,f)))[:,0,0])
    return out
r0=rank(C); T=[rank(np.vstack([C,t[None]])) for t in rows(4)]; T5=[rank(np.vstack([C,t[None]])) for t in rows(5)]; O=[rank(np.vstack([C,t[None,:,0,0]])) for t in om]
ok1=flat and all(t==r0 for t in T) and all(t==r0+1 for t in T5) and all(t==r0+1 for t in O)
print('part 1: unknowns',B,'rank of the conditions',r0,'| with the rows s=2..-2:',T,'| control 5x:',T5,'| components themselves:',O,ok1,'%.1fs'%(time.time()-t0))
# ---- one variable series
m=24
def m1(a,b):
    o=[0]*m
    for i,u in enumerate(a):
        if u:
            for j in range(m-i): o[i+j]=(o[i+j]+u*b[j])%p
    return o
def a1(*L): return [sum(cf*a[i] for cf,a in L)%p for i in range(m)]
d1=lambda a:[(i+1)*a[i+1]%p for i in range(m-1)]+[0]
S=lambda *v:list(v)+[0]*(m-len(v))
add=lambda *L:a1(*L); y1=R(); Y=S(y1,1); D=S((1-y1*y1)%p,-2*y1%p,p-1); arg=(Y,D,d1,m1)
o=[[R() for _ in range(m)] for _ in range(5)]; A=K1(K2(o,*arg),*arg); Bb=K2(K1(o,*arg),*arg); com=all(a[:10]==b[:10] for a,b in zip(A,Bb))
nu=R(); sol=[[R(),R()]+[0]*(m-2) for _ in range(5)]
for q in range(2,m):                                    # K2 g = nu g order by order
    res=[a1((1,a),(-nu,b)) for a,b in zip(K2(sol,*arg),sol)]
    for i in range(5): sol[i][q]=-res[i][q-2]*inv(D[0]*q*(q-1))%p
def quint(s18):
    f=[sol]
    for _ in range(5): f.append([a[:] for a in K1(f[-1],*arg)])
    return [a1((1,f[5][i]),(-(5*nu+4),f[3][i]),(4*nu*nu+10*nu+4+s18*e*e,f[1][i]))[:8] for i in range(5)]
q18=all(not any(t) for t in quint(18)); q17=all(not any(t) for t in quint(17)); print('part 2: commute',com,'| quintic',q18,'| control 17 rejected',not q17)
la,ka,x1=R(),R(),R(); C2=(pow(la,4,p)-(5*nu+4)*la*la+4*nu*nu+10*nu+4)*inv(18)%p; X=S(x1,1); De=a1((1,m1(X,X)),(-2*ka,X),(C2,S(1))); Dp=d1(De); th=inv(3)
def quart(l):
    X2=m1(X,X); X3=m1(X2,X)
    return a1((1,m1(X2,X2)),(2*l,X3),(2*l*l-2*nu-4,X2),(4*th*l**3-10*th*l*nu-8*th*l+8*ka,X),(2*th*l**4-8*th*l*l*nu-4*th*l*l+4*ka*l+nu*nu+2*nu-6*C2,S(1)))
A0=quart(la); f0,t_=R(),R(); j0=(4*A0[0]*t_+De[0]*2*A0[2]*f0)*inv(A0[1])%p; F,J,T3=[f0],[j0],[t_]; e1=[(nu+2-x1*x1)%p,-2*x1%p,p-1]
for q in range(m-1):
    g=lambda a,i:a[i] if 0<=i<len(a) else 0
    F.append((g(J,q)-sum(2*Dp[i]*g(F,q-i) for i in range(2))-sum(De[i]*(q-i+1)*g(F,q-i+1) for i in range(1,3) if q-i+1>=0))*inv(De[0]*(q+1))%p)
    J.append((4*g(T3,q)-sum(e1[i]*g(F,q-i) for i in range(3)))*inv(q+1)%p); T3.append(((x1-la*hf)*g(F,q)+g(F,q-1))*inv(q+1)%p)
op=lambda s,G:a1((1,m1(De,d1(d1(G)))),(s+1,m1(Dp,d1(G))),(s*(s+1)+nu,G),(-1,m1(m1(X,X),G)))
def over(a):
    o=[]
    for q in range(m): o.append((a[q]-sum(De[i]*o[q-i] for i in range(1,3) if q>=i))*inv(De[0])%p)
    return o
G1=op(2,F); G0=a1((1,op(1,G1)),(-4,m1(De,F))); Gm=over(a1((1,op(0,G0)),(-6,m1(De,G1)))); G2=over(a1((1,op(1,Gm)),(-6,G0))); k9=8
ch=a1((1,op(2,G2)),(-4,Gm))[:k9]
def fi(l):
    A=quart(l); return a1((1,m1(A,op(2,G2))),(-1,m1(d1(A),a1((1,m1(De,d1(G2))),(2,m1(Dp,G2))))),(1,m1(De,m1(d1(d1(A)),G2))))[:k9], a1((1,d1(op(2,G2))),(-4,m1(X,G2)),(2*l,G2))[:k9]
z=lambda t:not any(t); u,v=fi(-la); u2,v2=fi(la); g41=z(a1((1,G1),(-4,T3))[:k9]); ok3=g41 and z(ch) and z(u) and z(v) and not z(u2) and not z(v2)
print('part 3: G_1=4T',g41,'| Op_2G_-2=4G_-1',z(ch),'| first integral and T-equation with -lam',z(u),z(v),'| control +lam rejected',not z(u2),not z(v2))
ok=ok1 and com and q18 and not q17 and ok3; print('%.1fs'%(time.time()-t0)); print('RESULT ALL CHECKS PASSED' if ok else 'RESULT FAILED'); sys.exit(0 if ok else 1)
