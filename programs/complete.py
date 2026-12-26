"""Identities for Theorem 6 (Section 8 of the paper) by exact computer algebra: integer polynomials, no random points. Polynomials, frame and connection as in tensor_identity.py. A second program is complete_second.py.
Names: units with field mass 1, omega_s = the functions Phi_s of the paper, thorn = d_r, eth = the derivative along the vector m, 4 A T-A' J+Delta A'' F = the first integral of the radial equations for every lambda.
h = ANY tensor of class S with trace 0: h_ll=u, h(L,M)=Delta D p, h(L,Mb)=Delta D pb, h(M,M)=h(Mb,Mb)=D^2 w, h_ln=h_mmb=q/Sigma^2 with five free functions u,p,pb,w,q of (r,y). e=ia, field mass 1.
omega_0=h_ll, sin omega_1=sqrt2 F_lml, sin^2 omega_2=2Psi0:=(eth-taubar')F_lml-(thorn-rhobar)F_lmm, F_abc=nabla_a h_bc-nabla_b h_ac.
TEST 1 (rows s=0,1,2): d_r[(D_r+K2)omega]+2 K1 omega-4 r omega = d_r(Sigma Y_s)+N_s with Y_s,N_s linear in E_ab=(2dRic[h]+h)_ab/2 and Z_a=div h (formulas S20, S21 of Dias and Santos 2610.40780,
 static axisymmetric case). So for E=Z=0 the transport identity holds. TEST 2: K1 K2=K2 K1. TEST 3: K1(K1^4-(5nu+4)K1^2+4nu^2+10nu+4+18e^2)=0 on the 10-dimensional space of local solutions of K2 S=nu S.
TEST 4: the first integral 4AT-A'J+Delta A''F of T'=(r-lambda/2)F, J'=4T-(nu+2-r^2)F, Delta F'=J-2Delta'F is constant if lambda=0 or the quartic holds. TEST 5: divergence of tensors with h_ll=h_lm=0.
CONTROLS (must fail): 4 r -> 5 r in test 1; coupling 3 -> 2 in test 2; 18 -> 17 in test 3."""
import sys,time
t0=time.time(); ctl=''
S=10; MASK=(1<<S)-1                                   # packed: r,y,k,e,N each 10 bits, then symbol 0..9
def mono(r=0,y=0,k=0,e=0,N=0,s=0): return r|y<<S|k<<2*S|e<<3*S|N<<4*S|s<<5*S
def pmul(a,b):
    if len(a)>len(b): a,b=b,a
    d={}; g=d.get
    for m,v in a.items():
        for n,w in b.items():
            q=m+n; d[q]=g(q,0)+v*w
    return {m:v for m,v in d.items() if v}
def padd(a,b,c=1):
    d=dict(a)
    for m,v in b.items():
        x=d.get(m,0)+c*v
        if x: d[m]=x
        else: d.pop(m,None)
    return d
def P(*t): # list of (coef, dict)
    d={}
    for c,kw in t: d=padd(d,{mono(**kw):c})
    return d
z=P((1,dict(r=1)),(-1,dict(e=1,y=1))); zb=P((1,dict(r=1)),(1,dict(e=1,y=1)))
De=P((1,dict(r=2)),(-2,dict(r=1,k=1)),(-1,dict(e=2))); D=P((1,{}),(-1,dict(y=2)))
B=[z,zb,De,D]; BD=[({0:1},P((-1,dict(e=1)))),({0:1},P((1,dict(e=1)))),(P((2,dict(r=1)),(-2,dict(k=1))),{}),({},P((-2,dict(y=1))))]  # d/dr, d/dy
def pdiv(a,i):
    """exact division by z, zb, Delta (monic in r) or D (leading -y^2); None if not divisible"""
    var,deg,tail={0:(0,1,{mono(e=1,y=1):1}),1:(0,1,{mono(e=1,y=1):-1}),2:(0,2,{mono(r=1,k=1):2,mono(e=2):1}),3:(S,2,{0:1})}[i]
    sg=-1 if i==3 else 1; lev={}
    for m,v in a.items(): lev.setdefault((m>>var)&MASK,{})[m]=v
    q={}; 
    for t in range(max(lev,default=0),-1,-1):
        L=lev.pop(t,None)
        if not L: continue
        if t<deg:
            if any(L.values()): return None
            continue
        for m,v in L.items():
            if v:
                n=m-(deg<<var); q[n]=sg*v
                for u,w in tail.items():
                    x=n+u; l=lev.setdefault((x>>var)&MASK,{}); l[x]=l.get(x,0)+v*w
    return q
class E:
    __slots__=('p','d')                                 # d=(a,b,d,g,h)
    def __init__(s,p,d=(0,0,0,0,0),norm=True):
        d=list(d)
        if not p: d=[0]*5
        elif norm:
            for i in range(4):
                while d[i]>0:
                    q=pdiv(p,i)
                    if q is None: break
                    p=q; d[i]-=1
            while d[4]>0 and all(v%2==0 for v in p.values()): p={m:v//2 for m,v in p.items()}; d[4]-=1
        s.p=p; s.d=tuple(d)
    def __bool__(s): return bool(s.p)
    def lift(s,d):
        p=s.p
        for i in range(4):
            for _ in range(d[i]-s.d[i]): p=pmul(p,B[i])
        h=d[4]-s.d[4]
        return {m:v<<h for m,v in p.items()} if h else p
    def __add__(a,b):
        if not a.p: return b
        if not b.p: return a
        d=tuple(max(x,y) for x,y in zip(a.d,b.d)); return E(padd(a.lift(d),b.lift(d)),d)
    def __neg__(a): return E({m:-v for m,v in a.p.items()},a.d,False)
    def __sub__(a,b): return a+(-b)
    def __mul__(a,b):
        if not a.p or not b.p: return O
        return E(pmul(a.p,b.p),tuple(x+y for x,y in zip(a.d,b.d)))
O=E({}); one=E({0:1})
def sm(L):
    """sum over a common denominator, normalised once"""
    L=[x for x in L if x.p]
    if not L: return O
    d=tuple(max(x.d[i] for x in L) for i in range(5)); p={}
    for x in L: p=padd(p,x.lift(d))
    return E(p,d)

NF,ND=5,8; sym=lambda f,i=0,j=0:1+f*ND*ND+ND*i+j; SH=5*S
def der(x,v):
    """d/dr (v=0) or d/dy (v=1); symbols are derivatives of free functions"""
    if not x.p: return O
    var=v*S; p0={}; st=(ND if v==0 else 1)<<SH
    for m,c in x.p.items():
        n=(m>>var)&MASK
        if n: q=m-(1<<var); p0[q]=p0.get(q,0)+c*n
        if m>>SH: q=m+st; p0[q]=p0.get(q,0)+c
    L=[E({m:c for m,c in p0.items() if c},x.d,False)]
    for i in range(4):
        if x.d[i] and BD[i][v]:
            dd=list(x.d); dd[i]+=1; L.append(E(pmul(x.p,{m:-c*x.d[i] for m,c in BD[i][v].items()}),dd,False))
    return sm(L)
Pz=lambda *t:E(P(*t)); r=Pz((1,dict(r=1))); y=Pz((1,dict(y=1))); ka=Pz((1,dict(k=1))); e=Pz((1,dict(e=1))); N=Pz((1,dict(N=1)))
num=lambda n:E({0:n}) if n else O
dE=E(De); dD=E(D); Sg=E(pmul(z,zb)); half=E({0:1},(0,0,0,0,1)); inv=lambda a=0,b=0,d=0,g=0,h=0:E({0:1},(a,b,d,g,h),False)
iS=inv(1,1)
# frame: vectors (t,r,y,phi~) and one-forms
R2=r*r-e*e
V=[[R2,dE,O,e],[R2,-dE,O,e],[e*dD,O,-dD,-one],[-(e*dD),O,-dD,one]]
w0=[one,O,O,e*dD]; u=[-e,O,O,R2]; dr=[O,Sg,O,O]; dy=[O,O,Sg,O]
W1=[[dr[a]-dE*w0[a] for a in range(4)],[-(dE*w0[a])-dr[a] for a in range(4)],[dD*u[a]-dy[a] for a in range(4)],[-(dD*u[a])-dy[a] for a in range(4)]]
R4=range(4); g=[[sm([W1[a][m]*V[b][m] for m in R4]) for b in R4] for a in R4]
two=num(2); assert not (g[0][1]+two*Sg*dE).p and not (g[2][3]-two*Sg*dD).p and all(not g[a][b].p for a in R4 for b in R4 if (a,b) not in((0,1),(1,0),(2,3),(3,2)))
pt=[1,0,3,2]; gi=[-(inv(1,1,1,0,1))]*2+[inv(1,1,0,1,1)]*2             # inverse metric: g^{a pt(a)}
act=lambda a,x: V[a][1]*der(x,0)+V[a][2]*der(x,1)
com=[[[act(a,V[b][m])-act(b,V[a][m]) for m in R4] for b in R4] for a in R4]
cl=[[[sm([com[a][b][m]*W1[c][m] for m in R4]) for c in R4] for b in R4] for a in R4]   # g([a,b],c)
def Gl(c,a,b): return half*sm([act(a,g[b][c]),act(b,g[a][c]),-act(c,g[a][b]),cl[a][b][c],-cl[a][c][b],-cl[b][c][a]])
Ga=[[[gi[c]*Gl(pt[c],a,b) for b in R4] for a in R4] for c in R4]                     # nabla_a e_b = Ga[c][a][b] e_c
for a in R4:                                                                           # torsion free and metric: exact test of the connection
    for b in R4:
        assert all(not (Ga[c][a][b]-Ga[c][b][a]-gi[c]*cl[a][b][pt[c]]).p for c in R4)
        assert all(not (act(a,g[b][c])-sm([Ga[f][a][b]*g[f][c]+Ga[f][a][c]*g[b][f] for f in R4])).p for c in R4)

iz,izb,iDe,iD=inv(1),inv(0,1),inv(0,0,1),inv(0,0,0,1); dr=lambda x:der(x,0); dy=lambda x:der(x,1); Dep=num(2)*(r-ka)
def rows(om,rc=4):
    """transport rows for omega=(o2,o1,o0,ob1,ob2), rows 0,1,2"""
    o2,o1,o0,b1,b2=om; ey=e*y
    k2={0:sm([dD*dy(dy(o0)),num(-2)*y*dy(o0),ey*ey*o0,num(-2)*e*dD*o1,num(2)*e*dD*b1]),
        1:sm([dD*dy(dy(o1)),num(-4)*y*dy(o1),num(-2)*o1,ey*ey*o1,num(2)*e*dD*o2,num(3)*e*o0]),
        2:sm([dD*dy(dy(o2)),num(-6)*y*dy(o2),num(-6)*o2,ey*ey*o2,num(-2)*e*o1])}
    k1={0:sm([num(-2)*y*(o1+b1),dD*(dy(o1)+dy(b1))]),
        1:sm([num(4)*y*o2,-(dD*dy(o2)),-(ey*o1),half*num(3)*dy(o0)]),
        2:sm([num(-2)*ey*o2,-dy(o1)])}
    out=[]
    for s,o in ((0,o0),(1,o1),(2,o2)):
        a=dr(o); D3=sm([dE*dr(a),num(3)*Dep*a,(num(6)-r*r)*o]); out.append(sm([dr(D3+k2[s]),num(2)*k1[s],num(-rc)*r*o]))
    return out
def run(f):
    fn=[E({mono(s=sym(k)):1}) if k==f else O for k in range(NF)]; u,p,pb,w,q=fn
    FU=dE*dE*u; lm=dE*dD*p; lb=dE*dD*pb; mm=dD*dD*w
    h=[[FU,two*dE*q*iS,lm,lb],[None,FU,-lb,-lm],[None,None,mm,two*dD*q*iS],[None,None,None,mm]]
    for a in R4:
        for b in range(a): h[a][b]=h[b][a]
    assert not sm([gi[a]*h[a][pt[a]] for a in R4]).p
    cov=lambda a,b,c: sm([act(a,h[b][c])]+[-(Ga[k][a][b]*h[k][c]) for k in R4]+[-(Ga[k][a][c]*h[b][k]) for k in R4])
    H=[[[None]*4 for _ in R4] for _ in R4]
    for a in R4:
        for b in R4:
            for c in range(b,4): H[a][b][c]=H[a][c][b]=cov(a,b,c)
    F=lambda a,b,c:H[a][b][c]-H[b][a][c]
    o1=F(0,2,0)*iDe*iDe*izb*iD; ob1=F(0,3,0)*iDe*iDe*iz*iD
    Fm=half*F(0,2,2)*iDe*iD*iD*izb*izb; Fb=half*F(0,3,3)*iDe*iD*iD*iz*iz                 # F_lmm=D*Fm
    o2=sm([-(half*izb*dy(o1)),-dr(Fm),-(izb*Fm)]); ob2=sm([-(half*iz*dy(ob1)),-dr(Fb),-(iz*Fb)])
    def DD(c,a,b,d): return sm([act(c,H[a][b][d])]+[-(Ga[k][c][a]*H[k][b][d]) for k in R4]+[-(Ga[k][c][b]*H[a][k][d]) for k in R4]+[-(Ga[k][c][d]*H[a][b][k]) for k in R4])
    X=lambda a,b: sm([gi[c]*(DD(c,a,b,pt[c])+DD(c,b,a,pt[c])-DD(c,pt[c],a,b)) for c in R4]+[h[a][b]])
    dv=lambda b: sm([gi[a]*H[a][pt[a]][b] for a in R4])
    e0=half*X(0,0)*iDe*iDe; e1=half*X(0,2)*iDe*iD*izb; e2=half*half*X(2,2)*iD*iD*izb*izb; z0=dv(0)*iDe; z1=dv(2)*iD*izb; t1=iz+izb
    Y0=sm([num(-2)*e0,num(2)*dr(z0),num(4)*t1*z0]); N0=num(-8)*r*e0
    a1=sm([-(izb*dy(e0)),(e*izb*izb+num(3)*e*iS)*e0]); a2=dr(e1)+num(3)*t1*e1; a3=sm([dr(z1),(num(2)*iz+izb)*z1,izb*dy(z0),-(num(2)*e*iS*z0)])
    Y1=sm([num(2)*a1,num(-2)*a2,dr(a3),t1*a3]); N1=num(2)*z_*(a1-num(2)*t1*e1)
    b1=sm([dr(e1),num(2)*izb*e1,izb*dy(e0),-(e*izb*izb*e0)]); b2=sm([-(half*izb*dy(e1)),-(e*izb*izb*e1),-dr(e2),-(izb*e2)])
    S0=sm([-(half*izb*dy(b1)),num(2)*e*iS*b1,dr(b2),(num(4)*iz+izb)*b2])
    R=[dr(Sg*Y0)+N0,dr(Sg*Y1)+N1,num(-2)*dr(Sg*S0)]
    if f in(1,3,4):                                                                       # test 5: the two components of the divergence
        want=(None,(sm([z0]) if f!=4 else z0+iS*iS*dr(q)),None)[1]
        t5=(len(want.p) if f!=1 else 0, len((z1-(half*iz*izb*izb*sm([num(4)*y*w,-(dD*dy(w)),num(-2)*e*e*y*dD*iS*w]))).p) if f==3 else 0); T5S.append((names[f],t5))
    om=(o2,o1,u,ob1,ob2); T=rows(om); T5=rows(om,5)
    return [len((T[s]-R[s]).p) for s in range(3)],[len((T5[s]-R[s]).p) for s in range(3)],[len(t.p) for t in T]
z_=E(z); ok=True; names='u p pb w q'.split(); cc=[0,0,0]; T5S=[]
for f in range(NF):
    a,b,n=run(f); ok&=not any(a); cc=[i+j for i,j in zip(cc,b)]
    print('test 1, free function',names[f],': terms left in rows 0,1,2',a,'| control 5r',b,'| size of the rows',n,'%.1fs'%(time.time()-t0),flush=True)
g=all(cc); ok&=g; print('control 5r rejected in every row:',g)
g=not any(any(t) for _,t in T5S); ok&=g; print('test 5, div_l=-q_r/Sigma^2 from q, 0 from w; div_m from w = -sin/sqrt2*Sigma/(2 z zb^2 D)*(D^2 w/Sigma)_y: terms left',T5S,g)
# ---- tests 2, 3: operators on (g2,g1,g0,gb1,gb2), Omega=(D g2, sin g1, g0, sin gb1, D gb2)
def K1(o):
    o2,o1,o0,b1,b2=o; ey=e*y
    return (sm([num(-2)*ey*o2,-dy(o1)]),sm([num(4)*y*o2,-(dD*dy(o2)),-(ey*o1),half*num(3)*dy(o0)]),sm([num(-2)*y*(o1+b1),dD*(dy(o1)+dy(b1))]),
            sm([num(4)*y*b2,-(dD*dy(b2)),ey*b1,half*num(3)*dy(o0)]),sm([num(2)*ey*b2,-dy(b1)]))
def K2(o,c3=3):
    o2,o1,o0,b1,b2=o; ey2=e*y*e*y
    d=lambda g,s: sm([dD*dy(dy(g)),num(-2*(s+1))*y*dy(g),num(-s*(s+1))*g,ey2*g])
    return (d(o2,2)-num(2)*e*o1,sm([d(o1,1),num(2)*e*dD*o2,num(c3)*e*o0]),sm([d(o0,0),num(-2)*e*dD*o1,num(2)*e*dD*b1]),sm([d(b1,1),num(-2)*e*dD*b2,num(-c3)*e*o0]),d(b2,2)+num(2)*e*b1)
gen=tuple(E({mono(s=sym(k)):1}) for k in range(5)); co=lambda c:[len((a-b).p) for a,b in zip(K1(K2(gen,c)),K2(K1(gen),c))]
c3,c2_=co(3),co(2); g=not any(c3) and any(c2_); ok&=g; print('test 2, [K1,K2]: terms left',c3,'| control',c2_,g,flush=True)
# test 3 at y=0: data (g,g') -> K1 data, second derivatives from K2 g=nu g; polynomials in e and nu (nu in the slot of N)
nu=N
def at0(x): return {m:v for m,v in x.p.items() if ((m>>S)&MASK)==0}
secs=[]                                                                                       # g_k''=nu g_k - rest at general y, denominators D
Kg=K2(gen)
def lin10(x):
    """coefficients of x at y=0 on (g,g'), after g'' is eliminated with K2 g=nu g; x of order <=2 in y"""
    row=[{} for _ in range(10)]
    def put(k,j,pol):
        if j<=1: row[2*k+j]=padd(row[2*k+j],pol); return
        assert j==2                                                                            # D g''=nu g-(K2 g-D g'') at y=0
        for m,v in at0(E({mono(N=1,s=sym(k)):1})-(Kg[k]-dD*dy(dy(gen[k])))).items():
            s=(m>>SH)-1; kk,jj=s//(ND*ND),s%(ND*ND); put(kk,jj,pmul(pol,{m&((1<<SH)-1):v}))
    dn=x.d; assert dn[:3]==(0,0,0)
    for m,v in at0(x).items(): s=(m>>SH)-1; put(s//(ND*ND),s%(ND*ND),{m&((1<<SH)-1):v})
    return row,dn[4]
R1=K1(gen); M2=[]
for k in range(5):
    for x in (R1[k],dy(R1[k])):
        row,hh=lin10(x); M2.append([{m:v*(2**(1-hh)) for m,v in t.items()} for t in row])           # matrix of 2*K1
mm_=lambda X,Y_:[[__import__('functools').reduce(padd,[pmul(X[i][k],Y_[k][j]) for k in range(10)],{}) for j in range(10)] for i in range(10)]
def quint(c18):
    a=mm_(M2,M2); b=mm_(a,a); n4=P((5,dict(N=1)),(4,{})); c0=P((4,dict(N=2)),(10,dict(N=1)),(4,{}),(c18,dict(e=2)))
    Q=[[padd(padd(b[i][j],pmul({0:-4},pmul(n4,a[i][j]))),pmul({0:16},c0) if i==j else {}) for j in range(10)] for i in range(10)]
    return sum(len(t) for row in mm_(M2,Q) for t in row)
q3,q3c=quint(18),quint(17); g=q3==0 and q3c>0; ok&=g; print('test 3, K1*(quartic): terms left',q3,'| control 17:',q3c,g)
# test 4: first integral of the radial system for every lambda (slot y = lambda, slot N = nu); 3*A
A3=P((3,dict(r=4)),(6,dict(r=3,y=1)),(6,dict(r=2,y=2)),(-6,dict(r=2,N=1)),(-12,dict(r=2)),(4,dict(r=1,y=3)),(-10,dict(r=1,y=1,N=1)),(-8,dict(r=1,y=1)),(24,dict(r=1,k=1)),(2,dict(y=4)),(-8,dict(y=2,N=1)),(-4,dict(y=2)),(12,dict(k=1,y=1)),(3,dict(N=2)),(6,dict(N=1)),(18,dict(e=2)))
d1=lambda p:{m-1:v*(m&MASK) for m,v in p.items() if m&MASK}
def adj(c18):
    a1,a2,a3=d1(A3),d1(d1(A3)),d1(d1(d1(A3))); L=padd(padd(pmul(De,a3),pmul(P((2,dict(r=1)),(-2,dict(k=1))),a2),-1),pmul(P((1,dict(N=1)),(2,{}),(-1,dict(r=2))),a1)); L=padd(L,pmul(P((4,dict(r=1)),(-2,dict(y=1))),A3))
    return len(padd(L,pmul({mono(y=1):4},P((1,dict(y=4)),(-5,dict(y=2,N=1)),(-4,dict(y=2)),(4,dict(N=2)),(10,dict(N=1)),(4,{}),(c18,dict(e=2))))))
q4,q4c=adj(18),adj(17); g=q4==0 and q4c>0; ok&=g; print('test 4, (4 A T-A1 J+Delta A2 F)_r = -(4/3) lambda (quartic) F: terms left',q4,'| control 17:',q4c,g)
print('%.1fs'%(time.time()-t0)); print('RESULT ALL CHECKS PASSED' if ok else 'RESULT FAILED'); sys.exit(0 if ok else 1)
