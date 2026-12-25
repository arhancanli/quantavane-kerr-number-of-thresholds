"""Proposition 1 of the paper by exact computer algebra: polynomials with integer coefficients, no random points, no rounding.
Python 3, standard library only, a few seconds.

The tensor h of Proposition 1 satisfies trace h = 0, div h = 0 and 2 dRic[h] + h = 0 on Kerr (units with field mass m = 1), identically in r, y, M, a, N
and in the values of (F,T,J) and (tau,psi,psi') at a point, if the derivatives are replaced by (Rad) and (Ang) and the two first integrals are used.

Names: k = M (that is mM), e = i a (so a^2 = -e^2) and phi~ = i phi. With these every coefficient is an integer.
Frame of polynomial vector fields: L = Delta l, K = 2 Sigma n, Mv = sqrt2 sin(theta) (r+iay) m, Mb its partner. The metric is
  -L K/(Sigma Delta) + Mv Mb/(D Sigma), symmetrised.
An element is a polynomial (dictionary: packed exponents -> integer) over z^a zb^b Delta^d D^g 2^h with z = r-iay, zb = r+iay; it is linear in the symbols
R_i A_j with R = (F,T,J), A = (tau,psi,chi), chi = psi'.

Steps: (1) the connection is torsion free and metric; (2) the frame components of h agree with the closed form that is printed in the paper;
(3) trace; (4) four components of the divergence; (5) ten components of the field equation.
After the first integrals are used every coefficient has to be the zero polynomial.
CONTROLS, run as separate processes: 'e' wrong sign of M W in I3, 'd' mass^2 = 2, 'p' wrong sign in the printed form. Each has to be rejected."""
import subprocess,sys,time
t0=time.time(); ctl=sys.argv[1] if len(sys.argv)>1 else ''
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
sy=lambda i,j: 3*i+j+1
SH=5*S
# rules: derivative of the symbols
rR={0:[(2,{0:1},1),(0,P((-4,dict(r=1)),(4,dict(k=1))),1)],1:[(0,P((1,dict(r=1))),0)],2:[(1,{0:4},0),(0,P((-1,dict(N=1)),(1,dict(r=2))),0)]}   # F'=(J-2 Delta' F)/Delta, T'=rF, J'=4T-(N-r^2)F
rA={0:[(1,P((1,dict(y=1))),0)],1:[(2,{0:1},0)],2:[(2,P((6,dict(y=1))),1),(1,P((-1,dict(e=2,y=2)),(1,dict(N=1)),(4,{})),1),(0,P((-4,dict(e=2))),1)]}  # tau'=y psi, psi'=chi, chi'=(6 y chi+(c^2y^2+N+4)psi+4c^2 tau)/D
def der(x,v):
    """v=0: d/dr, v=1: d/dy"""
    if not x.p: return O
    var=v*S; p0={}; p1={}                                 # p1 = part with one more power of Delta (v=0) or D (v=1)
    for m,c in x.p.items():
        n=(m>>var)&MASK
        if n: q=m-(1<<var); p0[q]=p0.get(q,0)+c*n
        s=m>>SH
        if s:
            i,j=divmod(s-1,3); base=m&((1<<SH)-1)
            for t,pol,den in (rR[i] if v==0 else rA[j]):
                w=(sy(t,j) if v==0 else sy(i,t))<<SH; T=p1 if den else p0
                for a,b in pol.items(): q=base+a+w; T[q]=T.get(q,0)+c*b
    p0={m:c for m,c in p0.items() if c}; p1={m:c for m,c in p1.items() if c}
    L=[E(p0,x.d,False)]; k=2 if v==0 else 3
    dd=list(x.d); dd[k]+=1; L.append(E(p1,dd,False))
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
# the tensor
sR=lambda i:[E({mono(s=sy(i,j)):1}) for j in range(3)]
def bil(rad,ang):                                                                      # rad, ang: lists of 3 scalar coefficients
    return sm([rad[i]*ang[j]*E({mono(s=sy(i,j)):1}) for i in range(3) for j in range(3)])
lin=lambda *c:list(c); add=lambda *L:[sm([l[i] for l in L]) for i in range(3)]; scal=lambda f,l:[f*x for x in l]
c2=-(e*e); y2=y*y; Bh=c2*y2+N; F_=[one,O,O]; T_=[O,one,O]; J_=[O,O,one]; ta=[one,O,O]; ps=[O,one,O]; ch=[O,O,one]
W=add(scal(num(4)*r,T_),scal(-one,J_)); Vv=add(scal(N-r*r,T_),scal(r,J_))
U=add(scal(Bh,ta),scal(num(4)*y2,ps),scal(-(y*dD),ch)); h1=add(scal(dD,ch),scal(num(-4)*y,ps),scal(num(-4)*c2*y,ta))
b1=scal(half,add(scal(r,J_),scal(N-two-r*r,T_),scal(-dE,F_))); I1=add(scal(dE,F_),scal(two,T_))
I3=add(scal(half*r*r*dE,F_),scal(-(r*r),T_),scal(two,b1),scal(-ka if ctl=='e' else ka,W),scal(num(-2)*c2,T_))
dDh1=add(scal(dD*(Bh-num(4)*c2*y2),ps),scal(num(-2)*y*dD,ch),scal(num(8)*y2,ps),scal(num(8)*c2*y2,ta))
q=sm([bil(add(I3,scal(half*c2*y2,I1)),U),-bil(b1,dDh1),c2*bil(add(scal(num(4),b1),scal(-one,I1)),add(scal(dD+two*y2,ta),scal(-(y2*dD),ps)))])
Hp=bil(T_,h1)+e*bil(W,ta); Hm=bil(T_,h1)-e*bil(W,ta); mm=dD*dD*bil(Vv,ps); FU=dE*dE*bil(F_,U)
lm=dE*dD*Hp*inv(0,1); lb=dE*dD*Hm*inv(1,0)
h=[[FU,two*dE*q*iS,lm,lb],[None,FU,-lb,-lm],[None,None,mm,two*dD*q*iS],[None,None,None,mm]]
for a in R4:
    for b in range(a): h[a][b]=h[b][a]
# the closed form printed in the paper, evaluated on the frame: forms dr, dy, w0 = dt - a D dphi, w3 = (r^2+a^2) dphi - a dt = -i u, a w3 = -e u
fr=[v[1] for v in V]; fy=[v[2] for v in V]; f0=[v[0]+e*dD*v[3] for v in V]; fu=[R2*v[3]-e*v[0] for v in V]
Fu=bil(F_,U); psV=bil(Vv,ps); X1=sm([r*bil(T_,h1),-(e*e*y*bil(W,ta))]); X2=sm([y*bil(T_,h1),-(r*bil(W,ta))]); iD=inv(0,0,1); iDD=inv(0,0,0,1)
if ctl=='p': X2=-X2
def printed(a,b):
    return sm([half*Fu*(fr[a]*fr[b]+dE*dE*f0[a]*f0[b]*iS*iS),
               q*iS*iS*sm([dE*f0[a]*f0[b]*iS,-(Sg*fr[a]*fr[b]*iD),Sg*fy[a]*fy[b]*iDD,-(dD*fu[a]*fu[b]*iS)]),
               half*psV*(fy[a]*fy[b]+dD*dD*fu[a]*fu[b]*iS*iS),
               -(iS*X1*(fr[a]*fy[b]+fr[b]*fy[a])), iS*iS*iS*dE*dD*e*X2*(f0[a]*fu[b]+f0[b]*fu[a])])
same=all(not (printed(a,b)-h[a][b]).p for a in R4 for b in range(a,4)); print('closed form of the paper = frame components:',same,flush=True)
if ctl=='p' and not same: print('CONTROL p REJECTED'); sys.exit(10)
print('frame, connection, tensor ok; terms of h:',[len(h[a][b].p) for a in R4 for b in range(a,4)],'%.1fs'%(time.time()-t0),flush=True)
# first integrals: B J = A T + Delta B' F ;  a chi = b tau + d psi
rp=lambda x:x.p
A_=pmul(padd(P((1,dict(r=2))),P((-1,dict(N=1)))),padd(P((1,dict(r=2))),P((-1,dict(N=1))))); A_=padd(A_,P((8,dict(k=1,r=1)),(-2,dict(N=1)),(6,dict(e=2))))
B_=P((1,dict(r=3)),(-1,dict(N=1,r=1)),(2,dict(k=1))); DB=pmul(De,P((3,dict(r=2)),(-1,dict(N=1))))
bh=P((-1,dict(e=2,y=2)),(1,dict(N=1))); a_=pmul(P((1,dict(y=1))),pmul(D,bh)); b_=padd(pmul(bh,bh),P((-2,dict(N=1)),(6,dict(e=2))))
d_=padd(pmul(D,padd(bh,P((-2,dict(e=2,y=2))))),pmul(P((4,dict(y=2))),bh))
def zero(x):
    """is x=0 modulo the two first integrals? (x numerator linear in R_i A_j)"""
    Q=[[{} for _ in range(3)] for _ in range(3)]
    for m,v in x.p.items(): i,j=divmod((m>>SH)-1,3); Q[i][j][m&((1<<SH)-1)]=v
    n=0
    for i,co in ((0,DB),(1,A_)):
        G=[padd(pmul(Q[i][j],B_),pmul(Q[2][j],co)) for j in range(3)]
        for j,cc in ((0,b_),(1,d_)): n+=len(padd(pmul(G[j],a_),pmul(G[2],cc)))
    return n
tr=sm([gi[a]*h[a][pt[a]] for a in R4]); print('trace: terms left',len(tr.p),flush=True)
cov=lambda a,b,c: sm([act(a,h[b][c])]+[-(Ga[f][a][b]*h[f][c]) for f in R4]+[-(Ga[f][a][c]*h[b][f]) for f in R4])
H=[[[None]*4 for _ in R4] for _ in R4]
for a in R4:
    for b in R4:
        for c in range(b,4): H[a][b][c]=H[a][c][b]=cov(a,b,c)
print('first derivatives done, largest',max(len(H[a][b][c].p) for a in R4 for b in R4 for c in R4),'%.1fs'%(time.time()-t0),flush=True)
ok=same and not tr.p
dv=[zero(sm([gi[a]*H[a][pt[a]][b] for a in R4])) for b in R4]; print('div h modulo first integrals, terms left:',dv,flush=True); ok&=not any(dv)
def DD(c,a,b,d): # nabla_c nabla_a h_bd
    return sm([act(c,H[a][b][d])]+[-(Ga[f][c][a]*H[f][b][d]) for f in R4]+[-(Ga[f][c][b]*H[a][f][d]) for f in R4]+[-(Ga[f][c][d]*H[a][b][f]) for f in R4])
ms=num(2) if ctl=='d' else one
for a in R4:
    for b in range(a,4):
        x=sm([gi[c]*(DD(c,a,b,pt[c])+DD(c,b,a,pt[c])-DD(c,pt[c],a,b)) for c in R4]+[ms*h[a][b]]); n=zero(x); ok&=n==0
        print('field equation',a,b,'raw terms',len(x.p),'left modulo first integrals',n,'%.1fs'%(time.time()-t0),flush=True)
        if ctl and n: print('CONTROL',ctl,'REJECTED'); sys.exit(10)
if ctl: print('control',ctl,'NOT REJECTED'); sys.exit(1)
for c in 'edp':
    x=subprocess.run([sys.executable,'-I',__file__,c],stdout=subprocess.PIPE,universal_newlines=True); g=x.returncode==10; ok&=g; print(x.stdout.strip().splitlines()[-1] if g else 'control '+c+' FAILED',flush=True)
print('RESULT ALL CHECKS PASSED' if ok else 'RESULT FAILED'); sys.exit(0 if ok else 1)
