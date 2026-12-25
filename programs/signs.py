"""Signs of the integral of h_ab h^ab at the thresholds near extremal spin. Python 3 with NumPy, floating point, no error bounds; the theorems do not use it.

The tensor h is the closed form of Proposition 1, B is the integral of h_ab h^ab over r and theta. kappa = mM, chi = a/M.
Limits, fixed before the first run, at 1-a/M = 1, .2, 3e-5, 1e-8 and at the ten roots of count_first.py and count_second.py:
(1) sign B = sign(D' E) at every root; D is the growing coefficient of the regular solution as a function of kappa, E the coefficient of its decaying part;
(2) the signs add up to +1, as Theorem 1 demands if the thresholds are simple and complete; (3) B changes by less than 5% if the outer cut moves from 8 to 10, and keeps its sign at twice the step."""
import numpy as np
n=16; k=np.arange(n)
def poly(op): # matrix of an operator on even polynomials sum a_k y^{2k}
    M=np.zeros((n,n))
    for j in range(n):
        for i,v in op(j):
            if 0<=i<n: M[i,j]+=v
    return M
one=np.eye(n); y2=poly(lambda j:[(j+1,1.)]); D=one-y2
d2=lambda a:poly(lambda j:[(j-1,2*j*(2*j-1.)),(j,-2*j*(2*j-1.)-a*2*j)])      # D g''-a y g'
def ang(c):
    c2=c*c; Z=0*one
    M=np.block([[d2(6)-6*one-c2*y2,-4*c2*one,Z],[-D,d2(4)-2*one-c2*y2,one],[Z,12*c2*D,d2(2)-c2*y2]])   # psi,tau,U
    w,v=np.linalg.eig(M); i=int(np.argmax(w.real)); v=v[:,i].real; return w[i].real,v[:n],v[n:2*n],v[2*n:]
yg,wg=np.polynomial.legendre.leggauss(40)
def radial(kap,chi,X=24.,h=.004):
    c=chi*kap; N=ang(c)[0]+2; dl=kap*np.sqrt((1-chi)*(1+chi)); em=np.arccosh((X-kap)/dl); m=int(np.ceil(em/h)); H=em/m
    xp=kap+dl; u=np.array([(xp*xp-N)**2+8*kap*xp-2*N-6*c*c,0.,4*dl*(xp**3-N*xp+2*kap)])
    def f(e,u):
        x=kap+dl*np.cosh(e); sh=np.sinh(e); q=4*u[2]-(N+4-x*x)*u[0]
        return np.array([u[1],q/6 if e<1e-9 else q-5*u[1]*np.cosh(e)/sh,dl*sh*x*u[0]])
    out=[u]
    for i in range(m):
        e=i*H; a=f(e,u); b=f(e+H/2,u+H/2*a); g=f(e+H/2,u+H/2*b); d=f(e+H,u+H*g); u=u+H/6*(a+2*b+2*g+d); out.append(u)
    return np.arange(m+1)*H,np.array(out),N,c,dl
def B(kap,chi,cut,h=.004):
    e,u,N,c,dl=radial(kap,chi,h=h); nu,p,t,U=ang(c); r=kap+dl*np.cosh(e); i=r<=cut; e,r,u=e[i],r[i],u[i]; F,V,T=u.T; sh=np.sinh(e); De=(dl*sh)**2; Dp=2*(r-kap)
    J=dl*sh*V+2*Dp*F                                  # Delta F' = dl sh F_e
    y=yg[None,:]; Y=yg**2; pv=lambda a:np.polynomial.polynomial.polyval(Y,a); dv=lambda a:2*yg*np.polynomial.polynomial.polyval(Y,np.polynomial.polynomial.polyder(a))
    ps,ta,Uy,ch=[v[None,:] for v in (pv(p),pv(t),pv(U),dv(p))]; R=lambda v:v[:,None]; F,T,J,r_,De=map(R,(F,T,J,r,De)); c2=c*c; Dd=1-y*y; Bh=c2*y*y+N
    zb=r_+1j*c*y; z=r_-1j*c*y; S=(z*zb).real; W=4*r_*T-J; Vv=(N-r_**2)*T+r_*J; h1=Dd*ch-4*y*ps-4*c2*y*ta
    b1=(r_*J+(N-2-r_**2)*T-De*F)/2; I1=De*F+2*T; I3=r_**2*De*F/2-r_**2*T+2*b1+kap*W-2*c2*T
    dh=Dd*(Bh-4*c2*y*y)*ps-2*y*Dd*ch+8*y*y*ps+8*c2*y*y*ta
    q=Uy*(I3+c2*y*y*I1/2)-dh*b1+c2*(Dd*ta+2*y*y*ta-y*y*Dd*ps)*(4*b1-I1)
    ll=F*Uy; lm2=Dd*(h1*T+1j*c*ta*W)**2/(2*zb**4); mm=Dd*ps*Vv/(2*zb**2); ln=q/S**2
    dens=2*ll**2*(De/(2*S))**2+4*ln**2+2*abs(mm)**2+4*(De/S)*((zb/z)*lm2).real
    I=((dens*S)@wg)*dl*np.sinh(e); return float(np.sum((I[1:]+I[:-1])/2)*(e[1]-e[0])),float(np.sum((abs(I[1:])+abs(I[:-1]))/2)*(e[1]-e[0]))
def tail(kap,chi): _,u,*_=radial(kap,chi); return np.sign(u[-1,0])
ok=True
for chi,guess in ((0.,[.43808]),(.8,[.670246]),(1-3e-5,[.786,1.2055,2.1454]),(1-1e-8,[.4322,.8339,1.5446,2.0938,2.3369])):
    tot=0; row=[]
    for g in guess:
        a,b=g-.002,g+.002; sa,sb=tail(a,chi),tail(b,chi); assert sa*sb<0
        for _ in range(38):
            m=(a+b)/2
            if tail(m,chi)==sa: a=m
            else: b=m
        kap=(a+b)/2; e,u,*_=radial(kap,chi); r=kap+kap*np.sqrt((1-chi)*(1+chi))*np.cosh(e); E=np.sign(u[np.searchsorted(r,8.),0]); b1,n1=B(kap,chi,8.); b2,_=B(kap,chi,10.); b3,_=B(kap,chi,8.,h=.008)
        pred=sb*E; good=np.sign(b1)==pred and np.sign(b3)==pred and abs(b1-b2)<.05*abs(b1); ok&=bool(good); tot+=np.sign(b1); row.append((round(kap,4),int(np.sign(b1)),int(pred),round(b1/n1,4),round(b2/b1,4),'ok' if good else 'FAILED'))
    ok&=tot==1; print('1-a/M=%.0e'%(1-chi),'(root, sign B, sign of D\'E, B/int|.|, ratio of the cuts)',row,'sum',int(tot),flush=True)
print('RESULT ALL CHECKS PASSED' if ok else 'RESULT FAILED')
import sys; sys.exit(0 if ok else 1)
