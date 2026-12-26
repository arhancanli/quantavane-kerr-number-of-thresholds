// Second program for Theorem 7 (exactly one threshold for |a|/M <= 1-1/24000). The rules that it uses are proved in Section 9 of the paper.
// usage: cells2 NLO DLO NHI DHI KLO_N KLO_D KHI_N KHI_D SECONDS LISTFILE [MINWIDTH]     region: NLO/DLO <= a/M <= NHI/DHI, KLO <= kappa <= KHI
// Names: units with field mass 1; kappa = M, c = a, x = r, A and B = the polynomials calligraphic A and B of the paper, delta = sqrt(M^2-a^2), index m = the signed count of zeros of T.
// Independent of cells.py: language, arithmetic (double precision intervals), angular method, radial method, rectangles. No common code. Shared: only the mathematics of Section 9.
// Numbers: every interval operation is widened by 4.5e-16 relative + 1e-300 (more than the rounding error of one IEEE operation). Compile without contraction (-ffp-contract=off) and without fast-math.
//   Bounding vectors are exact pairs of doubles: they are corners of computed boxes, chosen by comparisons only (no rounded cross product), and rescaled by powers of two only (exact).
// Angular part: (Ang) in x=y^2: tau_x=psi/2, 2x(1-x)H psi_x=(H^2-K)tau+[(1-x)(H+2gx)+4xH]psi, H=N+gx, g=c^2, K=2N+6g; power series at x=0 and x=1 meet at 1/2; a change of sign of the determinant encloses nu0+2.
// Radial part: direction of (u,T), u=Delta^2F/B: u'=Delta A/B^2 T, T'=xB/Delta^2 u (chart 1, B<0), then of (J,T) with F=(BJ-AT)/(Delta B') (chart 3, B'=3x^2-N>0, no singularity at the zero of B).
//   Two vectors, one on each side of the true direction; per step each one is mapped with interval coefficients (hull over the step, one Picard step) and replaced by the extreme corner of its box.
//   The a priori box of the step and the image box must not contain (0,0) (else undecided): so a step cannot turn around the origin, and T=0 can only be passed on the side given by the sign of the other component.
//   m = net number of counterclockwise passages of the line T=0; it is certain when both vectors have the same number and both have F T>0 at a point with A,B>0, 3x^2>N.
// Start at w0=2delta/10^4: y=u/T between P0 I and (1+r)P1 I, I=delta w0^2+w0^3/3, P0<=A/B^2<=P1, r=1/100 checked (proof in Section 9 of the paper).
// Rectangles: corners are multiples of 2^-40, written to LISTFILE as exact fractions "A|B k1 k2 d1 d2"; cover2.py checks in exact fractions that the lists cover the region.
// Every rectangle that meets the region has to be closed, else the last line is RESULT LEFT OPEN and the exit code is 1.
// CONTROLS in every run: m=0 / 1 at a/M=.8, kappa=.6695 / .6710; m=-1 at kappa=1.2, 1-a/M=1e-6 (a crossing in the other direction is seen); nu0(1) in (1.98877,1.98878).
// NEGATIVE CONTROL (own run, line "neg" of pieces_second.txt): behind the double zero, 4.00e-5<=1-a/M<=4.01e-5, kappa in [.919,.921]: it must end LEFT OPEN.
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <vector>
#include <ctime>
#include <algorithm>
#ifndef SRC
#define SRC "unknown"
#endif
using std::min; using std::max;
static const double E=4.5e-16, TI=1e-300;
struct I{double l,h; I(double a=0):l(a),h(a){} I(double a,double b):l(a),h(b){}};
static inline double dn(double r){return r-(fabs(r)*E+TI);} static inline double up(double r){return r+(fabs(r)*E+TI);}
static inline I operator+(I a,I b){return I(dn(a.l+b.l),up(a.h+b.h));}
static inline I operator-(I a,I b){return I(dn(a.l-b.h),up(a.h-b.l));}
static inline I operator-(I a){return I(-a.h,-a.l);}
static inline I operator*(I a,I b){double p=a.l*b.l,q=a.l*b.h,r=a.h*b.l,s=a.h*b.h; return I(dn(min(min(p,q),min(r,s))),up(max(max(p,q),max(r,s))));}
static bool bad=false;
static inline I operator/(I a,I b){ if(!(b.l>0||b.h<0)){bad=true;return I(-1e300,1e300);} double p=a.l/b.l,q=a.l/b.h,r=a.h/b.l,s=a.h/b.h; return I(dn(min(min(p,q),min(r,s))),up(max(max(p,q),max(r,s))));}
static inline I sq(I a){double p=a.l*a.l,q=a.h*a.h; if(a.l<=0&&a.h>=0) return I(0,up(max(p,q))); return I(dn(min(p,q)),up(max(p,q)));}
static inline I rt(I a){return I(max(0.,dn(sqrt(max(0.,a.l)))),up(sqrt(max(0.,a.h))));}
static inline double mag(I a){return max(fabs(a.l),fabs(a.h));}
static inline double md(I a){return .5*(a.l+a.h);}
// ---- angular ----
static const int N0=260;
static bool ser(I N,I g,bool at1,I&T,I&P){
  static I t[N0+3],p[N0+2]; I K=I(2)*N+I(6)*g,M=N+g,Z(0); double r=at1?1.9:1.5; t[0]=I(1);
  for(int n=0;n<=N0;n++){ I t1=n>0?t[n-1]:Z,t2=n>1?t[n-2]:Z,p1=n>0?p[n-1]:Z,p2=n>1?p[n-2]:Z;
    if(at1){p[n]=(I(2)*M*g*t1-(sq(M)-K)*t[n]-sq(g)*t2+(I(2.*(n-1))*(M+g)+I(3)*M+I(2)*g)*p1-g*I(2.*n-3)*p2)/(M*I(2.*n+4)); t[n+1]=-(p[n]/I(2.*(n+1)));}
    else{p[n]=((sq(N)-K)*t[n]+I(2)*N*g*t1+sq(g)*t2+(I(3)*(g+N)-I(2.*(n-1))*(g-N))*p1+g*I(2.*n-3)*p2)/(N*I(2.*n-1)); t[n+1]=p[n]/I(2.*(n+1));} }
  I ir=I(1)/I(r); auto pw=[&](int k){I s(1);for(int i=0;i<k;i++)s=s*ir;return s;}; auto ab=[](I a){return I(0,mag(a));}; int n=N0+1;
  I q=ab(t[N0+1])*pw(N0+1); for(int k=N0-1;k<=N0;k++) q=q+(ab(t[k])+ab(p[k]))*pw(k); double Q=q.h;                                 // |t_k|,|p_k| <= Q r^k for the last ones and by induction for all later k
  I c; if(at1) c=(ab(sq(M)-K)+I(2)*M*g*ir+sq(g*ir))/(M*I(2.*n+4))+(M+g)*ir/M+g*sq(ir)/M;
  else c=(ab(sq(N)-K)+I(2)*N*g*ir+sq(g*ir))/(N*I(2.*n-1))+(I(3)*(g+N)+I(2.*(n-1))*ab(g-N))*ir/(N*I(2.*n-1))+g*sq(ir)/N;
  if(!(c.h<1)) return false; I hr=I(r)/I(2); I s(1); for(int i=0;i<=N0;i++) s=s*hr; double e=(I(Q)*s/(I(1)-hr)).h;
  T=I(0);P=I(0); for(int k=N0;k>=0;k--){T=T*I(.5)+t[k];P=P*I(.5)+p[k];} T=T+I(-e,e); P=P+I(-e,e); return true; }
static I dt(I N,I g,bool&ok){I a,b,c,d; ok=ser(N,g,false,a,b)&&ser(N,g,true,c,d); return a*d-b*c;}
static long nnu=0,nix=0;
static I nu0(I g){ nnu++; double c=sqrt(max(0.,md(g))),f=c; bool ok; double lo=2+max(f*f*(22./3-.8*f*f)/(2+4*f*f),(-f*f/3-.25*(2+f*f/5)+2.8284271*f)/1.25),hi=2+4*f; I m=I(md(g));
  double s=md(dt(I(lo),m,ok)); for(int i=0;i<44;i++){double x=.5*(lo+hi),v=md(dt(I(x),m,ok)); if((v>0)==(s>0)) lo=x; else hi=x;}
  double x=.5*(lo+hi),e=1e-8; bool o1,o2; I a=dt(I(x-e),g,o1),b=dt(I(x+e),g,o2); if(!(o1&&o2&&((a.l>0&&b.h<0)||(a.h<0&&b.l>0)))){printf("angular sign fails at c^2=%.9g\n",md(g));exit(1);}
  if(!(x-e-2>-2&&x-e-2>up(2*up(sqrt(g.h)))-6)){printf("angular branch\n");exit(1);} return I(dn(dn(x-e)-2),up(up(x+e)-2)); }
// ---- radial ----
struct V{I u,v;}; struct D2{double u,v;};
static inline double cr(D2 a,D2 b){return a.u*b.v-a.v*b.u;}
static int WHY=0;
static inline bool org(I u,I v){return u.l<=0&&u.h>=0&&v.l<=0&&v.h>=0;}     // the box contains (0,0)
static D2 corner(V b,int side){                                             // extreme corner of a box that does not contain (0,0): counterclockwise (side 1) or clockwise (side -1); the angle grows by u dv-v du
  double a=b.u.l,e=b.u.h,c=b.v.l,d=b.v.h; bool cc=side>0;
  if(c>0||d<0){ double u=(c>0)==cc?a:e; double v=(u>0)==cc?d:c; return D2{u,v}; }   // v has one sign: the best u is the same for all v; then v by the sign of that u
  double v=(a>0)==cc?d:c; double u=(v>0)==cc?a:e; return D2{u,v}; }                 // u has one sign
static int run(double k,double d,double nu,double ns){                      // index m, 99 = undecided
  bad=false; I ka(k),de(d),N=I(nu)+I(2),c2=sq(ka)-sq(de),k2=I(2)*ka,cA=I(2)*N+I(6)*c2,X=ka+de,d2=I(2)*de;
  auto Af=[&](I x){return sq(sq(x)-N)+I(4)*k2*x-cA;}; auto Bf=[&](I x){return x*(sq(x)-N)+k2;}; auto Bp=[&](I x){return I(3)*sq(x)-N;};
  if(!(Bf(X).h<0)) return (WHY=1,99); double w=2*d*1e-4; I W0(0,w),XX=X+W0; I b=Bf(XX),a=Af(XX); if(!(b.h<0)) return (WHY=2,99); I P=a/sq(b); double P1=mag(P); I r=I(1.0201)*XX*(-b)*I(P1)*I(w)/d2; if(!(r.h<.01)) return (WHY=3,99);
  I In=de*sq(I(w))+I(w)*sq(I(w))/I(3); I ylo=I(P.l)*In,yhi=I(1.01)*I(P1)*In; D2 z[2]={{up(-ylo.l),-1.},{dn(-yhi.h),-1.}}; int cnt[2]={0,0};      // z[0]: counterclockwise side
  double Nd=md(N),r3=sqrt(Nd/3); double xb=max(r3,k+d); for(int i=0;i<200;i++){xb+=.05; if(xb*xb*xb-Nd*xb+2*k>0) break;} double lo=max(r3,xb-.05); for(int i=0;i<40;i++){double m=.5*(lo+xb); (m*m*m-Nd*m+2*k>0?xb:lo)=m;}
  double xs=r3+.35*(xb-r3); int ch=1; long n=0;
  while(true){ I x=X+I(w); I Dl=I(w)*(I(w)+d2);
    if(ch==1&&md(x)>=xs){ I B=Bf(x),A=Af(x),Bq=Bp(x); if(!(Bq.l>0)||bad) return (WHY=4,99); for(int i=0;i<2;i++){V q{Bq/Dl*I(z[i].u)+A/B*I(z[i].v),I(z[i].v)}; if(bad||org(q.u,q.v)) return (WHY=20,99); z[i]=corner(q,i==0?1:-1);} ch=3; if(bad) return (WHY=5,99); }
    if(ch==3&&n%16==0){ I B=Bf(x),A=Af(x); if(B.l>0&&A.l>0){ bool g=true; for(int i=0;i<2;i++){I q=(B*I(z[i].u)-A*I(z[i].v))*I(z[i].v); if(!(q.l>0)) g=false;} if(g&&z[0].v*z[1].v>0&&cr(z[1],z[0])>=0) return cnt[0]==cnt[1]?cnt[0]:(WHY=50,99); } if(md(x)>40) return (WHY=6,99); }
    double h=min(w,.5)/ns,w1=w+h; h=w1-w; I hI=I(dn(h),up(h)),wI(w,w1),xm=X+I(.5*(w+w1)),xI=X+wI,dx=xI-xm; I DI=wI*(wI+d2),BqI=Bp(xI); I BI=Bf(xm)+BqI*dx,AI=Af(xm)+I(4)*BI*dx; I a11,a12,a21,a22;
    if(ch==1){ if(!(BI.h<0)) return (WHY=7,99); a12=DI*AI/sq(BI); a21=xI*BI/sq(DI);} else { I f=I(1)/(DI*BqI),p=N-sq(xI); a11=-(p*BI*f); a12=I(4)+p*AI*f; a21=xI*BI*f; a22=-(xI*AI*f); }
    if(bad) return (WHY=8,99); I h0(0,hI.h);
    for(int i=0;i<2;i++){ I u(z[i].u),v(z[i].v),U=u,Vv=v; I du=h0*(a11*U+a12*Vv),dv=h0*(a21*U+a22*Vv); double m1=mag(du),m2=mag(dv),eu=1.3*m1+2*(mag(h0*a12)*m2+mag(h0*a11)*m1)+1e-280,ev=1.3*m2+2*(mag(h0*a21)*m1+mag(h0*a22)*m2)+1e-280;
      U=I(dn(z[i].u-eu),up(z[i].u+eu)); Vv=I(dn(z[i].v-ev),up(z[i].v+ev)); if(org(U,Vv)) return (WHY=21,99); du=h0*(a11*U+a12*Vv); dv=h0*(a21*U+a22*Vv); if(!(mag(du)<eu*.999&&mag(dv)<ev*.999)) return (WHY=9,99);       // Picard: the solution stays in U x Vv
      U=u+du; Vv=v+dv; V q{u+hI*(a11*U+a12*Vv),v+hI*(a21*U+a22*Vv)}; if(bad||org(q.u,q.v)) return (WHY=22,99); D2 o=z[i],p=corner(q,i==0?1:-1);
      if(o.v==0||p.v==0) return (WHY=23,99);
      if((o.v>0)!=(p.v>0)){ if(!((o.u>0&&p.u>0)||(o.u<0&&p.u<0))) return (WHY=24,99); cnt[i]+=(p.u>0)==(p.v>0)?1:-1; }                          // passage of T=0 on the side u>0 or u<0
      int ex=-ilogb(max(fabs(p.u),fabs(p.v))); z[i]=D2{ldexp(p.u,ex),ldexp(p.v,ex)}; if((p.u!=0&&fabs(z[i].u)<1e-290)||fabs(z[i].v)<1e-290) return (WHY=25,99); }    // power of two: exact
    w=w1; if(++n>4000000) return (WHY=13,99); } }
static int last=0;                                                          // step numbers per unit; starts one rung below the last success (saves time, decides nothing)
static int idx(double k,double d,double nu){ static const double NS[5]={60,300,1500,5000,15000}; nix++; for(int j=max(0,last-1);j<5;j++){int m=run(k,d,nu,NS[j]); if(m!=99){last=j;return m;}} last=0; return 99; }
// ---- rectangles ----
static double gmin(double k,double d){ double a=d,b=d+3; for(int i=0;i<60;i++){double z=.5*(a+b); ((z+k)*sqrt(max(0.,z*z-d*d))-z<0?a:b)=z;} double e=1e-6*(1+a),za=max(a-e,d*(1+1e-9)),zb=a+e; I K(k),D=sq(I(d)),A(za),B(zb);
  I sa=rt(sq(A)-D),sb=rt(sq(B)-D); if(!(sa.l>0)) return -9; I ga=I(2)*sq(A+K)-I(4)*sa,pa=I(4)*(A+K)-I(4)*A/sa,pb=I(4)*(B+K)-I(4)*B/sb; if(!(pa.h<0&&pb.l>0)) return -9; return (ga+pa*(B-A)).l; }
struct R{double a,b,c,d;};
static const double G=1099511627776.; static double gd(double x){return floor(x*G)/G;} static double gu(double x){return ceil(x*G)/G;} static double gn(double x){return floor(x*G+.5)/G;}   // multiples of 2^-40 (exact for x<4096)
int main(int ac,char**av){ if(ac<11) return 2; double q[9]; for(int i=0;i<9;i++) q[i]=atof(av[i+1]); I lo=I(q[0])/I(q[1]),hi=I(q[2])/I(q[3]); double K0=gd((I(q[4])/I(q[5])).l),K1=gu((I(q[6])/I(q[7])).h),lim=q[8],mw=ac>11?atof(av[11]):1e-6; FILE*out=fopen(av[10],"w"); if(!out) return 2; printf("cells2, source %s\n",SRC); clock_t t0=clock(); auto sec=[&](){return double(clock()-t0)/CLOCKS_PER_SEC;};
  bool ok=true; I n1=nu0(I(1)); bool g=n1.l>1.98877&&n1.h<1.98878; ok&=g; printf("control nu0(1) in [%.9f,%.9f] %d\n",n1.l,n1.h,g); { double k1=.6695,k2=.6710; int m1=idx(k1,.6*k1,md(nu0(I(.64*k1*k1)))),m2=idx(k2,.6*k2,md(nu0(I(.64*k2*k2)))); double d3=1.2*sqrt(2e-6-1e-12); int m3=idx(1.2,d3,md(nu0(I(1.44-d3*d3)))); g=m1==0&&m2==1&&m3==-1; ok&=g; printf("control index %d %d %d (0 1 -1) %d  last reason %d  %.1f s\n",m1,m2,m3,g,WHY,sec()); fflush(stdout); }
  I r2lo=I(1)-sq(hi),r2hi=I(1)-sq(lo); double D0=gd(dn(K0*dn(sqrt(r2lo.l)))),D1=gu(up(K1*up(sqrt(r2hi.h)))); auto put=[&](char t,R c){fprintf(out,"%c %.0f/1099511627776 %.0f/1099511627776 %.0f/1099511627776 %.0f/1099511627776\n",t,c.a*G,c.b*G,c.c*G,c.d*G);}; std::vector<R> st{{K0,K1,D0,D1}},left; long nA=0,nB=0,nO=0,why[6]={0},nW=0,nT=0;
  while(!st.empty()){ R c=st.back(); st.pop_back(); double ka=c.a,kb=c.b,da=c.c,db=c.d; if((sq(I(db))-r2lo*sq(I(ka))).h<0||(sq(I(da))-r2hi*sq(I(kb))).l>0){nO++;continue;} if(sec()>lim){nT++;left.push_back(c);continue;}
    double L=up(log((I(db)/I(da)).h)*(1+1e-14)+1e-15); bool done=false;
    if(kb-ka<.4&&L<1){ I q2=sq(I(kb))-sq(I(da)),q1=sq(I(ka))-sq(I(db)); if(q2.l>1e-6){ I n2=nu0(q2),c2=rt(q2),c3=c2+I(1./512),q3=sq(c3); I n3=nu0(q3),s=(n3-n2+q3-q2)/(c3-c2); double P=gmin(ka,da)-(c2*I(s.h)-I(2)*I(max(0.,q1.l))).h; int y=0;
        if(P>1e-9){nA++;put('A',c);done=true;} else { double k0=ka,t=0; for(int i=0;i<8;i++){t=k0<2?pow(sqrt(2.)-sqrt(max(k0,0.)),2):0; k0=ka-t*L*1.00001-1e-9;} t=t*1.0001+1e-9; double S=up(up(t*L))+1e-9,kl=ka-S,ku=kb+S;
          if(!(kl>ka/2&&(rt(I(t))+rt(I(kl))).l>=1.41421356237310)) y=1; else { double nh=n2.h,nl=q1.l>1./300?nu0(q1).l:0.; I bx=I(nl)+I(1)-sq(I(ku)+I(db))-(I(ku)-I(da))/(I(ku)+I(da)),cx=I(4)*sq(I(nl))+I(10)*I(nl)+I(4)-I(18)*(sq(I(ku))-sq(I(da)));
            if(!(bx.l>0)) y=2; else if(!(cx.l>0)) y=3; else if(idx(kl,da,nh)!=0) y=4; else if(idx(ku,db,nl)!=0) y=5; else {nB++;put('B',c);done=true;} } if(!done) why[y]++; } } }
    if(done) continue; if(kb-ka<mw){nW++;left.push_back(c);continue;}
    double t=pow(1.41422-sqrt(min(ka,2.)),2),cc=sqrt(max(ka*ka-da*da,.01)); if((kb-ka)*4.>L*(4.*t+2.4*da*da/cc+1.5*da)){double x=gn(ka+.45*(kb-ka)); st.push_back({x,kb,da,db}); st.push_back({ka,x,da,db});} else {double x=gn(da*exp(.45*L)); if(!(x>da&&x<db)){left.push_back(c);continue;} st.push_back({ka,kb,x,db}); st.push_back({ka,kb,da,x});} }
  fclose(out); ok&=left.empty(); printf("a/M in [%s/%s,%s/%s], kappa in [%s/%s,%s/%s]: closed A %ld, B %ld, outside %ld, left %zu (not closed at the smallest width %ld, not treated for time %ld); failed tries %ld %ld %ld %ld %ld; calls nu0 %ld index %ld; %.1f s\n",av[1],av[2],av[3],av[4],av[5],av[6],av[7],av[8],nA,nB,nO,left.size(),nW,nT,why[1],why[2],why[3],why[4],why[5],nnu,nix,sec());
  for(size_t i=0;i<left.size()&&i<4;i++) printf("left %.6f %.6f %.6f %.6f\n",left[i].a,left[i].b,left[i].c,left[i].d); printf(ok?"RESULT ALL CLOSED\n":"RESULT LEFT OPEN\n"); return ok?0:1; }
