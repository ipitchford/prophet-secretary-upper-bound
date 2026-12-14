/* verify3.c -- outward-rounded re-check of the pair inequality of Lemma 6 for the tabulated policy (Theorem 5).

   Same policy and the same bounding strategy as verify2.c, but every quantity is enclosed rigorously:
   * Interval arithmetic with outward rounding.  Each +,-,*,/ is computed in IEEE binary64 round-to-nearest and the
     result is moved one unit in the last place outwards (down() / up()).  Round-to-nearest is within half a unit of the
     exact result, so the moved endpoint is a valid bound.  Compile with -ffp-contract=off and without -ffast-math.
   * The exponential is computed here (Taylor polynomial of degree 13 on |r|<=1/16 with an explicit remainder, then
     repeated squaring), so no accuracy assumption on the platform's libm is needed.
   * I(x,y)=int_0^y e^{-xs}ds, J(x,y)=int_0^y s e^{-xs}ds and the divided differences that verify2.c evaluates by
     subtraction are written through chi_n(t)=int_0^1 u^n e^{-tu}du, which removes the cancellation:
        I(x,y)=y chi_0(xy),  J(x,y)=y^2 chi_1(xy),
        (e^{-ay}-e^{-by})/(b-a) = y e^{-my} chi_0(dy)          (m=min(a,b), d=|b-a|),
        (I(a,y)-I(b,y))/(b-a)   = sum_k (-d)^k y^{k+2} chi_{k+1}(my)/(k+1)!   for dy<=0.01 (alternating, remainder bounded),
                                  and the plain quotient (no harmful cancellation) for dy>0.01.
   * The acceptance time is bracketed by bisection on rigorous enclosures (no tolerance constants).
   * The long sums over time steps (nonnegative terms only) are computed in round-to-nearest and then multiplied by
     (1-2^-45); for k<=100 operations on nonnegative numbers the exact value is at least computed/(1+u)^100, u=2^-53,
     which exceeds the scaled value.  Values below 1e-250 are replaced by 0 (no underflow assumption).
   * Per-cell lower bounds are stored as float32 rounded downwards (halves the memory of verify2.c).
   No OpenMP: the brief for this run is one thread. */
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

typedef struct { double l, h; } iv;

static inline double up(double x){ if(x!=x||x==INFINITY) return x; if(x==0) return 4.9406564584124654e-324;
  union{double d;int64_t i;} u; u.d=x; if(x>0) u.i++; else u.i--; return u.d; }
static inline double down(double x){ return -up(-x); }
static inline iv P(double x){ iv r={x,x}; return r; }
static inline iv add(iv a, iv b){ iv r={down(a.l+b.l), up(a.h+b.h)}; return r; }
static inline iv sub(iv a, iv b){ iv r={down(a.l-b.h), up(a.h-b.l)}; return r; }
static inline iv neg(iv a){ iv r={-a.h,-a.l}; return r; }
static inline double mn(double x,double y){ return x<y?x:y; }
static inline double mx(double x,double y){ return x>y?x:y; }
static iv mul(iv a, iv b){
  if(a.l>=0 && b.l>=0){ iv r={down(a.l*b.l), up(a.h*b.h)}; return r; }
  double p1=a.l*b.l,p2=a.l*b.h,p3=a.h*b.l,p4=a.h*b.h;
  iv r={down(mn(mn(p1,p2),mn(p3,p4))), up(mx(mx(p1,p2),mx(p3,p4)))}; return r; }
static iv dv(iv a, iv b){ /* b must not contain 0 */
  if(!(b.l>0 || b.h<0)){ fprintf(stderr,"division by interval containing zero\n"); exit(3); }
  double p1=a.l/b.l,p2=a.l/b.h,p3=a.h/b.l,p4=a.h/b.h;
  iv r={down(mn(mn(p1,p2),mn(p3,p4))), up(mx(mx(p1,p2),mx(p3,p4)))}; return r; }
static inline iv hull(iv a, iv b){ iv r={mn(a.l,b.l), mx(a.h,b.h)}; return r; }
static inline iv clamp0(iv a){ if(a.l<0) a.l=0; if(a.h<0) a.h=0; return a; }

/* enclosure of e^t for a double t */
static iv exp_pt(double t){
  if(t < -708){ iv e=exp_pt(-708); iv r={0,e.h}; return r; }   /* e^t is increasing */
  if(t > 700){ fprintf(stderr,"exp argument too large\n"); exit(3); }
  int s=0; double r=t; while(fabs(r)>0.0625){ r*=0.5; s++; }   /* exact scaling by powers of two */
  iv R=P(r), term=P(1), sum=P(1);
  for(int k=1;k<=13;k++){ term=dv(mul(term,R),P((double)k)); sum=add(sum,term); }
  iv rem={-1e-27,1e-27}; sum=add(sum,rem);      /* |r|^14/14! e^{1/16} < 2e-28 */
  for(int i=0;i<s;i++) sum=mul(sum,sum);
  if(sum.l<0) sum.l=0; return sum; }
static inline iv exp_iv(iv a){ iv r={exp_pt(a.l).l, exp_pt(a.h).h}; return r; }

/* chi_n(t)=int_0^1 u^n e^{-tu} du, t>=0 a double */
static iv chi_pt(int n, double t){
  if(t<=1.0){
    iv T=P(t), pw=P(1), sum=P(0);   /* pw = t^k/k! */
    for(int k=0;k<=40;k++){
      iv term=dv(pw,P((double)(n+k+1)));
      sum = (k&1)? sub(sum,term) : add(sum,term);
      pw=dv(mul(pw,T),P((double)(k+1)));
      if(pw.h<1e-30) break;
    }
    /* t<=1: terms t^k/(k!(n+k+1)) alternate and decrease, so the omitted tail is at most the next term < 1e-30
       (and 1/41! < 1e-30 if the loop runs to the end) */
    iv rem={-1e-30,1e-30}; sum=add(sum,rem);
    if(sum.h>1.0/(n+1)) sum.h=up(1.0/(n+1));
    if(sum.l<0) sum.l=0; return sum;
  }
  iv T=P(t), e=exp_pt(-t), c=dv(sub(P(1),e),T);
  for(int m=1;m<=n;m++) c=dv(sub(mul(P((double)m),c),e),T);
  if(c.l<0) c.l=0; if(c.h>1.0/(n+1)) c.h=up(1.0/(n+1)); return c; }
static inline iv chi(int n, iv t){ t=clamp0(t); iv a=chi_pt(n,t.h), b=chi_pt(n,t.l); iv r={a.l,b.h}; return r; } /* decreasing in t */

static inline iv I1(double x, iv y){ return mul(y, chi(0, mul(P(x),y))); }
static inline iv J1(double x, iv y){ return mul(mul(y,y), chi(1, mul(P(x),y))); }
/* (e^{-ay}-e^{-by})/(b-a) */
static iv D1(double a, double b, iv y){
  double m=mn(a,b); iv d=clamp0(sub(P(mx(a,b)),P(m)));
  return mul(mul(y, exp_iv(neg(mul(P(m),y)))), chi(0, mul(d,y))); }
/* (I(a,y)-I(b,y))/(b-a) */
static iv CR(double a, double b, iv y){
  double m=mn(a,b); iv d=clamp0(sub(P(mx(a,b)),P(m)));
  iv dy=mul(d,y);
  if(dy.h<=0.01){
    iv my=mul(P(m),y), yk=mul(y,y), dk=P(1), sum=P(0), fact=P(1);
    for(int k=0;k<=4;k++){
      fact=mul(fact,P((double)(k+1)));                 /* (k+1)! */
      iv term=dv(mul(mul(dk,yk),chi(k+1,my)),fact);   /* d^k y^{k+2} chi_{k+1}(my)/(k+1)! */
      sum=(k&1)? sub(sum,term) : add(sum,term);
      dk=mul(dk,d); yk=mul(yk,y);
    }
    /* alternating series with decreasing terms: remainder <= d^5 y^7 chi_6/6! <= dy^5 y^2/(7*720) */
    double r=dy.h*dy.h; r=up(r*r); r=up(r*dy.h); r=up(r*up(y.h*y.h)); r=up(r/5040.0);
    iv rem={-r,r}; return add(sum,rem);
  }
  return dv(sub(I1(a,y),I1(b,y)), sub(P(b),P(a)));
}

typedef struct{ int K; iv D; const double*a; iv U[64], T[64]; } Br;
static iv DD;   /* 1/K */
static void setup(Br*b,int K,const double*a){ b->K=K; b->D=DD; b->a=a; b->U[0]=P(1);
  for(int k=0;k<K;k++) b->U[k+1]=mul(b->U[k], exp_iv(neg(mul(P(a[k]),DD))));
  b->T[K]=P(0); for(int k=K-1;k>=0;k--) b->T[k]=add(b->T[k+1], mul(b->U[k], I1(a[k],DD))); }
/* enclosure of A(tau)=int_tau^1 U for a double tau */
static iv Aof(const Br*b,double tau){
  if(tau>=1) return P(0); if(tau<=0) return b->T[0];
  int k0=(int)floor(tau*b->K); iv res={INFINITY,-INFINITY}; int any=0;
  for(int k=k0-1;k<=k0+1;k++){ if(k<0||k>=b->K) continue;
    iv s=sub(P(tau), mul(P((double)k),DD));
    if(s.h<0 || s.l>DD.h) continue;
    if(s.l<0) s.l=0; if(s.h>DD.h) s.h=DD.h;
    iv rest=clamp0(sub(DD,s));
    iv v=add(b->T[k+1], mul(mul(b->U[k], exp_iv(neg(mul(P(b->a[k]),s)))), I1(b->a[k],rest)));
    res=hull(res,v); any=1; }
  if(!any){ fprintf(stderr,"Aof: no step\n"); exit(3); }
  return res; }
/* largest found l with A(l) >= target (so the true acceptance time for any target <= Ahi is >= l) */
static double tau_lo(const Br*b,double Ahi){ if(Aof(b,0).l<Ahi) return 0; double l=0,h=1;
  for(int it=0;it<60;it++){ double m=0.5*(l+h); if(Aof(b,m).l>=Ahi) l=m; else h=m; } return l; }
/* smallest found h with A(h) <= target (so the true acceptance time for any target >= Alo is <= h) */
static double tau_hi(const Br*b,double Alo){ if(Alo<=0) return 1; double l=0,h=1;
  for(int it=0;it<60;it++){ double m=0.5*(l+h); if(Aof(b,m).h<=Alo) h=m; else l=m; } return h; }

static inline float fdown(double x){ float f=(float)x; if((double)f>x) f=nextafterf(f,-INFINITY); return f; }
static const double SCALE=1.0-2.8421709430404007e-14;  /* 1-2^-45 */
static inline double slo(double x){ if(x<1e-250) return 0; return x*SCALE; }

/* interpolation of a value between two coarse nodes with weight w (double, policy-defined) : enclosure */
static inline iv lin(double w, iv x0, iv x1){ return add(mul(sub(P(1),P(w)),x0), mul(P(w),x1)); }
static inline iv lini(iv w, iv x0, iv x1){ return add(mul(clamp0(sub(P(1),w)),x0), mul(w,x1)); }

/* Arguments as in verify2.c (F fine branches with caps fends[f+1], K steps, pre paths, cap brackets a0,a1 with weight tha,
   coarse nodes repc (last = 4.0 standing for the node at infinity), AC, RC (1e300 = the actual position), constant given as
   an enclosure [cl,ch], grid g[0..n]).  Outputs GL,GR (float, F*F*n) and tails (double, F*F). */
int verify3(int F,int K,const double*fends,const double*pre,const int*a0,const int*a1,const double*tha,
            int BC,const double*repc,const double*AC,const double*RC,double cl_,double ch_,int n,const double*g,
            float*GL,float*GR,double*TAILNC,double*TAILC,int fstart,int fend,double*stat){
  (void)cl_; iv C={cl_,ch_}; DD=dv(P(1),P((double)K));
  if(K>63) return -1;
  for(int i=1;i<=n;i++) if(!(g[i]>g[i-1])) return -2;
  double *Ll=malloc(sizeof(double)*n),*Lr=malloc(sizeof(double)*n);
  for(int i=0;i<n;i++){ iv d=sub(P(g[i+1]),P(g[i]));
    if(i==0){ Ll[i]=0; Lr[i]=g[1]; continue; }   /* on [0,g1]: 1-e^{-p}<=p */
    iv mid=mul(add(P(g[i]),P(g[i+1])),P(0.5)); iv e=exp_iv(neg(mid)); iv hd=mul(d,P(0.5));
    Ll[i]=sub(P(1),mul(e,add(P(1),hd))).h; Lr[i]=sub(P(1),mul(e,sub(P(1),hd))).h;
    /* tangent of the concave 1-e^{-p} at the midpoint: an upper bound on the interval */ }
  double *Spre=malloc(sizeof(double)*(n+1)),*S=malloc(sizeof(double)*(n+1)),*Snc=malloc(sizeof(double)*(n+1));
  double *w=malloc(sizeof(double)*K),*lv=malloc(sizeof(double)*K);
  double minAc=1e300; long ambig=0;
  for(int f=fstart;f<fend;f++){
    Br br; setup(&br,K,pre+(long)f*K); double ta=tha[f]; int A0=a0[f],A1=a1[f];
    double wp[64];
    for(int k=0;k<K;k++){ iv t=mul(P((double)k),DD);
      iv v=mul(br.U[k], sub(mul(clamp0(sub(P(1),t)),I1(br.a[k],DD)), J1(br.a[k],DD))); wp[k]=v.l>0?v.l:0; }
    for(int i=0;i<=n;i++){ double s=0; for(int k=0;k<K;k++) s+=wp[k]*mn(br.a[k],g[i]); Spre[i]=s; }
    int cell=0;
    for(int j=0;j<=n;j++){
      double zl=g[j], zh=(j<n)?g[j+1]:1e300;
      while(cell<F-1 && zl>=fends[cell+1]) cell++;            /* cell boundaries lie exactly on the grid */
      int b0=0; while(b0<BC-2 && zl>=repc[b0+1]) b0++;
      int b1=b0+1; iv tl,th;
      if(zl>=repc[BC-1]){ b0=b1=BC-1; tl=th=P(0); }
      else if(zl<repc[0]){ b0=0; b1=1; tl=th=P(0); }        /* below the first node: the first node */
      else { iv wd=sub(P(repc[b1]),P(repc[b0])); tl=dv(sub(P(zl),P(repc[b0])),wd); th=dv(sub(P(zh),P(repc[b0])),wd);
             if(th.h>1) th.h=1; if(th.l>1) th.l=1; tl=clamp0(tl); }
      iv Ab0=lin(ta,P(AC[A0*BC+b0]),P(AC[A1*BC+b0])), Ab1=lin(ta,P(AC[A0*BC+b1]),P(AC[A1*BC+b1]));
      iv Al=lini(tl,Ab0,Ab1), Ah=lini(th,Ab0,Ab1);
      double Amax=mx(Al.h,Ah.h), Amin=mn(Al.l,Ah.l);
      double tlo=tau_lo(&br,Amax), thi=tau_hi(&br,Amin);
      double Alb=Aof(&br,thi).l; if(Alb<0) Alb=0;
      const double *r00=RC+((long)A0*BC+b0)*K,*r01=RC+((long)A0*BC+b1)*K,*r10=RC+((long)A1*BC+b0)*K,*r11=RC+((long)A1*BC+b1)*K;
      double thL=tl.l, thH=th.h; double w0L=mx(0.0,down(1.0-thL)), w0H=mx(0.0,down(1.0-thH)), ta0=mx(0.0,down(1.0-ta)); /* complements clamped at 0 (exact values are >= 0) */
      iv V=P(0);
      for(int k=0;k<K;k++){
        /* upper bound of the post-arrival rate over the position interval */
        iv u0=lin(ta,P(mn(r00[k],zh)),P(mn(r10[k],zh))), u1=lin(ta,P(mn(r01[k],zh)),P(mn(r11[k],zh)));
        double bk=mx(lini(tl,u0,u1).h, lini(th,u0,u1).h);
        /* lower bound of the counted (position-capped) cutoff */
        iv l0=lin(ta,P(mn(r00[k],zl)),P(mn(r10[k],zl))), l1=lin(ta,P(mn(r01[k],zl)),P(mn(r11[k],zl)));
        lv[k]=mx(0,mn(lini(tl,l0,l1).l, lini(th,l0,l1).l));
        double ak=br.a[k]; iv t=mul(P((double)k),DD), tD=mul(P((double)(k+1)),DD), U=br.U[k], wk=P(0);
        iv len[2]; int dd[2]; int ns;
        if(tlo>=tD.h){ len[0]=DD; dd[0]=1; ns=1; }
        else if(tlo<=t.l){ len[0]=DD; dd[0]=0; ns=1; }
        else { ambig++; iv x=sub(P(tlo),t); if(x.l<0) x.l=0; if(x.h>DD.h) x.h=DD.h; len[0]=x; dd[0]=1; len[1]=clamp0(sub(DD,x)); dd[1]=0; ns=2; }
        for(int s=0;s<ns;s++){ iv y=len[s]; if(y.h<=0) continue;
          iv ea=exp_iv(neg(mul(P(ak),y))), eb=exp_iv(neg(mul(P(bk),y)));
          iv Ib=I1(bk,y);
          wk=add(wk, mul(V,Ib));
          if(dd[s]){ wk=add(wk, mul(U,CR(ak,bk,y))); V=add(mul(V,eb), mul(U,D1(ak,bk,y))); }
          else V=mul(V,eb);
          U=mul(U,ea); }
        w[k]=wk.l>0?wk.l:0;
      }
      int jc=j<n?j:n;
      for(int i=jc;i<=n;i++) S[i]=Spre[i];
      for(int k=0;k<K;k++){ double wk=w[k],l=lv[k]; if(wk<=0||l<=0) continue; for(int i=jc;i<=n;i++) S[i]+=wk*mn(l,g[i]); }
      int top=(j+1<n)?j+1:n;
      for(int i=0;i<=top;i++) Snc[i]=Spre[i];
      for(int k=0;k<K;k++){ double wk=w[k]; if(wk<=0) continue; double c00=r00[k],c10=r10[k],c01=r01[k],c11=r11[k];
        for(int i=0;i<=top;i++){ double p=g[i];
          double x0=ta0*mn(c00,p)+ta*mn(c10,p), x1=ta0*mn(c01,p)+ta*mn(c11,p);
          double v1=w0L*x0+thL*x1, v2=w0H*x0+thH*x1; Snc[i]+=wk*mn(v1,v2); } }
      float *gl=GL+((long)(f-fstart)*F+cell)*n,*gr=GR+((long)(f-fstart)*F+cell)*n; long tix=(long)(f-fstart)*F+cell;
      for(int i=0;i<n;i++){
        double ncl=0,ncr=0,cL=0,cR=0,L,Rr;
        if(i<=j+1 && i<=top){ ncl=(i==0)?0.0:sub(P(slo(Snc[i])),mul(C,P(Ll[i]))).l;
                              if(i+1<=top) ncr=sub(P(slo(Snc[i+1])),mul(C,P(Lr[i]))).l; }
        if(i+1>=jc){ cR=sub(add(P(slo(S[i+1])),P(Alb)),C).l; if(i>=jc) cL=sub(add(P(slo(S[i])),P(Alb)),C).l; }
        if(i+1<j){L=ncl;Rr=ncr;} else if(i+1==j){L=ncl;Rr=mn(ncr,cR);} else if(i==j){L=mn(ncl,cL);Rr=mn(ncr,cR);}
        else if(i==j+1){L=mn(ncl,cL);Rr=cR;} else {L=cL;Rr=cR;}
        float Lf=fdown(L), Rf=fdown(Rr); if(Lf<gl[i]) gl[i]=Lf; if(Rf<gr[i]) gr[i]=Rf;
      }
      double tc=sub(add(P(slo(S[n])),P(Alb)),C).l; if(tc<TAILC[tix]) TAILC[tix]=tc;
      if(j==n){ double tn=sub(P(slo(Snc[n])),C).l; if(tn<TAILNC[tix]) TAILNC[tix]=tn; }
      double ac=sub(P(Alb),C).l; if(ac<minAc) minAc=ac;
    }
  }
  stat[0]=minAc; stat[1]=(double)ambig;
  free(Ll);free(Lr);free(Spre);free(S);free(Snc);free(w);free(lv); return 0;
}

/* pair check: every sum must be >= 0; float+float in double rounds only if the exponents differ by > 29 bits, and
   round-to-nearest never changes the sign of a nonzero sum, so testing the computed sum is exact for the sign. */
long paircheck3(int B,int n,const double*g,const float*GL,const float*GR,const double*TAILNC,const double*TAILC,double*out,double*worst){
  long bad=0; double m0=1e300,m1=1e300,m2=1e300;
  for(int a=0;a<B;a++) for(int b=a;b<B;b++){
    const float*x=GL+((long)a*B+b)*n,*y=GL+((long)b*B+a)*n,*u=GR+((long)a*B+b)*n,*v=GR+((long)b*B+a)*n; double mm=1e300;
    for(int i=0;i<n;i++){ double s=(double)x[i]+(double)y[i]; if(s<0) bad++; if(i>0&&s<m1) m1=s; if(s<mm) mm=s;
                          s=(double)u[i]+(double)v[i]; if(s<0) bad++; if(i>0&&s<m1) m1=s; if(i==0){ double q=s/g[1]; if(q<m0) m0=q; } if(s<mm) mm=s; }
    double t1=sub(add(P(mn(TAILNC[a*B+b],TAILC[a*B+b])),P(mn(TAILNC[b*B+a],TAILC[b*B+a]))),P(0)).l; if(t1<0) bad++; if(t1<m2) m2=t1; if(t1<mm) mm=t1;
    worst[a*B+b]=worst[b*B+a]=mm; }
  out[0]=m0; out[1]=m1; out[2]=m2; return bad; }
