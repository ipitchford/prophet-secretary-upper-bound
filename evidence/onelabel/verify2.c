#include <math.h>
#include <stdlib.h>
#include <string.h>
#ifdef _OPENMP
#include <omp.h>
#endif
/* Continuum check, interpolated design.
   Coarse data from the LPs: for coarse cap index a (cap values capc[a]) and coarse position index b (positions repc[b], last = infinity):
   AC[a][b] = acceptance probability of the labelled offer, RC[a][b][k] = post-arrival cutoff path (1e300 means "the actual position").
   Fine branch f: pre-arrival path pre[f][k]; coarse cap bracket (a0[f],a1[f]) with weight tha[f].
   Actual position z: bracket (b0,b1) of repc with weight th(z), linear in z (the node at infinity is placed at 4 by check.py).
   Policy: accept the labelled offer iff t>=tau, where A_f(tau) equals the interpolated AC; post-arrival cutoff = interpolated min(RC,z).
   Outputs lower bounds, on each interval of the grid g, of the surplus over all z in each fine cell (cells given by fends). */
static inline double I1(double x,double y){ return fabs(x*y)<1e-9? y*(1-x*y/2) : -expm1(-x*y)/x; }
static inline double J1(double x,double y){ return fabs(x*y)<1e-5? y*y*(0.5-x*y/3+x*x*y*y/8) : (I1(x,y)-y*exp(-x*y))/x; }
typedef struct{int K; double D; const double*a; double U[512],T[512];} Br;
static void setup(Br*b,int K,const double*a){ b->K=K;b->D=1.0/K;b->a=a; b->U[0]=1; for(int k=0;k<K;k++) b->U[k+1]=b->U[k]*exp(-a[k]*b->D);
  b->T[K]=0; for(int k=K-1;k>=0;k--) b->T[k]=b->T[k+1]+b->U[k]*I1(a[k],b->D); }
static double Aof(const Br*b,double tau){ if(tau>=1) return 0; if(tau<=0) return b->T[0]; int k=(int)(tau*b->K); if(k>=b->K) k=b->K-1; double s=tau-k*b->D;
  return b->T[k+1]+b->U[k]*exp(-b->a[k]*s)*I1(b->a[k],b->D-s); }
static double tauof(const Br*b,double A){ if(A>=b->T[0]) return 0; if(A<=0) return 1; int lo=0,hi=b->K; while(hi-lo>1){int m=(lo+hi)/2; if(b->T[m]>=A) lo=m; else hi=m;}
  double l=lo*b->D,h=(lo+1)*b->D; for(int it=0;it<60;it++){double m=(l+h)/2; if(Aof(b,m)>=A) l=m; else h=m;} return l; }
static inline double mn(double x,double y){return x<y?x:y;}
void verify2(int F,int K,const double*fends,const double*pre,const int*a0,const int*a1,const double*tha,const double*thaP,
             int BC,const double*repc,const double*AC,const double*RC,double c,int n,const double*g,
             double*GL,double*GR,double*TAILNC,double*TAILC){
  for(long i=0;i<(long)F*F*n;i++){GL[i]=1e300;GR[i]=1e300;} for(int i=0;i<F*F;i++){TAILNC[i]=1e300;TAILC[i]=1e300;}
  double *Ll=malloc(sizeof(double)*n),*Lr=malloc(sizeof(double)*n);
  for(int i=0;i<n;i++){ double d=g[i+1]-g[i]; if(i==0){Ll[i]=0;Lr[i]=g[1];} else {double e=exp(-(g[i]+g[i+1])/2); Ll[i]=1-e*(1+d/2); Lr[i]=1-e*(1-d/2);} }
  #pragma omp parallel for schedule(dynamic,1)
  for(int f=0;f<F;f++){
    Br br; setup(&br,K,pre+(long)f*K); double D=br.D,taA=tha[f],ta=thaP[f]; int A0=a0[f],A1=a1[f];
    double *Spre=calloc(n+1,sizeof(double)),*S=malloc(sizeof(double)*(n+1)),*Snc=malloc(sizeof(double)*(n+1)),*w=malloc(sizeof(double)*K),*lv=malloc(sizeof(double)*K);
    for(int k=0;k<K;k++){ double ak=br.a[k],wp=br.U[k]*((1-k*D)*I1(ak,D)-J1(ak,D)); for(int i=0;i<=n;i++) Spre[i]+=wp*(ak<g[i]?ak:g[i]); }
    int cell=0,b0=0;
    for(int j=0;j<=n;j++){
      double zl=g[j],zh=(j<n)?g[j+1]:1e300;
      while(cell<F-1 && zl>=fends[cell+1]-1e-12) cell++;
      int bb=0; while(bb<BC-2 && zl>=repc[bb+1]-1e-12) bb++; b0=bb;
      int b1=b0+1; double tl,th,tlA,thA;               /* weights for cutoff paths (tl,th) and for acceptance probabilities (tlA,thA) */
      if(zl>=repc[BC-1]-1e-12){ b0=b1=BC-1; tl=th=tlA=thA=0; }
      else if(zl<repc[0]-1e-12){ b0=0;b1=1; double wdt=repc[1]-repc[0]; tlA=thA=0; tl=th=0; (void)wdt; }   /* below the first node: use the first node */
      else { double wdt=repc[b1]-repc[b0]; tl=(zl-repc[b0])/wdt; th=(zh-repc[b0])/wdt; if(th>1) th=1; tlA=tl; thA=th; }
      double Ab0=(1-taA)*AC[A0*BC+b0]+taA*AC[A1*BC+b0], Ab1=(1-taA)*AC[A0*BC+b1]+taA*AC[A1*BC+b1];
      double Al=(1-tlA)*Ab0+tlA*Ab1, Ah=(1-thA)*Ab0+thA*Ab1, Amax=Al>Ah?Al:Ah, Amin=Al<Ah?Al:Ah;
      double tlo=tauof(&br,Amax)-1e-12, thi=tauof(&br,Amin)+1e-12; if(tlo<0) tlo=0; if(thi>1) thi=1;
      double Alb=Aof(&br,thi);
      const double *r00=RC+((long)A0*BC+b0)*K,*r01=RC+((long)A0*BC+b1)*K,*r10=RC+((long)A1*BC+b0)*K,*r11=RC+((long)A1*BC+b1)*K;
      double V=0;
      for(int k=0;k<K;k++){
        double u0=(1-ta)*mn(r00[k],zh)+ta*mn(r10[k],zh), u1=(1-ta)*mn(r01[k],zh)+ta*mn(r11[k],zh);
        double x1=(1-tl)*u0+tl*u1, x2=(1-th)*u0+th*u1, bk=x1>x2?x1:x2;           /* upper bound of the post-arrival rate */
        double l0=(1-ta)*mn(r00[k],zl)+ta*mn(r10[k],zl), l1=(1-ta)*mn(r01[k],zl)+ta*mn(r11[k],zl);
        double y1=(1-tl)*l0+tl*l1, y2=(1-th)*l0+th*l1; lv[k]=y1<y2?y1:y2;       /* lower bound of the counted cutoff */
        double ak=br.a[k],t=k*D,U=br.U[k],wk=0,len[2],dd[2]; int ns;
        if(tlo>=t+D){len[0]=D;dd[0]=1;ns=1;} else if(tlo<=t){len[0]=D;dd[0]=0;ns=1;} else {len[0]=tlo-t;dd[0]=1;len[1]=t+D-tlo;dd[1]=0;ns=2;}
        for(int s=0;s<ns;s++){ double y=len[s],d=dd[s]; if(y<=0) continue;
          double ea=exp(-ak*y),eb=exp(-bk*y),Ia=I1(ak,y),Ib=I1(bk,y);
          double cross=fabs(bk-ak)<1e-9? J1(ak,y):(Ia-Ib)/(bk-ak);
          wk+=V*Ib+d*U*cross;
          V=V*eb+d*U*(fabs(bk-ak)<1e-9? y*ea:(ea-eb)/(bk-ak)); U*=ea; }
        w[k]=wk;
      }
      /* S counts with cutoffs capped at zl: used where the offer counts (p>=z). Snc uses no position cap: valid where p<=z. */
      int jc=j<n?j:n;
      for(int i=jc;i<=n;i++) S[i]=Spre[i];
      for(int k=0;k<K;k++){ double wk=w[k],l=lv[k]; if(wk<=0||l<=0) continue; for(int i=jc;i<=n;i++) S[i]+=wk*(l<g[i]?l:g[i]); }
      int top=(j+1<n)?j+1:n;
      for(int i=0;i<=top;i++) Snc[i]=Spre[i];
      for(int k=0;k<K;k++){ double wk=w[k]; if(wk<=0) continue; double c00=r00[k],c10=r10[k],c01=r01[k],c11=r11[k];
        for(int i=0;i<=top;i++){ double p=g[i]; double x0=(1-ta)*mn(c00,p)+ta*mn(c10,p), x1=(1-ta)*mn(c01,p)+ta*mn(c11,p);
          double v1=(1-tl)*x0+tl*x1, v2=(1-th)*x0+th*x1; Snc[i]+=wk*(v1<v2?v1:v2); } }
      double *gl=GL+((long)f*F+cell)*n,*gr=GR+((long)f*F+cell)*n;
      for(int i=0;i<n;i++){
        double ncl=0,ncr=0,cl=0,cr=0,L,Rr;
        if(i<=j+1 && i<=top){ ncl=Snc[i]-c*Ll[i]; if(i+1<=top) ncr=Snc[i+1]-c*Lr[i]; }
        if(i+1>=jc){ cr=S[i+1]+Alb-c; if(i>=jc) cl=S[i]+Alb-c; }
        if(i+1<j){L=ncl;Rr=ncr;} else if(i+1==j){L=ncl;Rr=ncr<cr?ncr:cr;} else if(i==j){L=ncl<cl?ncl:cl;Rr=ncr<cr?ncr:cr;}
        else if(i==j+1){L=ncl<cl?ncl:cl;Rr=cr;} else {L=cl;Rr=cr;}
        if(L<gl[i]) gl[i]=L; if(Rr<gr[i]) gr[i]=Rr;
      }
      double tc=S[n]+Alb-c; if(tc<TAILC[f*F+cell]) TAILC[f*F+cell]=tc;
      if(j==n){ double tn=Snc[n]-c; if(tn<TAILNC[f*F+cell]) TAILNC[f*F+cell]=tn; }
    }
    free(Spre);free(S);free(Snc);free(w);free(lv);
  }
  free(Ll);free(Lr);
}
double paircheck(int B,int n,const double*GL,const double*GR,const double*TAILNC,const double*TAILC,double*worst){
  double m=1e300; for(int a=0;a<B;a++) for(int b=a;b<B;b++){ const double*x=GL+((long)a*B+b)*n,*y=GL+((long)b*B+a)*n,*u=GR+((long)a*B+b)*n,*v=GR+((long)b*B+a)*n; double mm=1e300;
      for(int i=0;i<n;i++){ double s=x[i]+y[i]; if(s<mm) mm=s; s=u[i]+v[i]; if(s<mm) mm=s; }
      double tn1=TAILNC[a*B+b],tn2=TAILNC[b*B+a],tc1=TAILC[a*B+b],tc2=TAILC[b*B+a];
      double t1=(tn1<tc1?tn1:tc1)+(tn2<tc2?tn2:tc2); if(t1<mm) mm=t1;
      worst[a*B+b]=worst[b*B+a]=mm; if(mm<m) m=mm; }
  return m; }
/* three minima over all cell pairs: the first grid interval at its right end divided by g[1] (a margin on the slope at rank 0),
   all later grid intervals, and the tail beyond the grid */
void pairsummary(int B,int n,const double*g,const double*GL,const double*GR,const double*TAILNC,const double*TAILC,double*out){
  double m0=1e300,m1=1e300,m2=1e300;
  for(int a=0;a<B;a++) for(int b=a;b<B;b++){ const double*x=GL+((long)a*B+b)*n,*y=GL+((long)b*B+a)*n,*u=GR+((long)a*B+b)*n,*v=GR+((long)b*B+a)*n;
      double s=(u[0]+v[0])/g[1]; if(s<m0) m0=s;
      for(int i=1;i<n;i++){ s=x[i]+y[i]; if(s<m1) m1=s; s=u[i]+v[i]; if(s<m1) m1=s; }
      double tn1=TAILNC[a*B+b],tn2=TAILNC[b*B+a],tc1=TAILC[a*B+b],tc2=TAILC[b*B+a];
      s=(tn1<tc1?tn1:tc1)+(tn2<tc2?tn2:tc2); if(s<m2) m2=s; }
  out[0]=m0; out[1]=m1; out[2]=m2; }
