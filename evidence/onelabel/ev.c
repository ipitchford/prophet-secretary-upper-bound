#include <math.h>
/* Explicit policy: pre cutoff min(q0[k],m); item at position z accepted iff t>=tau; after a rejection cutoff min(rho[k],z).
   Piecewise-constant on N equal steps. Returns stream acceptance cdf Hs at the np ranks p[] and item acceptance A. */
static double I1(double x,double y){ return fabs(x*y)<1e-8? y*(1-x*y/2) : -expm1(-x*y)/x; }
static double J1(double x,double y){ return fabs(x*y)<1e-5? y*y*(0.5-x*y/3+x*x*y*y/8) : (I1(x,y)-y*exp(-x*y))/x; }
double eval(double m,double z,double tau,int N,const double*q0,const double*rho,int np,const double*p,double*Hs){
  double D=1.0/N,U=1,V=0,A=0; for(int i=0;i<np;i++) Hs[i]=0;
  for(int k=0;k<N;k++){
    double a=q0[k]<m?q0[k]:m, b=rho[k]<z?rho[k]:z, t=k*D;
    double seg[2][2]; int ns=0;            /* (length, reject flag) pieces of this step */
    if(tau>=t+D){seg[0][0]=D;seg[0][1]=1;ns=1;}
    else if(tau<=t){seg[0][0]=D;seg[0][1]=0;ns=1;}
    else{seg[0][0]=tau-t;seg[0][1]=1;seg[1][0]=t+D-tau;seg[1][1]=0;ns=2;}
    for(int s=0;s<ns;s++){
      double y=seg[s][0],d=seg[s][1]; if(y<=0) continue;
      double ea=exp(-a*y),eb=exp(-b*y),Ia=I1(a,y),Ib=I1(b,y);
      double wpre=U*((1-t)*Ia-J1(a,y));
      double cross= fabs(b-a)<1e-9? J1(a,y) : (Ia-Ib)/(b-a);
      double wpost=V*Ib+d*U*cross;
      for(int i=0;i<np;i++) Hs[i]+=wpre*(a<p[i]?a:p[i])+wpost*(b<p[i]?b:p[i]);
      if(d==0) A+=U*Ia;
      V=V*eb+d*U*(fabs(b-a)<1e-9? y*ea : (ea-eb)/(b-a));
      U*=ea; t+=y;
    }
  }
  return A;
}
