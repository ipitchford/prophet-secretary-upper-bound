#include <math.h>
#include <string.h>
/* Poisson stream: levels x[j], rates p[j], plus jackpot contributing gain 1 (K->inf).
   k<=3 labelled offers, offer i has na[i] atoms y[i][a], w[i][a] (probabilities, may sum<1: rest is 0).
   Returns optimal online value W_full(1). N RK4 steps in remaining time s. */
static int L; static const double *X,*P; static int K; static int NA[3]; static const double *Y[3],*Wt[3];
static double f(double z){double g=1.0; for(int j=0;j<L;j++) if(X[j]>z) g+=P[j]*(X[j]-z); return g;}
static double em(int i,double z){double g=0,tot=0; for(int a=0;a<NA[i];a++){tot+=Wt[i][a]; g+=Wt[i][a]*(Y[i][a]>z?Y[i][a]:z);} return g+(1-tot)*z;}
static int pc(int S){int c=0; while(S){c+=S&1;S>>=1;} return c;}
static void deriv(double s,const double*Z,const double*W0,double*dZ){
  int NS=1<<K; double W[8];
  for(int S=0;S<NS;S++){int m=pc(S); W[S]=(s<=0)?W0[S]:Z[S]/pow(s,m);}
  for(int S=0;S<NS;S++){int m=pc(S); double sg=0;
    for(int i=0;i<K;i++) if(S>>i&1) sg+=em(i,W[S&~(1<<i)]);
    dZ[S]=pow(s,m)*f(W[S]) + (m>0? pow(s,m-1)*sg : 0.0);
    if(m==1 && s<=0) dZ[S]=f(W[S])*0+sg; /* s^0*f? m=1: s^1 f ->0 ; s^0 sg */
    if(m==1 && s<=0) dZ[S]=sg;
  }
}
double solve(int L_,const double*x,const double*p,int K_,const int*na,const double*y,const double*w,int N,double*Wout){
  L=L_;X=x;P=p;K=K_; int off=0; for(int i=0;i<K;i++){NA[i]=na[i];Y[i]=y+off;Wt[i]=w+off;off+=na[i];}
  int NS=1<<K; double W0[8],Z[8],k1[8],k2[8],k3[8],k4[8],T[8];
  /* W_S(0): random order among labelled only */
  W0[0]=0; for(int S=1;S<NS;S++){int m=pc(S);double g=0;for(int i=0;i<K;i++) if(S>>i&1) g+=em(i,W0[S&~(1<<i)]); W0[S]=g/m;}
  for(int S=0;S<NS;S++) Z[S]=0;
  double h=1.0/N;
  for(int n=0;n<N;n++){double s=n*h;
    deriv(s,Z,W0,k1); for(int S=0;S<NS;S++)T[S]=Z[S]+h/2*k1[S];
    deriv(s+h/2,T,W0,k2); for(int S=0;S<NS;S++)T[S]=Z[S]+h/2*k2[S];
    deriv(s+h/2,T,W0,k3); for(int S=0;S<NS;S++)T[S]=Z[S]+h*k3[S];
    deriv(s+h,T,W0,k4); for(int S=0;S<NS;S++)Z[S]+=h/6*(k1[S]+2*k2[S]+2*k3[S]+k4[S]);
  }
  if(Wout) for(int S=0;S<NS;S++) Wout[S]=Z[S];
  return Z[NS-1];
}
