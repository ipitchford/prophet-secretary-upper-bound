#include <math.h>
#include <stdlib.h>
#include <string.h>
/* Limiting model: Poisson stream with levels x[j], rates p[j]; jackpot weight jw (gain term);
   K labelled offers (K<=14), offer i has na[i] atoms (y,w), remaining mass pays 0.
   Returns optimal online value with unit time, all offers outstanding. RK4 in remaining time. */
static int L,K; static const double *X,*P; static double JW; static int NA[16]; static const double *Y[16],*Wt[16];
static inline double f(double z){double g=JW; for(int j=0;j<L;j++) if(X[j]>z) g+=P[j]*(X[j]-z); return g;}
static inline double em(int i,double z){double g=0,tot=0; for(int a=0;a<NA[i];a++){tot+=Wt[i][a]; g+=Wt[i][a]*(Y[i][a]>z?Y[i][a]:z);} return g+(1-tot)*z;}
static int *PC; static double *W,*W0;
static void deriv(double s,const double*Z,double*dZ){
  int NS=1<<K; 
  for(int S=0;S<NS;S++){int m=PC[S]; W[S]=(s<=0)?W0[S]:Z[S]/pow(s,m);}
  for(int S=0;S<NS;S++){int m=PC[S]; double sg=0;
    for(int i=0;i<K;i++) if(S>>i&1) sg+=em(i,W[S&~(1<<i)]);
    if(m==0) dZ[S]=f(W[S]);
    else if(s<=0) dZ[S]=(m==1)?sg:0.0;
    else dZ[S]=pow(s,m)*f(W[S])+pow(s,m-1)*sg;
  }
}
double solve(int L_,const double*x,const double*p,double jw,int K_,const int*na,const double*y,const double*w,int N){
  L=L_;X=x;P=p;K=K_;JW=jw; int off=0; for(int i=0;i<K;i++){NA[i]=na[i];Y[i]=y+off;Wt[i]=w+off;off+=na[i];}
  int NS=1<<K; PC=malloc(NS*sizeof(int)); W=malloc(NS*sizeof(double)); W0=malloc(NS*sizeof(double));
  double *Z=calloc(NS,sizeof(double)),*k1=malloc(NS*8),*k2=malloc(NS*8),*k3=malloc(NS*8),*k4=malloc(NS*8),*T=malloc(NS*8);
  for(int S=0;S<NS;S++){int c=0,t=S; while(t){c+=t&1;t>>=1;} PC[S]=c;}
  W0[0]=0; for(int S=1;S<NS;S++){double g=0;for(int i=0;i<K;i++) if(S>>i&1) g+=em(i,W0[S&~(1<<i)]); W0[S]=g/PC[S];}
  double h=1.0/N;
  for(int n=0;n<N;n++){double s=n*h;
    deriv(s,Z,k1); for(int S=0;S<NS;S++)T[S]=Z[S]+h/2*k1[S];
    deriv(s+h/2,T,k2); for(int S=0;S<NS;S++)T[S]=Z[S]+h/2*k2[S];
    deriv(s+h/2,T,k3); for(int S=0;S<NS;S++)T[S]=Z[S]+h*k3[S];
    deriv(s+h,T,k4); for(int S=0;S<NS;S++)Z[S]+=h/6*(k1[S]+2*k2[S]+2*k3[S]+k4[S]);
  }
  double r=Z[NS-1]; free(PC);free(W);free(W0);free(Z);free(k1);free(k2);free(k3);free(k4);free(T); return r;
}
