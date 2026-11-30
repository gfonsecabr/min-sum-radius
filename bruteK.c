// Exact brute force for k-MinSumRadius on small planar point sets (n<=20).
// Input: k n, then n lines "x y".  Computes r(S) for all subsets S, then
// OPT_j(S) for j=1..k by submask DP (O(k 3^n)).  Output: OPT_1..OPT_k of the
// full set, then the k cluster bitmasks of an optimal k-solution (some may be
// 0).  Ties are broken towards FEWER clusters (strict improvement required),
// so the reported solution uses the minimum number of non-empty clusters among
// optimal solutions found by the DP.
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
typedef struct { double x, y, r2; } Circ;
static double X[32], Y[32];
static Circ c2(int a,int b){Circ c;c.x=(X[a]+X[b])/2;c.y=(Y[a]+Y[b])/2;c.r2=(X[a]-c.x)*(X[a]-c.x)+(Y[a]-c.y)*(Y[a]-c.y);return c;}
static Circ c3(int a,int b,int d){double ax=X[a],ay=Y[a],bx=X[b],by=Y[b],cx=X[d],cy=Y[d];
 double D=2*(ax*(by-cy)+bx*(cy-ay)+cx*(ay-by));Circ c;
 if(fabs(D)<1e-300){Circ u=c2(a,b),v=c2(a,d),w=c2(b,d);c=u;if(v.r2>c.r2)c=v;if(w.r2>c.r2)c=w;return c;}
 double a2=ax*ax+ay*ay,b2=bx*bx+by*by,cc=cx*cx+cy*cy;
 c.x=(a2*(by-cy)+b2*(cy-ay)+cc*(ay-by))/D;c.y=(a2*(cx-bx)+b2*(ax-cx)+cc*(bx-ax))/D;
 c.r2=(ax-c.x)*(ax-c.x)+(ay-c.y)*(ay-c.y);return c;}
static int inside(Circ c,int p){double dx=X[p]-c.x,dy=Y[p]-c.y;return dx*dx+dy*dy<=c.r2*(1+1e-12)+1e-15;}
static double med(int*idx,int m){if(m<=1)return 0;Circ c=c2(idx[0],idx[1]);
 for(int i=2;i<m;i++)if(!inside(c,idx[i])){c.x=X[idx[i]];c.y=Y[idx[i]];c.r2=0;
  for(int j=0;j<i;j++)if(!inside(c,idx[j])){c=c2(idx[i],idx[j]);
   for(int k=0;k<j;k++)if(!inside(c,idx[k]))c=c3(idx[i],idx[j],idx[k]);}}
 return sqrt(c.r2);}
int main(){int k,n;if(scanf("%d %d",&k,&n)!=2)return 1;
 for(int i=0;i<n;i++)scanf("%lf %lf",&X[i],&Y[i]);
 int N=1<<n; double *r=malloc(sizeof(double)*N); int idx[32];
 for(int S=0;S<N;S++){int m=0;for(int i=0;i<n;i++)if(S>>i&1)idx[m++]=i;
  for(int i=m-1;i>0;i--){int j=rand()%(i+1);int t=idx[i];idx[i]=idx[j];idx[j]=t;}
  r[S]=med(idx,m);}
 double **o=malloc(sizeof(double*)*(k+1)); int **arg=malloc(sizeof(int*)*(k+1));
 o[1]=r; arg[1]=NULL;
 for(int j=2;j<=k;j++){o[j]=malloc(sizeof(double)*N);arg[j]=malloc(sizeof(int)*N);
  for(int S=0;S<N;S++){double best=o[j-1][S];int bt=0; // bt=0: use j-1 clusters
   if(S){int low=S&-S,rest=S^low;
    for(int U=rest;;U=(U-1)&rest){int T=U|low;if(T!=S){double v=r[T]+o[j-1][S^T];
      if(v<best-1e-12){best=v;bt=T;}} if(U==0)break;}}
   o[j][S]=best;arg[j][S]=bt;}}
 int full=N-1; for(int j=1;j<=k;j++)printf("%.12f ",o[j][full]);
 int S=full; int out[32]; for(int j=0;j<k;j++)out[j]=0;
 for(int j=k;j>=1;j--){ if(j==1){out[0]=S;break;} int T=arg[j][S]; if(T==0) continue; out[j-1]=T; S^=T; }
 for(int j=0;j<k;j++)printf("%d ",out[j]); printf("\n"); return 0;}
