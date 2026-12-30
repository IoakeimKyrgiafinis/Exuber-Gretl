/* The ready-made critical values of the gretl package exuber (crit = "table").
   Copyright (C) 2026 Ioakeim Kyrgiafinis and Theodore Panagiotidis. GPL-3.

   One set of simulated random walks per lag gives the critical values of ADF,
   SADF and GSADF for every sample size up to N, since the windows of a short
   sample are also windows of a longer one (the idea is that of exubercrit,
   the critical values of the R package exuber).

   gcc -O3 -march=native -ffast-math -o critical_values critical_values.c -lm
   ./critical_values LAG DRAWS N SEED OUTPUT
   The table was made with LAG = 0,...,4, DRAWS = 5000, N = 4000, SEED = 2026
   and OUTPUT = c0.txt,...,c4.txt. make_table.py then writes the file. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
#define V 8
typedef double vd __attribute__((vector_size(8*V)));
static inline vd mx(vd a,vd b){vd r;for(int v=0;v<V;v++)r[v]=a[v]>b[v]?a[v]:b[v];return r;}
static uint64_t s[4];
static inline uint64_t rl(uint64_t x,int k){return (x<<k)|(x>>(64-k));}
static uint64_t nx(void){uint64_t r=rl(s[1]*5,7)*9,t=s[1]<<17;s[2]^=s[0];s[3]^=s[1];s[1]^=s[2];s[0]^=s[3];s[2]^=t;s[3]=rl(s[3],45);return r;}
static double un(void){return ((nx()>>11)+0.5)*0x1.0p-53;}
static double nr(void){static int h=0;static double g;if(h){h=0;return g;}double u=sqrt(-2*log(un())),v=6.283185307179586*un();g=u*sin(v);h=1;return u*cos(v);}
static void sm(uint64_t x){for(int i=0;i<4;i++){x+=0x9e3779b97f4a7c15ULL;uint64_t z=x;z=(z^(z>>30))*0xbf58476d1ce4e5b9ULL;z=(z^(z>>27))*0x94d049bb133111ebULL;s[i]=z^(z>>31);}}
static int cf(const void*a,const void*b){float x=*(float*)a,y=*(float*)b;return (x>y)-(x<y);}
static int minw(int n){return (int)floor(n*(0.01+1.8/sqrt((double)n))+1e-9);}
static double qu(float*v,int n,double p){double h=(n-1)*p;int i=(int)h;return v[i]+(h-i)*(i+1<n?v[i+1]-v[i]:0);}
int main(int c,char**a){
 int L=atoi(a[1]),D=atoi(a[2]),N=atoi(a[3]);sm(atoi(a[4])*1000003ULL+L);
 int R=N-1-L,K=L+1; /* regression rows; K = columns besides the constant: L lags and the level */
 int M=minw(N); 
 float*BA=malloc(sizeof(float)*(size_t)D*(R+1)),*GS=malloc(sizeof(float)*(size_t)D*(N+1));
 vd*Y=aligned_alloc(64,sizeof(vd)*(N+1)),*dy=aligned_alloc(64,sizeof(vd)*(N+1)),*G=aligned_alloc(64,sizeof(vd)*(M+2)),*B=aligned_alloc(64,sizeof(vd)*(M+2));
 int*mn=malloc(sizeof(int)*(N+1));for(int n=1;n<=N;n++)mn[n]=minw(n);
 int m0=L+3; /* at least one degree of freedom */
 for(int d=0;d<D;d+=V){
  for(int v=0;v<V;v++){double y=0;for(int t=0;t<N;t++){double e=nr();y+=e;Y[t][v]=y;dy[t][v]=e;}} /* dy[t]=Y[t]-Y[t-1] */
  vd low;for(int v=0;v<V;v++)low[v]=-1e30;
  for(int m=0;m<=M;m++)G[m]=low;
  for(int e=1;e<=R;e++){ /* rows 1..e; row r: level Y[r-1+L], difference dy[r+L], lags dy[r+L-j] */
   vd z[8],S[8][8];memset(S,0,sizeof S);vd ref=Y[e-1+L],best=low,last=low;
   for(int m=0;m<=M;m++)B[m]=low;
   for(int len=1;len<=e;len++){int r=e-len+1;
    z[0]=dy[r]*0+1.0;for(int j=1;j<=L;j++)z[j]=dy[r+L-j];z[K]=Y[r-1+L]-ref;z[K+1]=dy[r+L];
    for(int i=0;i<=K+1;i++)for(int j=i;j<=K+1;j++)S[i][j]+=z[i]*z[j];
    if(len<m0)continue;
    vd Q[8][8];for(int i=0;i<=K+1;i++)for(int j=i;j<=K+1;j++)Q[i][j]=S[i][j];
    for(int h=0;h<K;h++){vd iv=1.0/Q[h][h];for(int i=h+1;i<=K+1;i++){vd f=Q[h][i]*iv;for(int j=i;j<=K+1;j++)Q[i][j]-=f*Q[h][j];}}
    vd xx=Q[K][K],xy=Q[K][K+1],yy=Q[K+1][K+1];
    vd ssr=yy-xy*xy/xx; vd w=ssr*xx/(double)(len-L-2); vd t;for(int v=0;v<V;v++)t[v]=xy[v]/sqrt(w[v]);
    last=t;
    if(len<=M){ /* B[len] = this window, suffix maximum afterwards */ B[len]=t;}
    else best=mx(best,t);
   }
   for(int v=0;v<V;v++)if(d+v<D)BA[(size_t)(d+v)*(R+1)+e]=(float)last[v];
   for(int m=M;m>=m0;m--){best=mx(best,B[m]);G[m]=mx(G[m],best);}
   int n=e+1+L; if(n<=N&&mn[n]>=m0&&mn[n]<=e)for(int v=0;v<V;v++)if(d+v<D)GS[(size_t)(d+v)*(N+1)+n]=(float)G[mn[n]][v];
  }
  if(d%200==0){fprintf(stderr,"lag %d draw %d\n",L,d);}
 }
 double p[3]={.9,.95,.99};float*w=malloc(sizeof(float)*D);
 FILE*o=fopen(a[5],"w");
 for(int e=m0;e<=R;e++){for(int d=0;d<D;d++)w[d]=BA[(size_t)d*(R+1)+e];qsort(w,D,4,cf);fprintf(o,"A %d %.4f %.4f %.4f\n",e,qu(w,D,p[0]),qu(w,D,p[1]),qu(w,D,p[2]));}
 for(int n=6;n<=N;n++){if(mn[n]<m0||mn[n]>n-1-L)continue;for(int d=0;d<D;d++)w[d]=GS[(size_t)d*(N+1)+n];qsort(w,D,4,cf);fprintf(o,"G %d %.4f %.4f %.4f\n",n,qu(w,D,p[0]),qu(w,D,p[1]),qu(w,D,p[2]));}
 /* running maximum of the ADF path from every smallest window */
 for(int m=m0;m<=M;m++){int hi=0;for(int n=1;n<=N;n++)if(mn[n]==m)hi=n;if(!hi)continue;hi=hi-1-L;
  float*xx=malloc(sizeof(float)*D);for(int d=0;d<D;d++)xx[d]=-1e30f;
  for(int e=m;e<=hi;e++){for(int d=0;d<D;d++){float x=BA[(size_t)d*(R+1)+e];if(x>xx[d])xx[d]=x;}
   int k=e-m; int keep=k<30||e==hi||(k<100&&k%5==0)||(k<400&&k%20==0)||(k<1200&&k%50==0)||k%100==0; if(!keep)continue;
   memcpy(w,xx,sizeof(float)*D);qsort(w,D,4,cf);fprintf(o,"S %d %d %.4f %.4f %.4f\n",m,e,qu(w,D,p[0]),qu(w,D,p[1]),qu(w,D,p[2]));}
  free(xx);}
 fclose(o);return 0;}
