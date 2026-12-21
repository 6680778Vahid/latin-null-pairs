/* Search for null pairs of Latin squares with a group structure (used for order 8, Lemma 4.5).
 *
 * Looks for bijections phi, psi from an abelian group G of order n to {0,...,n-1} with
 *     sum over g of phi(g) psi(g+d) = 0 (mod n)   for every d in G.
 * Then A_ij = phi(i+j) and B_jl = psi(j+l) form a null pair. Method: simulated annealing.
 *
 * Compile:  gcc -O3 -o search_group search_group.c -lm
 * Run:      ./search_group SECONDS SEED n1 [n2 ...]     for G = Z_n1 x Z_n2 x ...
 * Example:  ./search_group 10 1 8                       order 8, G = Z_8
 *
 * Failure to find a pair proves nothing. Written by the AI system Claude (Anthropic).
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
#include <time.h>
static uint64_t s=88172645463325252ull; static inline uint64_t r(){s^=s<<13;s^=s>>7;s^=s<<17;return s;}
int n,k,m[6]; int add[128][128]; int f[2][128],C[128],D[128]; int w[256];
int main(int c,char**v){ if(c<4){fprintf(stderr,"usage: search_group SECONDS SEED n1 [n2 ...]\n");return 2;} int secs=atoi(v[1]); s^=(uint64_t)atoi(v[2])*0x9E3779B97F4A7C15ull; k=c-3;n=1;for(int i=0;i<k;i++){m[i]=atoi(v[3+i]);n*=m[i];}
 for(int a=0;a<n;a++)for(int b=0;b<n;b++){int x=a,y=b,z=0,u=1;for(int i=0;i<k;i++){z+=u*((x%m[i]+y%m[i])%m[i]);u*=m[i];x/=m[i];y/=m[i];}add[a][b]=z;}
 int neg[128];for(int a=0;a<n;a++)for(int b=0;b<n;b++)if(add[a][b]==0)neg[a]=b;
 // cost = number of prime-power steps missing
 for(int x=0;x<n;x++){int g=x?x:n,h=n;while(h){int t=g%h;g=h;h=t;} int q=n/g,co=0;for(int p=2;p<=q;p++)while(q%p==0){q/=p;co++;}w[x]=co;}
 time_t t0=time(0); long it=0; double T=1.0; int best=1<<30;
 while(1){
  for(int e=0;e<2;e++){for(int i=0;i<n;i++)f[e][i]=i;for(int i=n-1;i>0;i--){int j=r()%(i+1);int t=f[e][i];f[e][i]=f[e][j];f[e][j]=t;}}
  int E=0;for(int d=0;d<n;d++){long q=0;for(int g=0;g<n;g++)q+=f[0][g]*f[1][add[g][d]];C[d]=q%n;E+=w[C[d]];}
  long L=40000L*n; for(long q=0;q<L;q++){ T=1.2*pow(0.15/1.2,(double)q/L); it++;
   int e=r()&1,a=r()%n,b=r()%n;if(a==b)continue; int dl=f[e][b]-f[e][a],E2=0;
   for(int d=0;d<n;d++){int y= e==0? f[1][add[a][d]]-f[1][add[b][d]] : f[0][add[a][neg[d]]]-f[0][add[b][neg[d]]]; int z=(C[d]+dl*y)%n;if(z<0)z+=n;D[d]=z;E2+=w[z];}
   if(E2<=E||(r()>>11)*0x1p-53<exp((E-E2)/T)){int t=f[e][a];f[e][a]=f[e][b];f[e][b]=t;memcpy(C,D,sizeof(int)*n);E=E2;}
   if(E<best)best=E;
   if(E==0){printf("FOUND %d :",n);for(int i=0;i<k;i++)printf(" %d",m[i]);printf(" | ");for(int i=0;i<n;i++)printf("%d ",f[0][i]);printf("| ");for(int i=0;i<n;i++)printf("%d ",f[1][i]);puts("");return 0;}
  }
  if(time(0)-t0>secs){printf("none %d :",n);for(int i=0;i<k;i++)printf(" %d",m[i]);printf(" best defect %d\n",best);return 1;}
 }}
