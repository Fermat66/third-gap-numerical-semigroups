/* arboles_T3.c -- The T_3-forest (Section 6) and Remark 6.5.
 * Build:  cc -O2 -o arboles_T3 arboles_T3.c
 * Usage:  ./arboles_T3 g        (one genus g, 3 <= g <= 32)
 * Output for genus g:
 *   n_g; number of roots (m >= g-1, Proposition 6.1); E_g = number of S with
 *   m <= g-2 and T_3(S) not a semigroup; number of valid S;
 *   "depth:" t_{g,0}, t_{g,1}, ..., t_{g,g} (semigroups by depth r(S));
 *   "indeg:" histogram of the number of preimages of each image T_3(S);
 *   one line "T F F2 root=.. size=.. prof: ..." per tree rooted at O_{g,F,F2},
 *   with its size and its number of semigroups at each depth.
 * data/arboles_T3_g5-32.txt is the concatenation for g = 5..32 (see README).
 */
// Enumerate numerical semigroups by genus (tree of Rosales et al.), apply T3.
// gaps stored as uint64 bitmask (requires F<=63, i.e. g<=32).
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
typedef uint64_t u64;
#define MAXG 32
static int G;
static long N[MAXG+1], nbig[MAXG+1], nfail[MAXG+1], nvalid[MAXG+1];
static long depth[MAXG+1][MAXG+1];          // valid S (incl roots? no) by depth r
static long tree[MAXG+1][64][64];           // (F,F2) -> number of valid S
static long treed[MAXG+1][64][64][MAXG+1];  // (F,F2,r)
static int isroot[MAXG+1][64][64];
// hash of images for in-degree
static u64 *H; static int *Hc; static long HS;
static int ing(u64 x,int g){return (x>>x?0:0);}
static inline int isgap(u64 gm,int x){return x<64 && ((gm>>x)&1);}
static int is_sg(u64 gm){ // gm gaps set, check closure
  int F=63-__builtin_clzll(gm);
  for(int a=1;a<=F;a++) if(!isgap(gm,a)){
     // (elements shifted by a) intersect gaps must be empty
     for(int b=a;a+b<=F;b++) if(!isgap(gm,b)&&isgap(gm,a+b)) return 0;
  }
  return 1;
}
static void hadd(u64 k){ u64 h=(k*0x9E3779B97F4A7C15ULL)%HS; while(H[h]&&H[h]!=k) h=(h+1)%HS; H[h]=k; Hc[h]++; }
static void visit(u64 gm,int F,int m,int g){
  N[g]++;
  if(g==G){
    if(m>=g-1){ nbig[g]++; return; }
    int gp[64],k=0; for(int x=F;x>0;x--) if(isgap(gm,x)) gp[k++]=x;
    int F2=gp[1],F3=gp[2];
    u64 nm=(gm&~(1ULL<<F3))|(1ULL<<m);
    if(!is_sg(nm)){ nfail[g]++; return; }
    nvalid[g]++;
    int r=0; for(int s=1;s<=g-2;s++) if(!isgap(gm,s)) r++;
    depth[g][r]++; tree[g][F][F2]++; treed[g][F][F2][r]++;
    hadd(nm);
    return;
  }
  for(int x=F+1;x<=F+m;x++){
    if(x>63) break;
    int gen=1; for(int a=m;a<=x/2;a++) if(!isgap(gm,a)&&!isgap(gm,x-a)){gen=0;break;}
    if(!gen) continue;
    u64 n2=gm|(1ULL<<x); int m2=m;
    if(x==m){ m2=m+1; while(isgap(n2,m2)) m2++; }
    visit(n2,x,m2,g+1);
  }
}
int main(int argc,char**argv){
  G=atoi(argv[1]);
  HS=40000003; H=calloc(HS,8); Hc=calloc(HS,sizeof(int));
  // root N: gaps none, F=-1, m=1. children: x in [0? ] -> start from <2,3>? do genus0 manually
  // genus 1: gaps {1}, F=1,m=2
  if(G<3){return 0;}
  visit(0x2ULL,1,2,1);
  int g=G;
  printf("g=%d n_g=%ld  m>=g-1:%ld  fail(m<=g-2):%ld  valid:%ld\n",g,N[g],nbig[g],nfail[g],nvalid[g]);
  printf("depth:"); for(int r=0;r<=g;r++) printf(" %ld",depth[g][r]); printf("\n");
  // in-degree histogram of images
  long indeg[64]={0}; for(long i=0;i<HS;i++) if(Hc[i]) indeg[Hc[i]<64?Hc[i]:63]++;
  printf("indeg:"); for(int i=1;i<64;i++) if(indeg[i]) printf(" %d:%ld",i,indeg[i]); printf("\n");
  // trees: roots O_{g,F,F2}
  for(int F=1;F<64;F++) for(int F2=1;F2<F;F2++){
    if(F2<=g-2) continue;
    u64 gm=(1ULL<<F)|(1ULL<<F2); for(int i=1;i<=g-2;i++) gm|=1ULL<<i;
    int rootok=is_sg(gm);
    if(rootok||tree[g][F][F2]){
      printf("T %d %d root=%d size=%ld prof:",F,F2,rootok,tree[g][F][F2]);
      for(int r=1;r<=g;r++) printf(" %ld",treed[g][F][F2][r]); printf("\n");
    }
  }
}
