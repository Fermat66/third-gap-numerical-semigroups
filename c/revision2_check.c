/* revision2_check.c -- Second independent exhaustive check, up to genus 32.
 * Build:  cc -O2 -o revision2_check revision2_check.c
 * Usage:  ./revision2_check GMAX DETAIL     (data file: ./revision2_check 32 22,
 *         about 25 s). Statements involving all k (m32, m33, orb) are checked
 *         only for g <= DETAIL.
 * Per genus: n_g; f3..f6 (Table 1); ff2m = #{S: F-F_2 = m} and bij = number
 * of semigroups of genus g-1 for which F+m is a minimal generator (they must
 * agree: Remark 7.3(2)); A, Ain = failures of type (A), all / with m <= g-2;
 * E = E_g; roots and formula (Proposition 6.1); maxd, cnt = maximum depth and
 * number of semigroups attaining it (Theorem 6.4); ntrees = number of
 * nontrivial trees, (g-1)(g-4)/2 by Proposition 6.3; m32, m43, m33 =
 * mismatches with Theorem 3.2, Theorem 4.3 and Proposition 3.3; orb = failures
 * of Corollary 5.4; fail3 = number of S with T_3(S) not a semigroup;
 * t: = t_{g,1}, t_{g,2}, ...
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
typedef uint64_t u64;
#define MAXG 33
int GMAX, DETAIL;
long long ng[MAXG], fail[MAXG][8], ff2m[MAXG], typeA[MAXG], typeAin[MAXG], Eg[MAXG], roots[MAXG];
long long t[MAXG][40], mism32[MAXG], mism43[MAXG], mism33[MAXG], orbitbad[MAXG], bij[MAXG];
long long maxd[MAXG], maxdcnt[MAXG]; char pairs[MAXG][64][64];
static inline int inS(u64 G,int n){return n>=64?1:!((G>>n)&1);}
static int closed(u64 H){ /* H gap mask, 0 not gap */
  u64 E=~H & ~1ULL; int mx=63-__builtin_clzll(H);
  for(int u=1;u<mx;u++) if((E>>u)&1){ if((E<<u)&H) return 0; }
  return 1;}
static int gapsdesc(u64 G,int*f){int c=0;for(int n=63;n>=1;n--) if((G>>n)&1) f[c++]=n; return c;}
static int Tk(u64 G,int m,int x){u64 H=(G|(1ULL<<m))&~(1ULL<<x);return closed(H);}
static void visit(u64 G,int g){
  int f[64]; gapsdesc(G,f); int F=f[0]; int m=1; while(!inS(G,m)) m++;
  ng[g]++;
  for(int k=3;k<=6;k++) if(k<=g && !Tk(G,m,f[k-1])) fail[g][k]++;
  if(g>=2 && F-f[1]==m) ff2m[g]++;
  /* bijection: x=F+m minimal generator */
  { int x=F+m; int ok=1; for(int s=m;s<=x/2;s++) if(inS(G,s)&&inS(G,x-s)){ok=0;break;} if(g>=1&&ok&&g+1<MAXG) bij[g+1]++; }
  if(g>=3){
    int F2=f[1],F3=f[2]; int ok3=Tk(G,m,F3);
    if(2*F3==F2||2*F3==F){typeA[g]++; if(m<=g-2) typeAin[g]++;}
    /* Thm 4.3 */
    int Ex=0; /* E: check 2F3==m */ if(2*F3==m) Ex=1;
    int c=(!Ex)&&!(2*F3==F2||2*F3==F);
    if(c && F-F2==m){ int a=F2-F3; if(!(a<m)) c=0; else { int w=a; while(!inS(G,w)) w+=m; if(w<a+2*m) c=0; } }
    if(c!=ok3) mism43[g]++;
    if(m>=g-1) roots[g]++;
    else if(!ok3) Eg[g]++;
    else { int r=0; for(int s=1;s<=g-2;s++) if(inS(G,s)) r++; t[g][r]++;
      if(r>maxd[g]){maxd[g]=r;maxdcnt[g]=0;} if(r==maxd[g]) maxdcnt[g]++;
      if(r==1) pairs[g][F][F2]=1;
      if(g<=DETAIL){ u64 H=G; int mm=m, steps=0, bad=0;
        while(mm<=g-2){ int ff[64]; gapsdesc(H,ff); u64 H2=(H|(1ULL<<mm))&~(1ULL<<ff[2]); if(!closed(H2)){bad=1;break;} H=H2; steps++; mm=1; while(!inS(H,mm)) mm++; }
        u64 O=0; for(int s=1;s<=g-2;s++) O|=1ULL<<s; O|=1ULL<<F; O|=1ULL<<F2;
        if(bad||H!=O||steps!=r) orbitbad[g]++; }
    }
  }
  if(g<=DETAIL){
    for(int k=1;k<=g;k++){ int ok=Tk(G,m,f[k-1]); int fk=f[k-1];
      int c1 = inS(G,2*fk) && 2*fk!=m; int c=c1;
      for(int j=1;j<=k-2;j++){ int d=f[j-1]-fk; if(inS(G,d)&&d!=m) c=0; }
      if(c!=ok) mism32[g]++;
      if(m<=g-k+1){ /* Prop 3.3 */ int c3=1; for(int i=0;i<k-1;i++) if(2*fk==f[i]) c3=0;
        for(int j=0;j<k-1;j++){ int y=f[j]-m, in=0; for(int i=0;i<k-1;i++) if(f[i]==y) in=1;
          if(in){ int d=f[j]-fk, q=d/m, r=d%m; if(r==0) c3=0; else { int w=r; while(!inS(G,w)) w+=m; int kap=(w-r)/m; if(!(kap>q)) c3=0; } } }
        if(c3!=ok) mism33[g]++; }
    }
  }
  if(g==GMAX) return;
  for(int x=F+1;x<=F+m && x<64;x++){ int ok=1; for(int s=m;s<=x/2;s++) if(inS(G,s)&&inS(G,x-s)){ok=0;break;} if(ok) visit(G|(1ULL<<x),g+1); }
}
int main(int argc,char**argv){GMAX=atoi(argv[1]);DETAIL=atoi(argv[2]);
  /* root N genus 0: children remove 1 */ ng[0]=1; visit(1ULL<<1,1);
  for(int g=1;g<=GMAX;g++){ int np=0; for(int a=0;a<64;a++)for(int b=0;b<64;b++) np+=pairs[g][a][b];
    printf("g=%d n=%lld f3=%.4f f4=%.4f f5=%.4f f6=%.4f ff2m=%lld(%.4f) bij=%lld A=%lld Ain=%lld E=%lld roots=%lld formula=%d maxd=%lld cnt=%lld ntrees=%d m32=%lld m43=%lld m33=%lld orb=%lld fail3=%lld\n",g,ng[g],
     (double)fail[g][3]/ng[g],(double)fail[g][4]/ng[g],(double)fail[g][5]/ng[g],(double)fail[g][6]/ng[g],ff2m[g],(double)ff2m[g]/ng[g],bij[g],typeA[g],typeAin[g],Eg[g],roots[g],(g*g-3*g+8)/2,maxd[g],maxdcnt[g],np,mism32[g],mism43[g],mism33[g],orbitbad[g],fail[g][3]);
    printf("   t:"); for(int r=1;r<40;r++) if(t[g][r]) printf(" %lld",t[g][r]); printf("\n"); }
}
