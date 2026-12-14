/* revision_final_check.c -- Exhaustive check of most computational
 * statements of the paper, for every numerical semigroup of genus g <= GM.
 * Build:  cc -O2 -o revision_final_check revision_final_check.c
 * Usage:  ./revision_final_check 27      (about 10 s; GM <= 30)
 * Per genus: n_g; f3..f6 = proportion of S with T_k(S) not a semigroup
 * (Table 1); A = failures of type (A), 2F_3 in {F_2,F} (Remark 7.3(1));
 * ff2m = proportion with F-F_2 = m (Remark 7.3(2)); E = E_g; roots and form =
 * number of roots and the formula of Proposition 6.1; maxd(c) = maximum depth
 * and number of semigroups attaining it (Theorem 6.4); mis32, mis33, mis43 =
 * mismatches with Theorem 3.2 (k <= 7), Proposition 3.3 and Theorem 4.3;
 * orb = failures of Corollary 5.4; tkfree = failures of Corollary 5.5(2);
 * t: = t_{g,1}, t_{g,2}, ...; Rtot: = semigroups by depth for the transform R
 * (Remark 5.7), summed over m.
 * At the end: Rkunz_bad (Remark 5.7(4), checked for g <= 20, m <= 8; must be
 * 0); the counts 10 and 9 of Remark 5.7 (m = 5, depth 2, g = 10, 11); the
 * four combinations (neither/only k/only k'/both, as counts) for T_k' and
 * T_k, 3 <= k' < k <= 6, g <= 16 (remark after Proposition 5.6); Rmono_fails
 * (monotonicity in g of the R-depth counts, must be 0).
 * All mismatch counters must be 0.
 */
/* Independent recheck for revision_final (14-12-2026). Gap masks in u64 (F<=63). */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
typedef unsigned long long u64;
#define MG 30
int GM;
static inline int gap(u64 G,int n){return n<64 && ((G>>n)&1);}
static int isSG(u64 G){ /* complement of G closed under + ? */
  int F=63-__builtin_clzll(G|1);
  for(int a=1;a<=F;a++) if(!gap(G,a)) for(int b=a;a+b<=F;b++) if(!gap(G,b)&&gap(G,a+b)) return 0;
  return 1;}
long long n[MG+1], fk[MG+1][8], A3[MG+1], ff2m[MG+1], Eg[MG+1], rootsc[MG+1], t[MG+1][40];
long long mism_thm32[MG+1], mism_prop33[MG+1], mism_thm43[MG+1], orbit_bad[MG+1], tkfree_bad[MG+1];
long long combos[8][8][4]; long long Rdepth[MG+1][MG+3][40]; long long Rtot[MG+1][40]; long long Rkunz_bad;
int maxd[MG+1]; long long maxdc[MG+1];
static int mult(u64 G){int m=1;while(gap(G,m))m++;return m;}
static int gd(u64 G,int*f){int c=0;for(int i=63;i>=1;i--) if(gap(G,i)) f[c++]=i; return c;}
static u64 Tk(u64 G,int m,int x){return (G|(1ULL<<m))&~(1ULL<<x);}
static int kappa(u64 G,int m,int r){int w=r; while(gap(G,w)) w+=m; return (w-r)/m;}
static void visit(u64 G,int g){
  int f[64]; gd(G,f); int F=f[0]; int m=mult(G); n[g]++;
  int ok[8]={0};
  for(int k=1;k<=7&&k<=g;k++){
    int c=isSG(Tk(G,m,f[k-1])); ok[k]=c; if(k>=3&&k<=6&&!c) fk[g][k]++;
    /* Thm 3.2 */
    int th = (2*f[k-1]>F || !gap(G,2*f[k-1])) && 2*f[k-1]!=m; /* 2Fk in S\{m} */
    if(2*f[k-1]<64 && gap(G,2*f[k-1])) th=0;
    for(int j=1;j<=k-2;j++){int d=f[j-1]-f[k-1]; if(!(gap(G,d)||d==m)) th=0;}
    if(th!=c) mism_thm32[g]++;
    /* Prop 3.3 on natural domain */
    if(m<=g-k+1){ int p=1; int A[64]={0}; for(int j=0;j<k-1;j++) A[f[j]]=1;
      if(2*f[k-1]<64 && A[2*f[k-1]]) p=0;
      for(int j=0;j<k-1;j++) if(f[j]-m>0 && A[f[j]-m]){int d=f[j]-f[k-1],q=d/m,r=d%m; if(r==0||kappa(G,m,r)<=q) p=0;}
      if(p!=c) mism_prop33[g]++; }
  }
  if(g>=3){ int F2=f[1],F3=f[2];
    if(2*F3==F2||2*F3==F) A3[g]++;
    if(F-F2==m) ff2m[g]++;
    /* Thm 4.3 */
    int E = (g==3&&m==2&&F==5) || (m==4&&g==4) || (m==6&&g==5);
    int c = !E && 2*F3!=F2 && 2*F3!=F;
    if(c && F-F2==m){int a=F2-F3; if(a>=m) c=0; else {int w=a; while(gap(G,w)) w+=m; if(w<a+2*m) c=0;}}
    if(c!=ok[3]) mism_thm43[g]++;
    if(m>=g-1) rootsc[g]++;
    else if(!ok[3]) Eg[g]++;
    else { int r=0; for(int s=1;s<=g-2;s++) if(!gap(G,s)) r++; t[g][r]++;
      if(r>maxd[g]){maxd[g]=r;maxdc[g]=0;} if(r==maxd[g]) maxdc[g]++;
      /* Cor 5.4 orbit */
      u64 H=G; int mm=m, steps=0, bad=0;
      while(mm<=g-2){int ff[64]; gd(H,ff); u64 H2=Tk(H,mm,ff[2]); if(!isSG(H2)){bad=1;break;} H=H2; steps++; mm=mult(H);}
      u64 O=(1ULL<<F)|(1ULL<<F2); for(int s=1;s<=g-2;s++) O|=1ULL<<s;
      if(bad||steps!=r||H!=O) orbit_bad[g]++; }
  }
  /* Cor 5.5(2): F<2m, k>=2, m<=g-k+1 */
  if(F<2*m) for(int k=2;k<=g;k++) if(m<=g-k+1){
      u64 H=G; int mm=m, bad=0, r=0; for(int s=1;s<=g-k+1;s++) if(!gap(G,s)) r++;
      int steps=0; while(mm<=g-k+1){int ff[64]; gd(H,ff); u64 H2=Tk(H,mm,ff[k-1]); if(!isSG(H2)){bad=1;break;} H=H2; steps++; mm=mult(H);}
      u64 O=0; for(int s=1;s<=g-k+1;s++) O|=1ULL<<s; for(int j=0;j<k-1;j++) O|=1ULL<<f[j];
      if(bad||steps!=r||H!=O) tkfree_bad[g]++; }
  /* independence k'<k in 3..6, g<=16, m<=g-k+1 */
  if(g<=16) for(int k=4;k<=6;k++) if(k<=g && m<=g-k+1) for(int kp=3;kp<k;kp++) combos[kp][k][ok[kp]*2+ok[k]]++;
  /* R depth */
  { u64 H=G; int d=0; int mm=m;
    while(1){ int FF=63-__builtin_clzll(H|1); int x=-1;
      for(int s=FF-1;s>mm;s--) if(!gap(H,s)){ int mg=1; for(int a=mm;a<=s/2;a++) if(!gap(H,a)&&!gap(H,s-a)){mg=0;break;} if(mg){x=s;break;} }
      if(x<0||FF<=0) break;
      /* Kunz check of item (4) once per step */
      if(g<=20 && mm<=8){ int i=x%mm,j=FF%mm; u64 H2=(H|(1ULL<<x))&~(1ULL<<FF);
        for(int r=1;r<mm;r++){int k1=kappa(H,mm,r),k2=kappa(H2,mm,r); int e=k1+(r==i)-(r==j); if(k2!=e||i==j) Rkunz_bad++;} }
      H=(H|(1ULL<<x))&~(1ULL<<FF); d++; if(mult(H)!=mm) {Rkunz_bad+=1000;} }
    /* terminal check O_{g,m} */
    { int q=(g-1)/(mm-1); int r=g-q*(mm-1); if(mm==1){}else{ u64 O=0; for(int s=1;s<=q*mm+r;s++) if(s%mm) O|=1ULL<<s; if(O!=H) Rkunz_bad+=1000000;} }
    Rdepth[g][m][d]++; Rtot[g][d]++; }
}
static void rec(u64 G,int g){
  if(g>0) visit(G,g); if(g==GM) return;
  int F=63-__builtin_clzll(G|1); int m=mult(G);
  for(int x=F+1;x<=F+m;x++){ /* minimal generators > F are in (F, F+m] */
    int mg=1; for(int a=m;a<=x/2;a++) if(!gap(G,a)&&!gap(G,x-a)){mg=0;break;}
    if(mg && x<64) rec(G|(1ULL<<x),g+1); }
}
int main(int c,char**v){GM=atoi(v[1]); rec(0ULL,0);
  for(int g=1;g<=GM;g++){
    printf("g=%d n=%lld",g,n[g]); for(int k=3;k<=6;k++) printf(" f%d=%.4f",k,(double)fk[g][k]/n[g]);
    printf(" A=%lld ff2m=%.4f E=%lld roots=%lld form=%d maxd=%d(%lld) mis32=%lld mis33=%lld mis43=%lld orb=%lld tkfree=%lld\n  t:",A3[g],(double)ff2m[g]/n[g],Eg[g],rootsc[g],(g*g-3*g+8)/2,maxd[g],maxdc[g],mism_thm32[g],mism_prop33[g],mism_thm43[g],orbit_bad[g],tkfree_bad[g]);
    for(int r=1;r<=maxd[g];r++) printf(" %lld",t[g][r]); printf("\n  Rtot:");
    for(int d=0;d<40&&Rtot[g][d];d++) printf(" %lld",Rtot[g][d]); printf("\n");
  }
  printf("Rkunz_bad=%lld\n",Rkunz_bad);
  printf("R m=5 depth2: g10=%lld g11=%lld\n",Rdepth[10][5][2],Rdepth[11][5][2]);
  for(int kp=3;kp<=5;kp++) for(int k=kp+1;k<=6;k++) printf("combo k'=%d k=%d: %lld %lld %lld %lld\n",kp,k,combos[kp][k][0],combos[kp][k][1],combos[kp][k][2],combos[kp][k][3]);
  /* R monotonicity summed over m */
  int bad=0; for(int g=1;g<GM;g++) for(int d=0;d<40;d++) if(Rtot[g][d]>Rtot[g+1][d]) {bad++; printf("Rmono fail g=%d d=%d\n",g,d);} printf("Rmono_fails=%d\n",bad);
}
