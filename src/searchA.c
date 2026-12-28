// Program A: exhaustive search for t-fold blocking sets of size N in PG(2,16) in the projection formulation.
// Input: domain file (per direction candidate excess vectors over the 16 intercepts), from mkdom.py.
// usage: searchA dom.txt t N E
// Directions 0..15: slopes s (lines y = s x + c), 16: vertical (lines x = c). Field GF(16) = F2[x]/(x^4+x+1).
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define ND 17
#define MAXC 4096
static unsigned char mul[16][16];
static int T,N,E,S0,S1;
static int ncand[ND], inB[ND]; static signed char (*vec[ND])[16];
static int linept[ND][16][16]; // points on line c of direction d
static int lineof[ND][256];
static long nodes[ND+1], sols=0;
static int order[ND];
typedef struct { int ng; unsigned char gc[256]; unsigned char vc[256][13]; unsigned int tm[256]; int p[256]; int assigned[ND]; int choice[ND]; int cnt[ND]; int *cand[ND]; } State;
static int *pool; static long poolsz, pooltop;
static inline int feas(int p,int R){ return (p<=S0 && p+R>=S0) || (p<=S1 && p+R>=S1); }
static int need(int d,int k){ return k + (inB[d]? T-1 : T); }
static void dfs(State*s,int depth);
static int D1=-1,D2=-1;
// ---- GAMMA (E = 6 only): every vector is w + e_g with w from the E = 7 list (unit e_g for directions outside B).
// Mod 2 the E = 7 vectors are constant, so the 17 extra lines {c_D = g_D} must cover every affine point an odd number
// of times (then they are concurrent) or an even number of times (then no three are concurrent). ----
static int GAM=0; static signed char *GOF[ND];
// ---- lemma at affine points: the multiset of the 17 excesses through an affine point of B must be one of the
// multisets (types) of local patterns (file TYPES, one count vector over values 0..12 per line). ----
static int NTY=0; static unsigned char TY[256][13]; static unsigned char CNT[256][13]; // CNT[q][v] in state? kept in State
static unsigned int TM[13][18]; // TM[v][n]: bit i set iff type i has at least n entries equal to v
static inline unsigned int tmask(const unsigned char*c){ unsigned int m=0xffffffffu; for(int v=0;v<13;v++) m&=TM[v][c[v]]; return m; }
// ---- mod 2 span test (affine lines over F2): residual (S0 - p) mod 2 must lie in the F2-span of the line
// indicators of the unassigned directions (values of their vectors are integers, so mod 2 any 0/1 combination). ----
typedef struct { unsigned long long w[4]; } BS;
static BS LB[ND][16]; static BS *PAR[ND]; static int MOD2=0;
static inline void bx(BS*a,const BS*b){ for(int i=0;i<4;i++) a->w[i]^=b->w[i]; }
static inline int bz(const BS*a){ return !(a->w[0]|a->w[1]|a->w[2]|a->w[3]); }
typedef struct { BS v[256]; int piv[256]; int n; } Basis;
static inline int lowbit(const BS*a){ for(int i=0;i<4;i++) if(a->w[i]) return i*64+__builtin_ctzll(a->w[i]); return -1; }
static void binsert(Basis*b,BS x){ for(int i=0;i<b->n;i++){ int p=b->piv[i]; if(x.w[p>>6]>>(p&63)&1ULL) bx(&x,&b->v[i]); } int p=lowbit(&x); if(p<0) return;
  for(int i=0;i<b->n;i++) if(b->v[i].w[p>>6]>>(p&63)&1ULL) bx(&b->v[i],&x); b->v[b->n]=x; b->piv[b->n]=p; b->n++; }
static int bin(const Basis*b,BS x){ for(int i=0;i<b->n;i++){ int p=b->piv[i]; if(x.w[p>>6]>>(p&63)&1ULL) bx(&x,&b->v[i]); } return bz(&x); }
static void solve_node(State*s,int depth){
  // fixpoint filtering
  int mx[ND][16]; int R[256];
  for(int round=0;round<4;round++){
    int changed=0;
    for(int d=0;d<ND;d++) if(!s->assigned[d]){ for(int c=0;c<16;c++){int m=0; for(int i=0;i<s->cnt[d];i++){int v=vec[d][s->cand[d][i]][c]; if(v>m)m=v;} mx[d][c]=m;} }
    for(int q=0;q<256;q++){ int r=0; for(int d=0;d<ND;d++) if(!s->assigned[d]) r+=mx[d][lineof[d][q]]; R[q]=r; if(!feas(s->p[q],r)) return;
      if(NTY && !(s->p[q]<=S0 && s->p[q]+r>=S0) && !s->tm[q]) return; }
    // lines of assigned directions
    for(int d=0;d<ND;d++) if(s->assigned[d]){ for(int c=0;c<16;c++){ int k=vec[d][s->choice[d]][c], nd=need(d,k), fi=0, po=0;
        for(int j=0;j<16;j++){int q=linept[d][c][j]; int p=s->p[q]; int cout=(p<=S0 && p+R[q]>=S0), cin=(p<=S1 && p+R[q]>=S1) && (!NTY || s->tm[q]); if(!cout) fi++; if(cin) po++;}
        if(fi>nd || po<nd) return; } }
    if(MOD2){
      BS r; memset(&r,0,sizeof r); for(int q=0;q<256;q++) if((S0-s->p[q])&1) r.w[q>>6]|=1ULL<<(q&63);
      static Basis ball; ball.n=0; for(int d=0;d<ND;d++) if(!s->assigned[d]) for(int c=0;c<16;c++) binsert(&ball,LB[d][c]);
      if(!bin(&ball,r)) return;
      for(int d=0;d<ND;d++) if(!s->assigned[d]){
        static Basis bo; bo.n=0; for(int e2=0;e2<ND;e2++) if(!s->assigned[e2] && e2!=d) for(int c=0;c<16;c++) binsert(&bo,LB[e2][c]);
        int w=0; for(int i=0;i<s->cnt[d];i++){ int id=s->cand[d][i]; BS x=r; bx(&x,&PAR[d][id]); if(bin(&bo,x)) s->cand[d][w++]=id; }
        if(w!=s->cnt[d]){changed=1; s->cnt[d]=w;} if(w==0) return; }
    }
    if(GAM){ int conc=0, hyp=1; for(int q=0;q<256;q++){ if(s->gc[q]==s->ng) conc=1; if(s->gc[q]>2) hyp=0; }
      if(!conc && !hyp) return;
      for(int d=0;d<ND;d++) if(!s->assigned[d]){ unsigned char gok[16];
        for(int c=0;c<16;c++){ int c1=0,h1=1; for(int j=0;j<16;j++){ int q=linept[d][c][j]; if(s->gc[q]==s->ng) c1=1; if(s->gc[q]>=2) h1=0; } gok[c]=(conc&&c1)||(hyp&&h1); }
        int w=0; for(int i=0;i<s->cnt[d];i++){ int id=s->cand[d][i]; if(gok[(int)GOF[d][id]]) s->cand[d][w++]=id; }
        if(w!=s->cnt[d]){changed=1; s->cnt[d]=w;} if(w==0) return; } }
    for(int d=0;d<ND;d++) if(!s->assigned[d]){
      unsigned char ok[16][13];
      for(int c=0;c<16;c++) for(int k=0;k<=12;k++){ int nd=need(d,k), fi=0, po=0, good=1;
        for(int j=0;j<16;j++){int q=linept[d][c][j]; int p=s->p[q]+k, r=R[q]-mx[d][c]; int cout=(p<=S0 && p+r>=S0), cin=(p<=S1 && p+r>=S1) && (!NTY || (s->tm[q] & TM[k][s->vc[q][k]+1])); if(!cout && !cin){good=0;break;} if(!cout) fi++; if(cin) po++;}
        ok[c][k]= good && fi<=nd && po>=nd; }
      int w=0; for(int i=0;i<s->cnt[d];i++){ int id=s->cand[d][i]; int g=1; for(int c=0;c<16;c++) if(!ok[c][(int)vec[d][id][c]]){g=0;break;} if(g) s->cand[d][w++]=id; }
      if(w!=s->cnt[d]){changed=1; s->cnt[d]=w;} if(w==0) return; }
    if(!changed) break;
  }
  // choose direction
  int best=-1;
  if(!s->assigned[D1]) best=D1; else if(D2>=0 && !s->assigned[D2]) best=D2;
  else { int bc=1<<30; for(int d=0;d<ND;d++) if(!s->assigned[d] && s->cnt[d]<bc){bc=s->cnt[d];best=d;} }
  if(best<0){ // all assigned
    for(int q=0;q<256;q++) if(s->p[q]!=S0 && s->p[q]!=S1) return;
    sols++; printf("SOLUTION");
    for(int d=0;d<ND;d++){ printf(" |%d:",d); for(int c=0;c<16;c++) printf("%d",vec[d][s->choice[d]][c]); }
    printf("\nBPOINTS"); for(int q=0;q<256;q++) if(s->p[q]==S1) printf(" %d,%d",q>>4,q&15); printf("\n"); fflush(stdout); return; }
  dfs(s,depth); (void)best;
  // dfs handles choice of best: pass via global
}
static int pick(State*s){ if(!s->assigned[D1]) return D1; if(D2>=0&&!s->assigned[D2]) return D2; int best=-1,bc=1<<30; for(int d=0;d<ND;d++) if(!s->assigned[d] && s->cnt[d]<bc){bc=s->cnt[d];best=d;} return best; }
static void dfs(State*s,int depth){
  int d=pick(s);
  for(int i=0;i<s->cnt[d];i++){
    int id=s->cand[d][i];
    State ns; memcpy(ns.p,s->p,sizeof ns.p); memcpy(ns.assigned,s->assigned,sizeof ns.assigned); memcpy(ns.choice,s->choice,sizeof ns.choice);
    long save=pooltop;
    for(int e=0;e<ND;e++){ ns.cnt[e]=s->cnt[e]; if(!ns.assigned[e] && e!=d){ ns.cand[e]=pool+pooltop; pooltop+=ns.cnt[e]; if(pooltop>poolsz){fprintf(stderr,"pool\n");exit(1);} memcpy(ns.cand[e],s->cand[e],sizeof(int)*ns.cnt[e]); } }
    ns.assigned[d]=1; ns.choice[d]=id;
    memcpy(ns.vc,s->vc,sizeof ns.vc); memcpy(ns.gc,s->gc,sizeof ns.gc); ns.ng=s->ng;
    if(GAM){ int c=GOF[d][id]; for(int j=0;j<16;j++) ns.gc[linept[d][c][j]]++; ns.ng++; } memcpy(ns.tm,s->tm,sizeof ns.tm);
    for(int c=0;c<16;c++){ int k=vec[d][id][c]; for(int j=0;j<16;j++){ int q=linept[d][c][j]; ns.p[q]+=k; ns.vc[q][k]++; ns.tm[q]&=TM[k][ns.vc[q][k]]; } }
    nodes[depth+1]++;
    solve_node(&ns,depth+1);
    pooltop=save;
    if(getenv("PROGRESS") && depth<=atoi(getenv("PROGRESS"))){ fprintf(stderr,"progress depth %d: %d/%d done (dir %d), nodes so far",depth,i+1,s->cnt[d],d); for(int z=0;z<=ND;z++) fprintf(stderr," %ld",nodes[z]); fprintf(stderr,"\n"); }
  }
}
int main(int argc,char**argv){
  if(argc<5){fprintf(stderr,"usage: searchA dom t N E\n");return 1;}
  T=atoi(argv[2]); N=atoi(argv[3]); E=atoi(argv[4]); S0=N-17*T; S1=S0+16;
  for(int a=0;a<16;a++) for(int b=0;b<16;b++){ int r=0,x=a,y=b; while(y){ if(y&1) r^=x; y>>=1; x<<=1; if(x&16) x^=0x13; } mul[a][b]=r; }
  for(int d=0;d<ND;d++){ int cnt[16]={0}; for(int x=0;x<16;x++) for(int y=0;y<16;y++){ int c = d<16 ? (y ^ mul[d][x]) : x; int q=x*16+y; lineof[d][q]=c; linept[d][c][cnt[c]++]=q; } }
  FILE*f=fopen(argv[1],"r"); if(!f){perror("dom");return 1;}
  for(int d=0;d<ND;d++){ int dd,k,b; if(fscanf(f," DIR %d %d %d",&dd,&k,&b)!=3||dd!=d){fprintf(stderr,"bad dom\n");return 1;} ncand[d]=k; inB[d]=b; vec[d]=malloc(16*(size_t)k);
    for(int i=0;i<k;i++) for(int c=0;c<16;c++){int v; if(fscanf(f,"%d",&v)!=1){fprintf(stderr,"bad vec\n");return 1;} if(v<0||v>E){fprintf(stderr,"entry out of range\n");return 1;} vec[d][i][c]=v;}
    int need0 = inB[d]? (S1-E) : (S0-E); for(int i=0;i<k;i++){int s=0; for(int c=0;c<16;c++) s+=vec[d][i][c]; if(s!=need0){fprintf(stderr,"dir %d vector %d sum %d != %d\n",d,i,s,need0);return 1;}} }
  fclose(f);
  // normalisation: D1 = first direction in B, D2 = second direction in B
  for(int d=0;d<ND;d++) if(inB[d]){ if(D1<0) D1=d; else if(D2<0) D2=d; }
  // D1: keep lexicographically smallest representatives under c -> lam c + b; D2: under c -> c + b. Check closure.
  // NORM: "full" (default; D1 under c -> l c + b, D2 under c -> c + b), "hom" (D1 under c -> l c only), "none"
  const char*norm=getenv("NORM"); if(!norm) norm="full"; fprintf(stderr,"NORM=%s\n",norm);
  int nbmax = strcmp(norm,"hom")==0 ? 1 : 16;
  for(int pass=0;pass<2;pass++){ int d= pass==0?D1:D2; if(d<0) continue; int w=0; int nl = pass==0?15:1;
    if(strcmp(norm,"none")==0) break; if(strcmp(norm,"hom")==0 && pass==1) break;
    int *keep=malloc(sizeof(int)*ncand[d]);
    for(int i=0;i<ncand[d];i++){ int isrep=1;
      for(int lam=1;lam<=nl && isrep;lam++) for(int b=0;b<nbmax && isrep;b++){ signed char im[16]; for(int c=0;c<16;c++) im[mul[lam][c]^b]=vec[d][i][c];
        int j; for(j=0;j<ncand[d];j++) if(!memcmp(im,vec[d][j],16)) break; if(j==ncand[d]){fprintf(stderr,"dir %d not closed\n",d);return 1;}
        if(memcmp(im,vec[d][i],16)<0) isrep=0; }
      if(isrep) keep[w++]=i; }
    fprintf(stderr,"normalise dir %d: %d -> %d\n",d,ncand[d],w);
    signed char (*nv)[16]=malloc(16*(size_t)w); for(int i=0;i<w;i++) memcpy(nv[i],vec[d][keep[i]],16); vec[d]=nv; ncand[d]=w; free(keep); }
  MOD2 = getenv("MOD2")? atoi(getenv("MOD2")) : 0;
  if(getenv("TYPES")){ FILE*tf=fopen(getenv("TYPES"),"r"); int x; NTY=0; while(fscanf(tf,"%d",&x)==1){ TY[NTY][0]=x; for(int v=1;v<13;v++){ if(fscanf(tf,"%d",&x)!=1) return 1; TY[NTY][v]=x; } int sm=0; for(int v=0;v<13;v++) sm+=TY[NTY][v]; if(sm!=17){fprintf(stderr,"bad type\n");return 1;} NTY++; if(NTY>32){fprintf(stderr,"too many types\n");return 1;} } fclose(tf);
    for(int v=0;v<13;v++) for(int n=0;n<18;n++){ unsigned int m=0; for(int i=0;i<NTY;i++) if(TY[i][v]>=n) m|=1u<<i; TM[v][n]=m; } }
  fprintf(stderr,"TYPES=%d\n",NTY);
  if(getenv("GAMMA")){ // file with the E = 7 list (17 numbers per line, last = 7)
    FILE*gf=fopen(getenv("GAMMA"),"r"); static signed char W7[4096][16]; int n7=0, x;
    while(fscanf(gf,"%d",&x)==1){ W7[n7][0]=x; for(int c=1;c<17;c++){ if(fscanf(gf,"%d",&x)!=1) return 1; if(c<16) W7[n7][c]=x; } n7++; } fclose(gf);
    if(E!=6){fprintf(stderr,"GAMMA needs E=6\n");return 1;}
    for(int d=0;d<ND;d++){ GOF[d]=malloc(ncand[d]); for(int i=0;i<ncand[d];i++){ int found=-1, nf=0;
        for(int c=0;c<16;c++){ if(vec[d][i][c]==0) continue; signed char w[16]; memcpy(w,vec[d][i],16); w[c]--;
          if(!inB[d]){ int z=1; for(int k=0;k<16;k++) if(w[k]) z=0; if(z){found=c;nf++;} }
          else for(int k=0;k<n7;k++) if(!memcmp(w,W7[k],16)){found=c;nf++;break;} }
        if(nf!=1){fprintf(stderr,"dir %d vector %d: %d decompositions\n",d,i,nf);return 1;} GOF[d][i]=found; } }
    GAM=1; fprintf(stderr,"GAMMA on (%d E7 vectors)\n",n7); }
  for(int d=0;d<ND;d++){ for(int c=0;c<16;c++){ memset(&LB[d][c],0,sizeof(BS)); for(int j=0;j<16;j++){int q=linept[d][c][j]; LB[d][c].w[q>>6]|=1ULL<<(q&63);} }
    PAR[d]=malloc(sizeof(BS)*ncand[d]); for(int i=0;i<ncand[d];i++){ memset(&PAR[d][i],0,sizeof(BS)); for(int c=0;c<16;c++) if(vec[d][i][c]&1) bx(&PAR[d][i],&LB[d][c]); } }
  fprintf(stderr,"MOD2=%d\n",MOD2);
  poolsz=40000000; pool=malloc(sizeof(int)*poolsz); pooltop=0;
  static State s; memset(&s,0,sizeof s); for(int q=0;q<256;q++) s.tm[q]=0xffffffffu;
  for(int d=0;d<ND;d++){ s.cand[d]=pool+pooltop; pooltop+=ncand[d]; s.cnt[d]=ncand[d]; for(int i=0;i<ncand[d];i++) s.cand[d][i]=i; }
  nodes[0]=1; solve_node(&s,0);
  printf("nodes per depth:"); for(int i=0;i<=ND;i++) printf(" %ld",nodes[i]); printf("\nsolutions %ld\n",sols); return 0; }
