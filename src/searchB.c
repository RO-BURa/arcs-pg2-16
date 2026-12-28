// Program B (independent of program A): plain static-order depth-first search, same input format.
// usage: [NORM=full|hom|none] [PART=i/n] searchB dom.txt t N E
// Order: directions in B by decreasing index, then directions outside B by decreasing index.
// Normalisation: first direction in this order keeps lexicographically LARGEST vectors in each orbit of c -> l*c + b,
// second keeps lexicographically largest under c -> c + b (translations along the first direction).
// Pruning: every affine point must still be able to end at S0 or S1 with the remaining capacity
// (sum over remaining directions of the largest entry at that point among that direction's vectors);
// for every fixed direction, each of its lines must still be able to contain exactly e + t - 1 (direction in B)
// or e + t (direction not in B) affine points ending at S1.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
static int gm(int a,int b){ int r=0; for(int i=0;i<4;i++) if(b>>i&1) r^=a<<i; for(int i=7;i>=4;i--) if(r>>i&1) r^=0x13<<(i-4); return r; }
static int T,N,E,S0,S1; static int K[17], IB[17]; static unsigned char *V[17];
static int ord[17], nord; static int ptline[17][256]; static int linepts[17][16][16];
static int cap[18][256]; // cap[i][q]: capacity from directions ord[i..16] (cap[17] = 0)
static int P[256]; static int ch[17]; static long nodes[18], sols; static int IPART=0, NPART=1; // PART=i/n: first-level candidates k with k mod n = i
static int needc(int d,int e){ return e + (IB[d]? T-1 : T); }
static int check(int depth){ // depth = number of fixed directions
  for(int q=0;q<256;q++){ int p=P[q], r=cap[depth][q]; if(!((p<=S0&&p+r>=S0)||(p<=S1&&p+r>=S1))) return 0; }
  for(int i=0;i<depth;i++){ int d=ord[i]; for(int c=0;c<16;c++){ int nd=needc(d,V[d][16*ch[i]+c]); int lo=0,hi=0;
      for(int j=0;j<16;j++){ int q=linepts[d][c][j]; int p=P[q], r=cap[depth][q]; if(p>S0) lo++; if(p<=S1 && p+r>=S1) hi++; }
      if(lo>nd||hi<nd) return 0; } }
  return 1; }
static void go(int depth){
  if(depth==nord){ for(int q=0;q<256;q++) if(P[q]!=S0&&P[q]!=S1) return; sols++;
    printf("SOLUTION"); for(int i=0;i<nord;i++){ printf(" |%d:",ord[i]); for(int c=0;c<16;c++) printf("%d",V[ord[i]][16*ch[i]+c]); } printf("\n"); return; }
  int d=ord[depth];
  for(int k=0;k<K[d];k++){ unsigned char*v=V[d]+16*k;
    if(depth==0 && NPART>1 && k%NPART!=IPART) continue;
    for(int q=0;q<256;q++) P[q]+=v[ptline[d][q]];
    ch[depth]=k; nodes[depth+1]++;
    if(check(depth+1)) go(depth+1);
    for(int q=0;q<256;q++) P[q]-=v[ptline[d][q]]; }
}
static void reduce(int d,int lammax,int bmax){ // keep lexicographically largest in orbit
  unsigned char *nv=malloc(16*(size_t)K[d]); int w=0;
  for(int k=0;k<K[d];k++){ unsigned char*v=V[d]+16*k; int keep=1;
    for(int l=1;l<=lammax;l++) for(int b=0;b<bmax;b++){ unsigned char im[16]; for(int c=0;c<16;c++) im[gm(l,c)^b]=v[c];
      int f=0; for(int j=0;j<K[d];j++) if(!memcmp(V[d]+16*j,im,16)){f=1;break;} if(!f){fprintf(stderr,"direction %d not closed under group\n",d); exit(2);}
      if(memcmp(im,v,16)>0) keep=0; }
    if(keep) memcpy(nv+16*(w++),v,16); }
  fprintf(stderr,"direction %d reduced %d -> %d\n",d,K[d],w); V[d]=nv; K[d]=w; }
int main(int argc,char**argv){
  if(argc<5) return 1; T=atoi(argv[2]); N=atoi(argv[3]); E=atoi(argv[4]); S0=N-17*T; S1=S0+16;
  for(int d=0;d<17;d++){ int fill[16]={0}; for(int x=0;x<16;x++) for(int y=0;y<16;y++){ int c=(d==16)?x:(y^gm(d,x)); ptline[d][16*x+y]=c; linepts[d][c][fill[c]++]=16*x+y; } }
  FILE*f=fopen(argv[1],"r"); char tag[8];
  for(int d=0;d<17;d++){ int dd; if(fscanf(f,"%7s %d %d %d",tag,&dd,&K[d],&IB[d])!=4||strcmp(tag,"DIR")||dd!=d){fprintf(stderr,"format\n");return 1;}
    V[d]=malloc(16*(size_t)K[d]); for(int k=0;k<16*K[d];k++){int x; if(fscanf(f,"%d",&x)!=1) return 1; if(x<0||x>E){fprintf(stderr,"range\n");return 1;} V[d][k]=x;}
    for(int k=0;k<K[d];k++){ int s=0; for(int c=0;c<16;c++) s+=V[d][16*k+c]; if(s!=(IB[d]?S1-E:S0-E)){fprintf(stderr,"sum\n");return 1;} } }
  fclose(f);
  nord=0; for(int d=16;d>=0;d--) if(IB[d]) ord[nord++]=d; for(int d=16;d>=0;d--) if(!IB[d]) ord[nord++]=d;
  { const char*nm=getenv("NORM"); if(!nm) nm="full"; fprintf(stderr,"NORM=%s\n",nm);   // full | hom | none
    if(!strcmp(nm,"full")){ reduce(ord[0],15,16); if(IB[ord[1]]) reduce(ord[1],1,16); } else if(!strcmp(nm,"hom")) reduce(ord[0],15,1); }
  for(int q=0;q<256;q++) cap[nord][q]=0;
  for(int i=nord-1;i>=0;i--){ int d=ord[i]; int mx[16]={0}; for(int k=0;k<K[d];k++) for(int c=0;c<16;c++) if(V[d][16*k+c]>mx[c]) mx[c]=V[d][16*k+c];
    for(int q=0;q<256;q++) cap[i][q]=cap[i+1][q]+mx[ptline[d][q]]; }
  if(getenv("PART")){ if(sscanf(getenv("PART"),"%d/%d",&IPART,&NPART)!=2||NPART<1||IPART<0||IPART>=NPART){fprintf(stderr,"bad PART\n");return 1;} fprintf(stderr,"PART %d/%d\n",IPART,NPART); }
  memset(P,0,sizeof P); nodes[0]=1; if(check(0)) go(0);
  printf("nodes per depth:"); for(int i=0;i<=nord;i++) printf(" %ld",nodes[i]); printf("\nsolutions %ld\n",sols); return 0; }
