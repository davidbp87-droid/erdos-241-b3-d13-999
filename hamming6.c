/* Exact Hamming r-neighbourhood search for B3 sets, diameter <= Dmax.
   Enumerates, for each fixed subset F of seed S with |F|=13-r, F subset [0,Dmax],
   all completions by r values in [0,Dmax]\S such that F+completion is B3.
   A set A subset [0,Dmax] with |A cap S|>=13-r is found (for F subset A cap S,
   |F|=13-r; if |A cap S|>13-r it may be found several times).
   Candidate filtering uses incremental pair-compatibility (see README for proof):
   given v,w both compatible with A, A+{v,w} B3 iff conditions (I)(II)(III) hold.
   Build -DVALIDATE to assert pair_compat == full check on every filtering check.
   Usage:
     hamming6 seedcsv r Dmax worker nworkers checkpointfile [maxF] [timelimit_sec]
   F subsets are enumerated in lexicographic index order (combinations of 13 choose 13-r),
   assigned to worker by (F_index % nworkers == worker). Only F with max<=Dmax are
   effective; others are counted skipped. Checkpoint: append "DONE_F <idx> <nodes> <pairchecks> <solutions>"
   after each effective F; on startup, indices in checkpoint are skipped (resume).
   Solutions printed to stdout as SOLUTION ... and also appended to checkpoint file.
   Exit 0 if all assigned F done; 3 if time limit hit (checkpoint allows resume);
   4 if solution found and STOP_ON_SOLUTION env set (default: continue? see below).
   By default stops at first solution (witness suffices) unless env CONTINUE=1.
*/
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define OFF 2304  /* arrays sized 8192, Dmax<=1109: value+OFF for value in [-2218,3327] */
static int seed[13], Dmax, R;
static int inseed[8192];
static int cur[13], ncur;
static unsigned char freq[8192];          /* triple sums of cur, index=sum */
static unsigned char pairfreq[8192];      /* pair sums, index=sum+OFF */
static unsigned char diffc[8192];         /* differences a-a', index=d+OFF */
static unsigned char inA[8192];           /* index=v+OFF */
static int Plist[128], nP;                /* pair sums of cur */
static unsigned long long Tbits[52], Pbits[35]; /* maintained only at depth<=2 */
static unsigned long long D1bits[3][35], D2bits[3][18], D3bits[3][52];
/* D1={t-a} cap [0,2218] bit x; D2={p-p'} cap [-1109,1109] bit x+1110;
   D3={p-a} cap [-1109,2218] bit x+1110. Computed per node at depth<=2. Dmax<=1109. */
static long long nodes=0, pairchecks=0, solutions=0, fullchecks=0;
static long long depthnodes[16]={0};
static int stop_flag=0;
static double deadline=0;
static FILE *ckpt=NULL;
static double nowsec(void){struct timespec ts;clock_gettime(CLOCK_MONOTONIC,&ts);return ts.tv_sec+1e-9*ts.tv_nsec;}

static int full_check(int w){ /* w compatible with cur? */
  fullchecks++;
  if(pairfreq[2*w+OFF]) return 0;
  if(freq[3*w]) return 0;
  for(int i=0;i<ncur;i++){ if(pairfreq[w+cur[i]+OFF]) return 0; if(freq[2*w+cur[i]]) return 0; }
  for(int i=0;i<nP;i++) if(freq[w+Plist[i]]) return 0;
  return 1;
}
static void add_elem(int v,int bits){
  for(int i=0;i<nP;i++) freq[v+Plist[i]]++;
  for(int i=0;i<ncur;i++) freq[2*v+cur[i]]++;
  freq[3*v]++;
  for(int i=0;i<ncur;i++){ pairfreq[v+cur[i]+OFF]++; Plist[nP++]=v+cur[i]; }
  pairfreq[2*v+OFF]++; Plist[nP++]=2*v;
  for(int i=0;i<ncur;i++){ diffc[v-cur[i]+OFF]++; diffc[cur[i]-v+OFF]++; }
  diffc[OFF]++;
  if(bits){
    for(int i=0;i<nP-(ncur+1);i++){int t=v+Plist[i]; Tbits[t>>6]|=1ULL<<(t&63);}
    for(int i=0;i<ncur;i++){int t=2*v+cur[i]; Tbits[t>>6]|=1ULL<<(t&63);
      int p=v+cur[i]; Pbits[p>>6]|=1ULL<<(p&63);}
    Tbits[(3*v)>>6]|=1ULL<<((3*v)&63);
    Pbits[(2*v)>>6]|=1ULL<<((2*v)&63);
  }
  inA[v+OFF]=1; cur[ncur++]=v;
}
static void remove_elem(int v,int bits){
  ncur--; inA[v+OFF]=0; diffc[OFF]--;
  for(int i=0;i<ncur;i++){ diffc[v-cur[i]+OFF]--; diffc[cur[i]-v+OFF]--; }
  nP--; pairfreq[2*v+OFF]--;
  for(int i=ncur-1;i>=0;i--){ nP--; pairfreq[v+cur[i]+OFF]--; }
  freq[3*v]--;
  for(int i=0;i<ncur;i++) freq[2*v+cur[i]]--;
  for(int i=0;i<nP;i++) freq[v+Plist[i]]--;
  if(bits){
    for(int i=0;i<nP;i++){int t=v+Plist[i]; Tbits[t>>6]&=~(1ULL<<(t&63));}
    for(int i=0;i<ncur;i++){int t=2*v+cur[i]; Tbits[t>>6]&=~(1ULL<<(t&63));
      int p=v+cur[i]; Pbits[p>>6]&=~(1ULL<<(p&63));}
    Tbits[(3*v)>>6]&=~(1ULL<<((3*v)&63));
    Pbits[(2*v)>>6]&=~(1ULL<<((2*v)&63));
  }
}
/* v,w both compatible with cur (A), v!=w, neither in A. Return A+{v,w} B3. */
static inline int pair_compat(int v,int w){
  pairchecks++;
  if(diffc[w-v+OFF]) return 0;                    /* II diff */
  if(pairfreq[v+w+OFF]) return 0;                 /* II */
  if(inA[2*w-v+OFF]) return 0;                    /* II */
  if(inA[2*v-w+OFF]) return 0;                    /* II */
  if(pairfreq[3*v-w+OFF]) return 0;               /* C5 */
  if(pairfreq[3*w-v+OFF]) return 0;               /* C6 */
  if(inA[3*v-2*w+OFF]) return 0;                  /* C7 */
  if(inA[3*w-2*v+OFF]) return 0;                  /* C8 */
  if(freq[2*v+w]) return 0;                       /* I */
  if(freq[v+2*w]) return 0;                       /* I */
  int vw=v+w;
  for(int i=0;i<ncur;i++) if(freq[vw+cur[i]]) return 0;   /* I */
  int d=v-w;
  for(int i=0;i<nP;i++) if(pairfreq[Plist[i]+d+OFF]) return 0; /* C1 */
  for(int i=0;i<ncur;i++){
    int a=cur[i];
    if(pairfreq[2*v-w+a+OFF]) return 0;           /* C3 */
    if(pairfreq[2*w-v+a+OFF]) return 0;           /* C2 */
    if(inA[2*d+a+OFF]) return 0;                  /* C4 */
  }
  return 1;
}

/* dest |= src << shift  (shift may be negative), dest/src are bit arrays */
static inline void shift_or(unsigned long long *dest,int ndest,
                            const unsigned long long *src,int nsrc,int shift){
  int ws=shift>>6;
  int bs=shift-(ws<<6);
  int lo=-ws; if(lo<0)lo=0;
  int hi=ndest-ws; if(hi>nsrc)hi=nsrc;
  if(bs==0){
    for(int si=lo;si<hi;si++) dest[si+ws]|=src[si];
  }else{
    for(int si=lo;si<hi;si++){
      unsigned long long val=src[si];
      dest[si+ws]|=val<<bs;
      if(si+ws+1<ndest) dest[si+ws+1]|=val>>(64-bs);
    }
    /* source word just below lo may spill into dest[0] */
    int si=lo-1;
    if(si>=0&&si<nsrc&&si+ws+1>=0&&si+ws+1<ndest) dest[si+ws+1]|=src[si]>>(64-bs);
  }
}
static void compute_derived(int depth){
  memset(D1bits[depth],0,sizeof D1bits[depth]);
  memset(D2bits[depth],0,sizeof D2bits[depth]);
  memset(D3bits[depth],0,sizeof D3bits[depth]);
  for(int i=0;i<ncur;i++){
    shift_or(D1bits[depth],35,Tbits,52,-cur[i]);       /* t-a in [0,2218] */
    shift_or(D3bits[depth],52,Pbits,35,1110-cur[i]);   /* p-a, bit +1110 */
  }
  for(int i=0;i<nP;i++)
    shift_or(D2bits[depth],18,Pbits,35,1110-Plist[i]); /* p'-p<=0 only (v<w), bit +1110 */
}
static inline int bit_test(const unsigned long long *b,int x){ return (b[x>>6]>>(x&63))&1ULL; }
/* pair_compat using derived sets of cur at given depth (<=2): loops -> lookups.
   (I)  v+w in D1 ; (C1) v-w in D2 ; (C2) 2w-v in D3 ; (C3) 2v-w in D3 ;
   (C4) 2(v-w) in Diff.  Other conditions as in pair_compat. */
static inline int pair_compat_derived(int depth,int v,int w){
  pairchecks++;
  if(bit_test(D1bits[depth],v+w)) return 0;       /* I */
  int d=v-w;
  if(bit_test(D2bits[depth],d+1110)) return 0;    /* C1, d<0 */
  if(diffc[w-v+OFF]) return 0;
  if(diffc[2*d+OFF]) return 0;                    /* C4 */
  if(pairfreq[v+w+OFF]) return 0;
  if(freq[2*v+w]) return 0;
  if(freq[v+2*w]) return 0;
  if(bit_test(D3bits[depth],2*w-v+1110)) return 0;/* C2 */
  if(bit_test(D3bits[depth],2*v-w+1110)) return 0;/* C3 */
  if(inA[2*w-v+OFF]) return 0;
  if(inA[2*v-w+OFF]) return 0;
  if(pairfreq[3*v-w+OFF]) return 0;
  if(pairfreq[3*w-v+OFF]) return 0;
  if(inA[3*v-2*w+OFF]) return 0;
  if(inA[3*w-2*v+OFF]) return 0;
  return 1;
}
static void rec(int depth,int *cand,int ncand){
  if(stop_flag) return;
  nodes++; depthnodes[depth]++;
  if(depth==R){
    solutions++;
    int A[13]; memcpy(A,cur,13*sizeof(int));
    for(int i=0;i<13;i++)for(int j=i+1;j<13;j++)if(A[j]<A[i]){int t=A[i];A[i]=A[j];A[j]=t;}
    printf("SOLUTION diameter=%d set=",A[12]-A[0]);
    for(int i=0;i<13;i++)printf("%d%s",A[i],i<12?",":"\n");
    fflush(stdout);
    if(ckpt){fprintf(ckpt,"SOLUTION diameter=%d set=",A[12]-A[0]);
      for(int i=0;i<13;i++)fprintf(ckpt,"%d%s",A[i],i<12?",":"\n"); fflush(ckpt);}
    if(!getenv("CONTINUE")) stop_flag=1;
    return;
  }
  int rem=R-depth;
  if(ncand<rem) return;
  if(rem==1){ /* every candidate completes */
    for(int i=0;i<ncand;i++){ add_elem(cand[i],0); rec(depth+1,cand,0); remove_elem(cand[i],0); if(stop_flag)return; }
    return;
  }
  int use_derived=(depth<=2&&ncand>=16); if(use_derived) compute_derived(depth);
  for(int i=0;i+rem-1<ncand;i++){
    int v=cand[i];
    int next[1200]; int nn=0;
    for(int j=i+1;j<ncand;j++){
      int w=cand[j];
      int ok=use_derived?pair_compat_derived(depth,v,w):pair_compat(v,w);
#ifdef VALIDATE
      add_elem(v,0); int fok=full_check(w); remove_elem(v,0);
      if(ok!=fok){fprintf(stderr,"VALIDATE MISMATCH v=%d w=%d pair=%d full=%d ncur=%d cur=",v,w,ok,fok,ncur);
        for(int k=0;k<ncur;k++)fprintf(stderr,"%d,",cur[k]); fprintf(stderr,"\n"); exit(9);}
#endif
      if(ok) next[nn++]=w;
    }
    if(nn>=rem-1){ int bits=(depth<2); add_elem(v,bits); rec(depth+1,next,nn); remove_elem(v,bits); }
    if(stop_flag) return;
    if(deadline && (nodes&0x3FFFF)==0 && nowsec()>deadline){ stop_flag=2; return; }
  }
}
int main(int argc,char**argv){
  if(argc<7){fprintf(stderr,"usage: hamming6 seedcsv r Dmax worker nworkers checkpoint [maxF] [timelimit]\n");return 2;}
  char *s=strdup(argv[1]),*tok=strtok(s,","); int ns=0;
  while(tok){seed[ns++]=atoi(tok);tok=strtok(NULL,",");}
  if(ns!=13){fprintf(stderr,"seed must have 13\n");return 2;}
  R=atoi(argv[2]); Dmax=atoi(argv[3]); if(Dmax>1109){fprintf(stderr,"Dmax>1109 unsupported\n");return 2;}
  int worker=atoi(argv[4]), nworkers=atoi(argv[5]);
  const char *ckptpath=argv[6];
  long long maxF=argc>7?atoll(argv[7]):(1LL<<60);
  double timelimit=argc>8?atof(argv[8]):0;
  double t0=nowsec(); if(timelimit>0) deadline=t0+timelimit;
  for(int i=0;i<13;i++) inseed[seed[i]+OFF]=1;
  /* load checkpoint done indices */
  static unsigned char done[100000];
  FILE *f=fopen(ckptpath,"r");
  if(f){ char line[512]; while(fgets(line,sizeof line,f)){ long long idx; if(sscanf(line,"DONE_F %lld",&idx)==1 && idx<100000) done[idx]=1; } fclose(f); }
  ckpt=fopen(ckptpath,"a"); if(!ckpt){perror("checkpoint");return 2;}
  int K=13-R;
  /* iterate combinations of K indices from 13, lexicographic */
  int idx[13]; for(int i=0;i<K;i++) idx[i]=i;
  long long Findex=0, effective=0, skipped_big=0, assigned=0, processed=0, resumed_skip=0;
  long long nodes_start=nodes;
  while(1){
    if(Findex>=maxF) break;
    int mine=(Findex%nworkers==worker);
    if(mine){
      assigned++;
      int F[13]; for(int i=0;i<K;i++)F[i]=seed[idx[i]];
      if(F[K-1]>Dmax){ skipped_big++; }
      else if(done[Findex]){ resumed_skip++; effective++; }
      else{
        effective++;
        /* reset structures */
        memset(freq,0,sizeof freq); memset(pairfreq,0,sizeof pairfreq);
        memset(diffc,0,sizeof diffc); memset(inA,0,sizeof inA); memset(Tbits,0,sizeof Tbits); memset(Pbits,0,sizeof Pbits);
        ncur=0; nP=0;
        int ok=1;
        for(int i=0;i<K;i++){ if(!full_check(F[i])){ok=0;break;} add_elem(F[i],1); }
        long long n0=nodes,p0=pairchecks,s0=solutions;
        if(ok){
          int cand[1200],nc=0;
          for(int v=0;v<=Dmax;v++) if(!inseed[v+OFF] && full_check(v)) cand[nc++]=v;
          rec(0,cand,nc);
        }
        processed++;
        if(stop_flag==2){ /* time limit inside F: do NOT checkpoint this F */
          printf("TIMEOUT inside Findex=%lld F=",Findex);
          for(int i=0;i<K;i++)printf("%d%s",F[i],i<K-1?",":"\n"); fflush(stdout);
          fclose(ckpt); return 3;
        }
        fprintf(ckpt,"DONE_F %lld nodes=%lld pairchecks=%lld solutions=%lld F=",Findex,nodes-n0,pairchecks-p0,solutions-s0);
        for(int i=0;i<K;i++)fprintf(ckpt,"%d%s",F[i],i<K-1?",":"\n");
        fflush(ckpt);
        if(processed%20==0) fprintf(stderr,"worker %d processed=%lld Findex=%lld nodes=%lld pairchecks=%lld elapsed=%.1fs\n",
          worker,processed,Findex,nodes,pairchecks,nowsec()-t0);
        if(stop_flag==1){ printf("STOP_SOLUTION Findex=%lld\n",Findex); fclose(ckpt); return 4; }
        if(deadline && nowsec()>deadline){
          printf("TIMEOUT after Findex=%lld processed=%lld\n",Findex,processed); fclose(ckpt); return 3;
        }
      }
    }
    Findex++;
    /* next combination */
    int i; for(i=K-1;i>=0;i--){ if(idx[i]<13-K+i){ idx[i]++; for(int j=i+1;j<K;j++)idx[j]=idx[j-1]+1; break; } }
    if(i<0) break;
  }
  double el=nowsec()-t0;
  printf("DONE worker=%d/%d r=%d Dmax=%d Ftotal=%lld assigned=%lld effective=%lld skipped_big=%lld resumed_skip=%lld processed=%lld nodes=%lld pairchecks=%lld fullchecks=%lld solutions=%lld elapsed=%.2fs nodes/s=%.0f pairchecks/s=%.2fM depthnodes=",
    worker,nworkers,R,Dmax,Findex,assigned,effective,skipped_big,resumed_skip,processed,nodes-nodes_start,pairchecks,fullchecks,solutions,el,
    el>0?(nodes-nodes_start)/el:0, el>0?pairchecks/el/1e6:0);
  for(int i=0;i<=R;i++)printf("%lld%s",depthnodes[i],i<R?",":"\n");
  fclose(ckpt);
  return 0;
}
