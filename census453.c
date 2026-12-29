// Erdős #453: census of good-prime indices n<=N (p_n^2 > p_{n-i}p_{n+i} all 1<=i<n)
// and least-witness records. Own implementation.
// Method: segmented sieve for primes up to p_{2N} (Rosser bound), store gaps
// (uint16) + checkpoints every 64 indices. Scan i increasing with exact
// __int128 products; after T direct steps, skip blocks using
//   p_{n-j} <= p_{n-i},  p_{n+j} <= next checkpoint prime >= p_{n+i+delta}
// for j in (i,i+delta]. A block is
// skipped only when that upper bound product is <= p_n^2, so no witness
// can hide in it. Endpoint values after a jump are refreshed exactly
// from checkpoints. No heuristic is used to classify any n.
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <omp.h>

static uint16_t *gap;      // gap[k] = p_{k+1}-p_k, 1-indexed k
static uint64_t *base;     // base[k>>5] = p_k for k multiple of 32
static uint64_t LIMglob;
static uint64_t Gmax;
static uint64_t Nglob;

static inline uint64_t prime_at(uint64_t k){
    uint64_t b = k & ~31ULL;
    uint64_t p = base[k>>5];
    for(uint64_t j=b;j<k;j++) p += gap[j];
    return p;
}
// rigorous upper bound for p_k from the next checkpoint (or LIM past the end)
static inline uint64_t prime_ub(uint64_t k){
    uint64_t idx=(k+31)>>5;
    uint64_t v=base[idx];
    return v?v:LIMglob;
}

int main(int argc,char**argv){
    if(argc<2){fprintf(stderr,"usage: census453 N [T]\n");return 1;}
    uint64_t N = strtoull(argv[1],0,10);
    uint64_t T = argc>2?strtoull(argv[2],0,10):4096;
    Nglob=N;
    uint64_t M = 2*N;
    double dm=(double)M;
    uint64_t LIM = (uint64_t)(dm*(log(dm)+log(log(dm))))+100; // Rosser p_M bound
    double t0=omp_get_wtime();
    gap = malloc((M+64)*sizeof(uint16_t));
    base = calloc((M>>5)+4,sizeof(uint64_t)); LIMglob=LIM;
    if(!gap||!base){fprintf(stderr,"alloc fail\n");return 1;}
    // small primes up to sqrt(LIM)
    uint64_t sq=(uint64_t)sqrt((double)LIM)+1;
    char *sm=calloc(sq+1,1); uint64_t *sp=malloc((sq+1)*sizeof(uint64_t)); size_t nsp=0;
    for(uint64_t i=2;i<=sq;i++) if(!sm[i]){sp[nsp++]=i; if(i*i<=sq) for(uint64_t j=i*i;j<=sq;j+=i) sm[j]=1;}
    // segmented sieve, odd only
    const uint64_t SEG=1ULL<<21; // odds per segment, span 2*SEG
    char *seg=malloc(SEG);
    uint64_t cnt=0, prev=0; Gmax=0;
    // prime 2
    cnt=1; prev=2; base[0]=1; gap[0]=1; // fictitious p_0=1 so prime_at works below 64
    for(uint64_t lo=3; lo<=LIM && cnt<M; lo+=2*SEG){
        uint64_t hi=lo+2*SEG; if(hi>LIM+2) hi=LIM+2;
        uint64_t nseg=(hi-lo+1)/2;
        memset(seg,0,nseg);
        for(size_t s=1;s<nsp;s++){ // odd small primes
            uint64_t p=sp[s]; if(p*p>=hi && p>sq) break;
            uint64_t start=p*p;
            if(start<lo){ uint64_t r=lo%p; start = r? lo+(p-r):lo; if((start&1)==0) start+=p; }
            for(uint64_t j=start;j<hi;j+=2*p) seg[(j-lo)/2]=1;
        }
        for(uint64_t j=0;j<nseg && cnt<M;j++) if(!seg[j]){
            uint64_t p=lo+2*j; cnt++;
            uint64_t g=p-prev; if(g>Gmax)Gmax=g;
            if(g>65535){fprintf(stderr,"gap overflow\n");return 1;}
            gap[cnt-1]=(uint16_t)g;
            if((cnt&31)==0) base[cnt>>5]=p;
            prev=p;
        }
    }
    double t1=omp_get_wtime();
    printf("N=%llu M=%llu LIM=%llu primes_found=%llu p_M=%llu Gmax=%llu sieve=%.1fs\n",
        (unsigned long long)N,(unsigned long long)M,(unsigned long long)LIM,
        (unsigned long long)cnt,(unsigned long long)prev,(unsigned long long)Gmax,t1-t0);
    if(cnt<M){fprintf(stderr,"not enough primes\n");return 1;}
    fflush(stdout);
    // bins for checkpoints
    uint64_t edges[]={100000,1000000,10000000,100000000,200000000,400000000,1000000000ULL};
    int nb=0; while(nb<7 && edges[nb]<=N) nb++;
    if(nb==0||edges[nb-1]!=N){edges[nb++]=N;}
    // per-thread results
    int nth=omp_get_max_threads();
    typedef struct{uint64_t good[8]; uint64_t maxw[8]; uint64_t argmax[8]; uint64_t largest_good_n; uint64_t largest_good_p;
                   uint64_t steps; uint64_t blockjumps; uint64_t survivors;
                   uint64_t *rec_n,*rec_i; size_t nrec,cap;} Res;
    Res *res=calloc(nth,sizeof(Res));
    #pragma omp parallel
    {
        int tid=omp_get_thread_num();
        Res *R=&res[tid];
        uint64_t lo=2 + (N-1)*(uint64_t)tid/nth;
        uint64_t hi=2 + (N-1)*(uint64_t)(tid+1)/nth; // [lo,hi)
        if(hi>N+1)hi=N+1;
        uint64_t pn=prime_at(lo);
        uint64_t localmax=0;
        for(uint64_t n=lo;n<hi;n++){
            if(n>lo) pn+=gap[n-1];
            __int128 pn2=(__int128)pn*pn;
            uint64_t left=pn,right=pn,wit=0;
            uint64_t imax=n-1;
            uint64_t i=0;
            uint64_t direct = imax<T?imax:T;
            for(i=1;i<=direct;i++){
                left-=gap[n-i]; right+=gap[n+i-1]; R->steps++;
                if((__int128)left*right>pn2){wit=i;break;}
            }
            if(!wit && imax>T){
                R->survivors++;
                i=T; // left=p_{n-T}, right=p_{n+T}, all j<=T checked
                while(i<imax){
                    // max delta with left*prime_ub(n+i+delta)<=pn2 (binary search;
                    // for j in (i,i+delta], p_{n-j}<=left and p_{n+j}<=prime_ub(n+i+delta))
                    uint64_t lo_d=0, hi_d=imax-i;
                    while(lo_d<hi_d){
                        uint64_t mid=lo_d+(hi_d-lo_d+1)/2;
                        if((__int128)left*prime_ub(n+i+mid)<=pn2) lo_d=mid; else hi_d=mid-1;
                    }
                    if(lo_d==0){
                        i++; left=prime_at(n-i); right=prime_at(n+i); R->steps++;
                        if((__int128)left*right>pn2){wit=i;break;}
                    }else{
                        i+=lo_d; R->blockjumps++;
                        if(i<imax) left=prime_at(n-i);
                    }
                }
            }
            int b=0; while(b<nb-1 && n>edges[b]) b++;
            if(!wit){
                R->good[b]++;
                if(n>R->largest_good_n){R->largest_good_n=n;R->largest_good_p=pn;}
            }else{
                if(wit>R->maxw[b]){R->maxw[b]=wit;R->argmax[b]=n;}
                if(wit>localmax){
                    localmax=wit;
                    if(R->nrec==R->cap){R->cap=R->cap?R->cap*2:256;R->rec_n=realloc(R->rec_n,R->cap*8);R->rec_i=realloc(R->rec_i,R->cap*8);}
                    R->rec_n[R->nrec]=n;R->rec_i[R->nrec]=wit;R->nrec++;
                }
            }
        }
    }
    double t2=omp_get_wtime();
    uint64_t cumgood=0,cummax=0,steps=0,jumps=0,surv=0,lg_n=0,lg_p=0;
    for(int b=0;b<nb;b++){
        uint64_t g=0,mw=0,am=0;
        for(int t=0;t<nth;t++){g+=res[t].good[b]; if(res[t].maxw[b]>mw){mw=res[t].maxw[b];am=res[t].argmax[b];}}
        cumgood+=g; if(mw>cummax)cummax=mw;
        printf("checkpoint n<=%llu good_cum=%llu maxw_in_bin=%llu at n=%llu maxw_cum=%llu\n",
            (unsigned long long)edges[b],(unsigned long long)cumgood,
            (unsigned long long)mw,(unsigned long long)am,(unsigned long long)cummax);
    }
    for(int t=0;t<nth;t++){steps+=res[t].steps;jumps+=res[t].blockjumps;surv+=res[t].survivors;
        if(res[t].largest_good_n>lg_n){lg_n=res[t].largest_good_n;lg_p=res[t].largest_good_p;}}
    printf("total_good(2..N)=%llu largest_good n=%llu p=%llu steps=%llu survivors_T=%llu blockjumps=%llu scan=%.1fs total=%.1fs\n",
        (unsigned long long)cumgood,(unsigned long long)lg_n,(unsigned long long)lg_p,
        (unsigned long long)steps,(unsigned long long)surv,(unsigned long long)jumps,t2-t1,t2-t0);
    // merge records in n order (thread ranges are ordered)
    uint64_t cur=0; printf("records (n, least witness):\n");
    for(int t=0;t<nth;t++) for(size_t k=0;k<res[t].nrec;k++)
        if(res[t].rec_i[k]>cur){cur=res[t].rec_i[k];printf("REC %llu %llu\n",
            (unsigned long long)res[t].rec_n[k],(unsigned long long)cur);}
    return 0;
}
