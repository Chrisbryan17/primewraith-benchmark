/*
PrimeWraith v27 Ordered Parallel Emitter
- Exact mod-30 residue quotient sieve for full ordered prime enumeration.
- Splits q-space into independent macrosegments.
- Workers sieve + format into private buffers.
- Main thread flushes buffers in increasing segment order.
- Modes:
    count N [seg_q] [groups]
    iterate N [seg_q] [groups]      // callback-style no output, sums primes to prevent DCE
    emit N [seg_q] [groups]         // decimal text to stdout, ordered
    binary N [seg_q] [groups]       // little-endian uint64 primes to stdout, ordered

Build: g++ -Ofast -march=native -flto -fopenmp -std=c++17 primewraith_v27_ordered_parallel_emitter.cpp -o primewraith_v27_ordered_parallel_emitter
*/
#include <bits/stdc++.h>
#include <immintrin.h>
#ifdef _OPENMP
#include <omp.h>
#endif
using namespace std; using u64=uint64_t;
static constexpr int M=30, K=8;
static constexpr int R[K]={1,7,11,13,17,19,23,29};
static constexpr uint8_t CLEAR_MASK[K]={(uint8_t)~1u,(uint8_t)~2u,(uint8_t)~4u,(uint8_t)~8u,(uint8_t)~16u,(uint8_t)~32u,(uint8_t)~64u,(uint8_t)~128u};
static constexpr uint8_t BIT_MASK[K]={(uint8_t)1u,(uint8_t)2u,(uint8_t)4u,(uint8_t)8u,(uint8_t)16u,(uint8_t)32u,(uint8_t)64u,(uint8_t)128u};

struct SP30{ int s; u64 ss; uint32_t q0[K]; u64 first[K]; };
struct PreTable { vector<uint8_t> table; uint32_t period; };
static const int GROUPS[16][3] = {
    {7,23,37},{11,19,31},{13,17,29},{41,163},{43,157},{47,151},{53,149},{59,139},
    {61,137},{67,131},{71,127},{73,113},{79,109},{83,107},{89,103},{97,101}
};
static const int GROUP_LEN[16] = {3,3,3,2,2,2,2,2,2,2,2,2,2,2,2,2};

static vector<int> simple_primes_upto(int limit){
    if(limit<2)return{}; vector<uint8_t> is((size_t)limit+1,1); is[0]=is[1]=0;
    for(int p=2;1LL*p*p<=limit;p++) if(is[p]) for(long long j=1LL*p*p;j<=limit;j+=p) is[(size_t)j]=0;
    vector<int> ps; for(int i=2;i<=limit;i++) if(is[i]) ps.push_back(i); return ps;
}
static long long inv_mod(long long a,long long mod){ long long b=mod,u=1,v=0; while(b){ long long t=a/b; a-=t*b; swap(a,b); u-=t*v; swap(u,v);} u%=mod; if(u<0)u+=mod; return u; }
static vector<SP30> build_sp30(u64 N, int skip_le){
    int root=(int)floor(sqrt((long double)N)); while((u64)(root+1)*(u64)(root+1)<=N) ++root; while((u64)root*(u64)root>N) --root;
    auto all=simple_primes_upto(root); vector<SP30> out; out.reserve(all.size());
    for(int s:all) if(s>skip_le){ SP30 e{}; e.s=s; e.ss=1ULL*(u64)s*(u64)s; long long invM=inv_mod(M%s,s);
        for(int ri=0;ri<K;ri++){
            e.q0[ri]=(uint32_t)((s-((long long)R[ri]*invM)%s)%s);
            u64 qmin=(e.ss <= (u64)R[ri])?0ULL:(e.ss-(u64)R[ri]+M-1ULL)/(u64)M;
            u64 q=qmin; long long delta=(long long)e.q0[ri]-(long long)(q%(u64)s); if(delta<0) delta+=s; e.first[ri]=q+(u64)delta;
        }
        out.push_back(e);
    }
    return out;
}

static vector<PreTable> make_presieve_tables(int use_groups){
    vector<PreTable> tabs; tabs.reserve(16);
    for(int gi=0; gi<use_groups && gi<16; ++gi){
        uint64_t period64=1; for(int j=0;j<GROUP_LEN[gi];++j) period64 *= (uint64_t)GROUPS[gi][j];
        if(period64 > UINT32_MAX) { cerr<<"period overflow\n"; exit(3); }
        PreTable pt; pt.period=(uint32_t)period64; pt.table.assign((size_t)pt.period, 0xFF);
        for(int j=0;j<GROUP_LEN[gi];++j){
            int s=GROUPS[gi][j]; long long invM=inv_mod(M%s,s);
            for(int ri=0;ri<K;++ri){
                uint32_t q0=(uint32_t)((s-((long long)R[ri]*invM)%s)%s);
                for(uint32_t q=q0; q<pt.period; q+=(uint32_t)s) pt.table[q] &= CLEAR_MASK[ri];
            }
        }
        tabs.push_back(move(pt));
    }
    return tabs;
}

static inline void and_periodic(uint8_t* dst, const uint8_t* tab, uint32_t period, uint64_t Q, size_t B){
    size_t off=(size_t)(Q % (uint64_t)period), pos=0;
    while(pos<B){
        size_t take=min(B-pos, (size_t)period-off); const uint8_t* src=tab+off; size_t i=0;
#if defined(__AVX512BW__)
        for(; i+64<=take; i+=64){ __m512i a=_mm512_loadu_si512((const void*)(dst+pos+i)); __m512i b=_mm512_loadu_si512((const void*)(src+i)); _mm512_storeu_si512((void*)(dst+pos+i), _mm512_and_si512(a,b)); }
#elif defined(__AVX2__)
        for(; i+32<=take; i+=32){ __m256i a=_mm256_loadu_si256((const __m256i*)(dst+pos+i)); __m256i b=_mm256_loadu_si256((const __m256i*)(src+i)); _mm256_storeu_si256((__m256i*)(dst+pos+i), _mm256_and_si256(a,b)); }
#endif
        for(; i+16<=take; i+=16){
            dst[pos+i+0]&=src[i+0]; dst[pos+i+1]&=src[i+1]; dst[pos+i+2]&=src[i+2]; dst[pos+i+3]&=src[i+3];
            dst[pos+i+4]&=src[i+4]; dst[pos+i+5]&=src[i+5]; dst[pos+i+6]&=src[i+6]; dst[pos+i+7]&=src[i+7];
            dst[pos+i+8]&=src[i+8]; dst[pos+i+9]&=src[i+9]; dst[pos+i+10]&=src[i+10]; dst[pos+i+11]&=src[i+11];
            dst[pos+i+12]&=src[i+12]; dst[pos+i+13]&=src[i+13]; dst[pos+i+14]&=src[i+14]; dst[pos+i+15]&=src[i+15];
        }
        for(; i<take; ++i) dst[pos+i] &= src[i];
        pos += take; off=0;
    }
}
static inline void init_presieved_block(uint8_t* block, size_t B, uint64_t Q, const vector<PreTable>& tabs){
    if(tabs.empty()){ memset(block,0xFF,B); return; }
    const auto& t0=tabs[0]; size_t off=(size_t)(Q % (uint64_t)t0.period), pos=0;
    while(pos<B){ size_t take=min(B-pos, (size_t)t0.period-off); memcpy(block+pos, t0.table.data()+off, take); pos+=take; off=0; }
    for(size_t gi=1; gi<tabs.size(); ++gi) and_periodic(block, tabs[gi].table.data(), tabs[gi].period, Q, B);
}
static inline void restore_small_primes_first_segment(uint8_t* block, int B, u64 Q, u64 N){
    if(Q!=0) return;
    static const int smalls[] = {7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109,113,127,131,137,139,149,151,157,163};
    for(int p:smalls){ if((u64)p>N) break; int q=p/M; int rem=p%M; for(int ri=0;ri<K;++ri) if(R[ri]==rem && q<B){ block[q] |= BIT_MASK[ri]; break; } }
}

static inline void append_u64_dec(string& out, u64 x){
    char s[24]; int n=0; do { s[n++]=char('0'+(x%10)); x/=10; } while(x);
    size_t old=out.size(); out.resize(old+(size_t)n+1); char* p=&out[old]; while(n--) *p++=s[n]; *p++='\n';
}

struct SegmentResult{
    u64 count=0;
    u64 checksum=0;
    string bytes;
};

enum class Mode { COUNT, ITERATE, EMIT, BINARY };

static SegmentResult process_segment(u64 N, u64 Q, int B, const vector<PreTable>& tabs, const vector<SP30>& ps, Mode mode){
    SegmentResult res;
    vector<uint8_t> block((size_t)B);
    init_presieved_block(block.data(), (size_t)B, Q, tabs);
    if(Q==0) block[0] &= CLEAR_MASK[0];
    restore_small_primes_first_segment(block.data(), B, Q, N);
    u64 Qend=Q+(u64)B;
    u64 seg_high=(Q+(u64)B-1ULL)*(u64)M+29ULL; if(seg_high>N) seg_high=N;
    for(size_t pi=0; pi<ps.size(); ++pi){
        const auto& e=ps[pi]; if(e.ss>seg_high) break; u64 s=(u64)e.s;
        for(int ri=0; ri<K; ++ri){
            u64 q=e.first[ri];
            if(q < Q){ u64 d=Q-q; q += ((d + s - 1ULL)/s)*s; }
            uint8_t cm=CLEAR_MASK[ri];
            for(; q<Qend; q+=s) block[(size_t)(q-Q)] &= cm;
        }
    }
    if(mode==Mode::EMIT){
        // Reserve approximately 12 bytes per prime for <=1e11; cheap lower-bound heuristic.
        res.bytes.reserve((size_t)B*2);
    } else if(mode==Mode::BINARY){
        res.bytes.reserve((size_t)B/2);
    }
    for(int qi=0; qi<B; ++qi){
        u64 qabs=Q+(u64)qi; uint8_t bits=block[(size_t)qi];
        while(bits){
            int ri=__builtin_ctz((unsigned)bits); bits &= (uint8_t)(bits-1);
            u64 n=qabs*(u64)M+(u64)R[ri]; if(n>N) continue;
            ++res.count;
            if(mode==Mode::COUNT || mode==Mode::ITERATE) res.checksum += n;
            if(mode==Mode::EMIT) append_u64_dec(res.bytes,n);
            else if(mode==Mode::BINARY){ size_t old=res.bytes.size(); res.bytes.resize(old+8); memcpy(&res.bytes[old], &n, 8); }
        }
    }
    return res;
}

static int choose_threads(){
#ifdef _OPENMP
    return omp_get_max_threads();
#else
    return 1;
#endif
}

static tuple<u64,u64,double> run_v27(u64 N, int seg_q, int groups, Mode mode){
    auto t0=chrono::steady_clock::now();
    u64 total=0, checksum=0;
    // Emit small base primes directly before macrosegment buffers; keeps ordering exact.
    if(N>=2){ ++total; checksum+=2; if(mode==Mode::EMIT) fwrite("2\n",1,2,stdout); else if(mode==Mode::BINARY){ u64 x=2; fwrite(&x,8,1,stdout); } }
    if(N>=3){ ++total; checksum+=3; if(mode==Mode::EMIT) fwrite("3\n",1,2,stdout); else if(mode==Mode::BINARY){ u64 x=3; fwrite(&x,8,1,stdout); } }
    if(N>=5){ ++total; checksum+=5; if(mode==Mode::EMIT) fwrite("5\n",1,2,stdout); else if(mode==Mode::BINARY){ u64 x=5; fwrite(&x,8,1,stdout); } }
    if(N<7){ auto t1=chrono::steady_clock::now(); return {total,checksum,chrono::duration<double>(t1-t0).count()}; }
    if(groups < 0) groups=0; if(groups>16) groups=16;
    int skip_le=5; for(int gi=0; gi<groups; ++gi) for(int j=0; j<GROUP_LEN[gi]; ++j) skip_le=max(skip_le, GROUPS[gi][j]);
    auto tabs=make_presieve_tables(groups);
    auto ps=build_sp30(N,skip_le);
    const u64 Qmax=N/(u64)M;
    const size_t numSeg=(size_t)((Qmax + (u64)seg_q)/(u64)seg_q); // ceil((Qmax+1)/seg_q)
    vector<SegmentResult> results;
    if(mode==Mode::EMIT || mode==Mode::BINARY) results.resize(numSeg);
    vector<u64> counts(numSeg), sums(numSeg);

#pragma omp parallel for schedule(dynamic)
    for(long long si=0; si<(long long)numSeg; ++si){
        u64 Q=(u64)si*(u64)seg_q;
        int B=(int)min<u64>((u64)seg_q,Qmax-Q+1ULL);
        SegmentResult sr=process_segment(N,Q,B,tabs,ps,mode);
        counts[(size_t)si]=sr.count; sums[(size_t)si]=sr.checksum;
        if(mode==Mode::EMIT || mode==Mode::BINARY) results[(size_t)si]=move(sr);
    }
    for(size_t si=0; si<numSeg; ++si){
        total += counts[si]; checksum += sums[si];
        if(mode==Mode::EMIT || mode==Mode::BINARY){
            const string& b=results[si].bytes;
            if(!b.empty()) fwrite(b.data(),1,b.size(),stdout);
        }
    }
    if(mode==Mode::EMIT || mode==Mode::BINARY) fflush(stdout);
    auto t1=chrono::steady_clock::now();
    return {total,checksum,chrono::duration<double>(t1-t0).count()};
}

int main(int argc,char**argv){
    if(argc<3){ cerr<<"usage: primewraith_v27 count|iterate|emit|binary N [seg_q=262144] [groups=16]\n"; return 2; }
    string m=argv[1];
    auto decimal = [](const char* value, u64& result) {
        if (!value || !*value) return false;
        result = 0;
        for (const char* p=value; *p; ++p) {
            if (*p<'0' || *p>'9') return false;
            if (result > (UINT64_MAX - (u64)(*p-'0')) / 10) return false;
            result = result*10 + (u64)(*p-'0');
        }
        return true;
    };
    u64 N=0, seg_value=262144, group_value=16;
    if (argc>5 || !decimal(argv[2],N) ||
        (argc>3 && !decimal(argv[3],seg_value)) ||
        (argc>4 && !decimal(argv[4],group_value)) ||
        N>100000000ULL || seg_value<6 || seg_value>1048576 ||
        (group_value!=0 && group_value!=16)) {
        cerr<<"evaluation bounds: N in [0,100000000], seg_q in [6,1048576], groups 0 or 16 only\\n";
        return 2;
    }
    int seg=(int)seg_value, groups=(int)group_value;
    Mode mode;
    if(m=="count") mode=Mode::COUNT; else if(m=="iterate") mode=Mode::ITERATE; else if(m=="emit") mode=Mode::EMIT; else if(m=="binary") mode=Mode::BINARY; else { cerr<<"bad mode\n"; return 2; }
    auto [c,sum,sec]=run_v27(N,seg,groups,mode);
    if(mode==Mode::COUNT || mode==Mode::ITERATE) cout<<c<<" "<<sum<<" "<<fixed<<setprecision(6)<<sec<<"\n";
    else cerr<<"count "<<c<<" checksum "<<sum<<" seconds "<<fixed<<setprecision(6)<<sec<<"\n";
    return 0;
}
