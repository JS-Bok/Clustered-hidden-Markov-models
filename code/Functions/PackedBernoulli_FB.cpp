// [[Rcpp::plugins(cpp17)]]
// [[Rcpp::plugins(openmp)]]
#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif
using std::vector;

struct Seq {
    const int *ids;
    const unsigned char *pat;
    int n, c;
    int code(int t) const {return ids[t]-1;}
};
struct Stats {
    vector<double> trans, first, marks, occ;
    double ll=0;
    int error=0;
};

// R API calls are confined to the main thread. No chromosome is ever split
// into independent observations. Recompute alpha inside short checkpoint
// blocks, so memory for alpha is O(K*(block + n/block)), not O(n*K).
static void fb_one(const Seq& s, Stats& o, int K, int D, int B,
                   const vector<double>& rows, const vector<double>& cols,
                   const vector<double>& start, const vector<double>& lut) {
    constexpr int block=4096;
    const int C=s.c, N=s.n;
    vector<double> E(size_t(C)*K), offset(C), W(size_t(C)*K);
    for(int c=0;c<C;c++) {
        double* row=&E[size_t(c)*K];
        for(int b=0;b<B;b++) {
            const double* tab=&lut[(256*b+s.pat[size_t(c)*B+b])*K];
            for(int k=0;k<K;k++) row[k]+=tab[k];
        }
        offset[c]=*std::max_element(row,row+K);
        if(!std::isfinite(offset[c])) {o.error=1;return;}
        for(int k=0;k<K;k++) row[k]=std::exp(row[k]-offset[c]);
    }
    vector<double> f(K), pred(K), beta(K,1.0), back(K), q(K);
    vector<double> checkpoints(size_t((N+block-1)/block)*K), F(size_t(std::min(N,block))*K);
    o.trans.resize(K*K); o.first.resize(K); o.marks.resize(K*D); o.occ.resize(K);
    auto forward=[&](int t) {
        if(t==0) pred=start;
        else {
            std::fill(pred.begin(),pred.end(),0);
            for(int i=0;i<K;i++) {
                double v=f[i]; if(v==0) continue;
                const double* ar=&rows[i*K];
                #pragma omp simd
                for(int j=0;j<K;j++) pred[j]+=v*ar[j];
            }
        }
        const double* er=&E[size_t(s.code(t))*K];
        double total=0;
        for(int j=0;j<K;j++) {f[j]=pred[j]*er[j];total+=f[j];}
        if(total>0) for(int j=0;j<K;j++) f[j]/=total;
        return total;
    };
    for(int t=0;t<N;t++) {
        double z=forward(t);
        if(!(z>0)) {o.error=2;return;}
        o.ll+=std::log(z)+offset[s.code(t)];
        if(t%block==0) std::copy(f.begin(),f.end(),checkpoints.begin()+size_t(t/block)*K);
    }
    auto observe=[&](int t) {
        double* w=&W[size_t(s.code(t))*K];
        for(int k=0;k<K;k++) w[k]+=f[k];
        if(t==0) o.first=f;
    };
    observe(N-1);
    for(int last=N-2;last>=0;) {
        int first=(last/block)*block;
        std::copy_n(checkpoints.data()+size_t(first/block)*K,K,f.begin());
        std::copy(f.begin(),f.end(),F.begin());
        for(int t=first+1;t<=last;t++) {
            if(!(forward(t)>0)) {o.error=2;return;}
            std::copy(f.begin(),f.end(),F.begin()+size_t(t-first)*K);
        }
        for(int t=last;t>=first;t--) {
            const double* er=&E[size_t(s.code(t+1))*K];
            const double* af=&F[size_t(t-first)*K];
            std::fill(back.begin(),back.end(),0);
            for(int j=0;j<K;j++) {
                double v=q[j]=er[j]*beta[j]; if(v==0) continue;
                const double* ac=&cols[j*K];
                #pragma omp simd
                for(int i=0;i<K;i++) back[i]+=v*ac[i];
            }
            double den=0,bsum=0;
            for(int i=0;i<K;i++) {den+=af[i]*back[i];bsum+=back[i];}
            if(!(den>0&&bsum>0)) {o.error=3;return;}
            // A_ij is constant in t, so multiply it into the sum only once.
            for(int j=0;j<K;j++) {
                if(q[j]==0) continue;
                double v=q[j]/den; double* vc=&o.trans[j*K];
                #pragma omp simd
                for(int i=0;i<K;i++) vc[i]+=af[i]*v;
            }
            for(int i=0;i<K;i++) {f[i]=(af[i]*back[i])/den;beta[i]=back[i]/bsum;}
            observe(t);
        }
        last=first-1;
    }
    for(int ij=0;ij<K*K;ij++) o.trans[ij]*=cols[ij];
    // Aggregate by byte value before unpacking the binary marks.
    vector<double> groups(size_t(B)*256*K);
    for(int c=0;c<C;c++) {
        const double* w=&W[size_t(c)*K];
        for(int k=0;k<K;k++) o.occ[k]+=w[k];
        for(int b=0;b<B;b++) {
            int v=s.pat[size_t(c)*B+b]; if(v==0) continue;
            double* g=&groups[(b*256+v)*K];
            for(int k=0;k<K;k++) g[k]+=w[k];
        }
    }
    for(int j=0;j<D;j++) for(int v=1;v<256;v++) if(v&(1<<(j%8))) {
        const double* g=&groups[((j/8)*256+v)*K];
        for(int k=0;k<K;k++) o.marks[j*K+k]+=g[k];
    }
}

// [[Rcpp::export]]
Rcpp::List em_packed_fb_cpp(Rcpp::List sequences, Rcpp::NumericMatrix A, Rcpp::NumericMatrix P,
                  Rcpp::NumericVector pi, int threads) {
    const int K=A.nrow(), D=P.ncol(), B=(D+7)/8, S=sequences.size();
    if(K<2||D<1||S<1||A.ncol()!=K||P.nrow()!=K||pi.size()!=K||threads<1||threads>S)
        Rcpp::stop("Invalid parameter dimensions or number of threads");
    vector<double> rows(K*K), cols(A.begin(),A.end()), start(pi.begin(),pi.end());
    for(int i=0;i<K;i++) for(int j=0;j<K;j++) rows[i*K+j]=A(i,j);
    vector<double> lut(B*256*K);
    for(int b=0;b<B;b++) for(int v=0;v<256;v++) for(int k=0;k<K;k++) {
        double logp=0;
        for(int bit=0;bit<8 && b*8+bit<D;bit++) {
            double p=P(k,b*8+bit);
            if(!(p>=0&&p<=1)) Rcpp::stop("Invalid emission probability");
            logp+=(v&(1<<bit))?std::log(p):std::log1p(-p);
        }
        lut[(b*256+v)*K+k]=logp;
    }
    vector<Seq> input(S);
    vector<Stats> out(S);
    for(int j=0;j<S;j++) {
        Rcpp::List r=sequences[j];
        Rcpp::IntegerVector ids=r["ids"];
        Rcpp::RawMatrix pat=r["patterns"];
        if(ids.size()<1 || pat.nrow()!=B || pat.ncol()<1) Rcpp::stop("Invalid sequence or pattern width");
        input[j]={INTEGER(ids),RAW(pat),static_cast<int>(ids.size()),pat.ncol()};
        for(int id:ids) if(id<1||id>pat.ncol()) Rcpp::stop("Invalid pattern index");
    }
    int used=1;
    #pragma omp parallel num_threads(threads)
    {
        #ifdef _OPENMP
        #pragma omp single
        used=omp_get_num_threads();
        #endif
        #pragma omp for schedule(dynamic)
        for(int j=0;j<S;j++) {
            try {fb_one(input[j],out[j],K,D,B,rows,cols,start,lut);}
            catch(const std::exception&) {out[j].error=4;}
        }
    }
    if(used!=threads) Rcpp::stop("OpenMP used %d threads; requested %d",used,threads);
    Rcpp::NumericMatrix V(K,K), M(K,D);
    Rcpp::NumericVector U(K),N(K),ll(S);
    // Deterministic summation order regardless of OpenMP scheduling.
    for(int j=0;j<S;j++) {
        const auto& o=out[j];
        if(o.error==4) Rcpp::stop("Worker failed, check available RAM");
        if(o.error) Rcpp::stop("Impossible observation or numerical failure, sequence %d stage %d",j+1,o.error);
        ll[j]=o.ll;
        for(int z=0;z<K*K;z++) V[z]+=o.trans[z];
        for(int z=0;z<K*D;z++) M[z]+=o.marks[z];
        for(int k=0;k<K;k++) {U[k]+=o.first[k];N[k]+=o.occ[k];}
    }
    return Rcpp::List::create(Rcpp::_["V_sum"]=V,Rcpp::_["U"]=U,Rcpp::_["mark_counts"]=M,
        Rcpp::_["occupancy"]=N,Rcpp::_["loglik"]=std::accumulate(ll.begin(),ll.end(),0.0),
        Rcpp::_["sequence_loglik"]=ll,Rcpp::_["threads"]=used);
}
