/*
 ________
|    ___ |
|  ,',.(`|
| :  `'  |
| :) _  (|
|  `:_)_,|
|________|

Autor: Oscar Vargas Pabon
Fecha: 

*/
//#pragma GCC optimize("O3")
//#define NDEBUG
#include <bits/stdc++.h>
#include <cassert>

typedef long long lint;
// __uint128_t, __int128_t, uint64_t, int64_t, uint32_t,int32_t
using namespace std;
#ifdef OSVARP
    #include<sys/resource.h>
#else
    #define cerr for(;false;) cerr
#endif
template <typename t1,typename t2> std::ostream &operator<<(ostream &os, const std::pair<t1,t2>&pr){return os<<"("<<pr.first<<";"<<pr.second<<")";};
template <typename T> std::ostream &operator<<(ostream &os, const std::vector<T>&vc){for(auto ac:vc)os<<ac<<' ';return os;};
template <typename T> std::ostream &operator<<(ostream &os, const std::set<   T>&vc){for(auto ac:vc)os<<ac<<' ';return os;};
template <typename t1,typename t2> std::ostream &operator<<(ostream &os, const std::map<t1,t2>&vc){for(auto ac:vc)os<<ac<<' ';return os;};
#define debug(args...) { string _s = #args; replace(_s.begin(), _s.end(), ',', ' '); stringstream _ss(_s); istream_iterator<string> _it(_ss); raw_debug(_it, args);}
void raw_debug(istream_iterator<string> it) {cerr<<endl;assert(it==it);}
template<typename T, typename... Args>
void raw_debug(istream_iterator<string> it, T a, Args... args) { cerr <<"<"<< *it << "->" << a << "> "; raw_debug(++it, args...); }
#define adebug(ar,n) {cerr<<'['<<#ar<<']';for(int my_imp_ind=0;my_imp_ind<n;++my_imp_ind)cerr << ' ' << ar[my_imp_ind]; cerr << endl;}

#define rep(i,strt,end) for(int i = strt ; i !=int(end) ; (int(strt)<int(end))?++i:--i )
#define rall(vec) vec.rbegin(), vec.rend()
#define all(vec) vec.begin(), vec.end()
#define eb emplace_back
#define pb push_back
#define pob pop_back
#define pf push_front
#define pof pop_front

std::mt19937_64 rng_64( std::chrono::steady_clock::now().time_since_epoch().count() );
constexpr int ilog2( int num ) { return num<=0?-1:8*sizeof(int) - __builtin_clz( num ) - 1; }
template<typename tpow,typename texp=int64_t> constexpr tpow mpow(tpow x,uint64_t e,tpow m){tpow res=1;while(e){if(e&1)res=(texp(res)*x)%m;e>>=1;x=(texp(x)*x)%m;}return res;}

const int mod=998244353;
#include "../../../modulo_int.cpp"
#include "../../../formalPowerSeries.cpp"
#include "../../../ntt_tricks.cpp"

template<typename tint> vector<tint> gen_vec(int n){
    vector<tint>r(n);for(auto&ac:r)ac=rng_64();
    return r;
} inline mint eval_one(const fps&F,mint x){
    mint rs=0;rep(i,F.size()-1,-1)rs=rs*x+F[i];
    return rs;
} fps eval_brute(const fps&F,const fps&P){
    fps R(P.size());rep(i,0,P.size())R[i]=eval_one(F,P[i]);
    return R;
}

fps eval_1(const fps&F,const fps&P){
    const int n=P.size();
    vector<fps> up(n*2-1);
    auto upwards=[&](auto rec,int l,int r,int ind)->void{
        if(l>=r)up[ind]={P[l],mint(-1)};
        else{ const int m=(l+r)/2,rind=ind+2*(m-l+1);
            rec(rec,l,m,ind+1);rec(rec,m+1,r,rind);
            up[ind]=up[ind+1]*up[rind]; }
    };upwards(upwards,0,n-1,0);
    fps R(n);
    auto downwards=[&](auto rec,fps G,int l,int r,int ind)->void{
        G%=up[ind]; if(l>=r)R[l]=G[0];
        else{ const int m=(l+r)/2,rind=ind+2*(m-l+1);
            rec(rec,G,l,m,ind+1);rec(rec,G,m+1,r,rind); }
    };downwards(downwards,F,0,n-1,0);
    return R;
} fps eval_2(const fps&F,const fps&P){
    const int n=P.size();
    vector<fps> up(n*2-1);
    auto upwards=[&](auto rec,int l,int r,int ind)->void{
        if(l>=r){
            up[ind].F=vector<mint>({P[l],mint(-1)});
            internal::fft(up[ind].F,0);
        } else{ const int m=(l+r)/2,rind=ind+2*(m-l+1);
            rec(rec,l,m,ind+1);rec(rec,m+1,r,rind);
            vector<mint>fl=up[ind+1].F,fr=up[rind].F;
            internal::fft_doubling(fl);internal::fft_doubling(fr);
            while(fl.size()<fr.size())internal::fft_doubling(fl);
            while(fr.size()<fl.size())internal::fft_doubling(fr);
            rep(i,0,fl.size())fl[i]*=fr[i];
            up[ind].F=fl; }
    };upwards(upwards,0,n-1,0);
    for(auto&ac:up)internal::fft(ac.F,1),ac.trunc();
    fps R(n);
    auto downwards=[&](auto rec,fps G,int l,int r,int ind)->void{
        G%=up[ind]; if(l>=r)R[l]=G[0];
        else{ const int m=(l+r)/2,rind=ind+2*(m-l+1);
            rec(rec,G,l,m,ind+1);rec(rec,G,m+1,r,rind); }
    };downwards(downwards,F,0,n-1,0);
    return R;
}

vector<fps> calc_T(const fps&P){
    const int n=P.size();
    vector<fps> T(2*n-1);
    auto c_T=[&](auto rec,int l,int r,int ind)->void{
        if(l>=r)T[ind]={1,-P[l]};
        else{ const int m=(l+r)/2,rind=ind+2*(m-l+1);
            rec(rec,l,m,ind+1);rec(rec,m+1,r,rind);
            T[ind]=T[ind+1]*T[rind];
        }
    };c_T(c_T,0,n-1,0);
    return T;
}
inline fps transposed_brute(const fps&F,const fps&P){
    fps res(F.size(),0);
    rep(i,0,F.size())rep(j,0,P.size())res[i]+=P[j].pow(i)*F[j];
    return res;
}

fps transposed_1(const fps&F,const fps&P){
    const int n=P.size();
    vector<fps> T=calc_T(P),G(2*n-1);
    auto dyc=[&](auto rec,int l,int r,int ind)->void{
        if(l>=r)G[ind]={F[l]};
        else{ const int m=(l+r)/2,rind=ind+2*(m-l+1);
            rec(rec,l,m,ind+1);rec(rec,m+1,r,rind);
            G[ind]=G[ind+1]*T[rind]+G[rind]*T[ind+1];
        }
    }; dyc(dyc,0,n-1,0);
    return (G[0]*T[0].inv(n)).trunc(n,0);
}

fps eval_3(const fps&F,const fps&P){
    const int n=P.size(),k=max<int>(n,F.size());
    vector<fps> G(2*n-1),T=calc_T(P);

    fps R(n);
    auto dyc=[&](auto rec,int l,int r,int ind)->void{
        G[ind].trunc(r-l+1);
        if(l>=r)R[l]=G[ind][0];
        else{ const int m=(l+r)/2,rind=ind+2*(m-l+1);
            G[ind+1]=inner_product(G[ind],T[rind]);
            G[rind]=inner_product(G[ind],T[ind+1]);
            rec(rec,l,m,ind+1);rec(rec,m+1,r,rind);
        }
    };G[0]=inner_product(F,T[0].inv(k));
    dyc(dyc,0,n-1,0);
    return R;
}
fps eval_4(const fps&F,const fps&P){
    const int n=P.size(),k=max<int>(n,F.size());
    vector<fps> T=calc_T(P);

    fps R(n);
    auto dyc=[&](auto rec,fps G,int l,int r,int ind)->void{
        G.trunc(r-l+1); if(l>=r)R[l]=G[0];
        else{ const int m=(l+r)/2,rind=ind+2*(m-l+1);
            rec(rec,inner_product(G,T[rind ]),l  ,m,ind+1);
            rec(rec,inner_product(G,T[ind+1]),m+1,r,rind );
        }
    };dyc(dyc,inner_product(F,T[0].inv(k)),0,n-1,0);
    return R;
}
fps eval_5(const fps&F,const fps&P){
    const int n=P.size(),k=max<int>(n,F.size());
    vector<vector<mint>> T(2*n-1);
    auto c_T=[&](auto rec,int l,int r,int ind)->void{
        if(l>=r){ T[ind]={1,-P[l],0,0};
            internal::fft(T[ind],0);
        } else{ const int m=(l+r)/2,rind=ind+2*(m-l+1);
            rec(rec,l,m,ind+1);rec(rec,m+1,r,rind);
            vector<mint>&ac=T[ind];
            int oi;if(m-l+1<=r-m)ac=T[ind+1],oi=rind;else ac=T[rind],oi=ind+1;
            while(ac.size()<T[oi].size())internal::fft_doubling(ac);
            rep(i,0,ac.size())ac[i]*=T[oi][i];
            internal::fft_doubling(ac); }
    };c_T(c_T,0,n-1,0);
    // {
    //     auto oT=calc_T(P);rep(i,0,2*n-1){
    //         fps xd;xd.F=T[i];internal::fft(xd.F,1);
    //         debug(i,xd.F,oT[i].F);
    //         assert(xd==oT[i]);
    //     }
    // }
    auto t_mult=[&](fps G,const vector<mint>&Tf)->fps{
        G.F.resize(Tf.size(),mint(0));
        internal::transposed_fft(G.F,1);
        rep(i,0,Tf.size())G[i]*=Tf[i];
        internal::transposed_fft(G.F,0);
        return G;
    }; fps R(n);
    auto dyc=[&](auto rec,fps G,int l,int r,int ind)->void{
        G.trunc(r-l+1); if(l>=r)R[l]=G[0];
        else{ const int m=(l+r)/2,rind=ind+2*(m-l+1);
            rec(rec,t_mult(G,T[ind+1]),m+1,r,rind );
            rec(rec,t_mult(G,T[rind ]),l  ,m,ind+1);
        }
    };internal::fft(T[0],1);fps Tt;Tt.F=T[0];
    dyc(dyc,inner_product(F,Tt.inv(k)),0,n-1,0);
    return R;
}

inline fps multipoint_eval(const fps&F,const fps&P){return eval_5(F,P);}


void solve() {
	const int n=1<<10,m=1<<15;
    fps F;F.F=gen_vec<mint>(n);
    fps P;P.F=gen_vec<mint>(m);
    // F={1,2,1};P={1,2,3};
    // debug(F.F);
    // debug(P.F);
    // fps Rb=eval_brute(F,P);
    fps R1=eval_1(F,P); //assert(Rb==R1);
    fps R2=eval_2(F,P); assert(R1==R2);
    

    // fps Gb=transposed_brute(F,P);
    // fps G1=transposed_1(F,P); assert(Gb==G1);


    fps R3=eval_3(F,P);assert(R2==R3);
    fps R4=eval_4(F,P);assert(R3==R4);
    fps R5=eval_5(F,P);assert(R4==R5);

} int32_t main(){
	ios_base::sync_with_stdio(false);
    cin.tie(NULL);
	cout << setprecision(12) << fixed;
#ifdef OSVARP
    auto start = chrono::high_resolution_clock::now();
#endif

    int t = 100;
    rep(tm,1,t+1){
        cerr << "test ["<< tm << "/" << t << "]" << endl;
        solve();
    } cerr << "Terminamos bien!!!!"<<endl;

#ifdef OSVARP
    auto end = chrono::high_resolution_clock::now();
    struct rusage usage; getrusage(RUSAGE_SELF, &usage);
    cerr << "\n<Execution time: "
        << chrono::duration_cast<chrono::milliseconds>(end - start).count()
        << " ms>\n<Memory used: "
        << usage.ru_maxrss << " kilobytes>" << endl;
#endif
    return 0; }