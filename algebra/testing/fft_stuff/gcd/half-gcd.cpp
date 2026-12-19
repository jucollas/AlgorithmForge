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

// auto seed=std::chrono::steady_clock::now().time_since_epoch().count();
auto seed=115654684;
std::mt19937_64 rng_64( seed );
constexpr int ilog2( int num ) { return num<=0?-1:8*sizeof(int) - __builtin_clz( num ) - 1; }
template<typename tpow,typename texp=int64_t> constexpr tpow mpow(tpow x,uint64_t e,tpow m){tpow res=1;while(e){if(e&1)res=(texp(res)*x)%m;e>>=1;x=(texp(x)*x)%m;}return res;}

const int mod=998244353;
#include "../../../modulo_int.cpp"
#include "../../../formalPowerSeries.cpp"

inline vector<mint> r_vec(int n){
    vector<mint> res(n);for(auto&ac:res)ac=rng_64();
    return res;
}inline fps r_fps(int n){fps F;F.F=r_vec(n);
    if(F.F.back()==0)F.F.back()=1; return F;
}fps brute_gcd(const fps&R0,const fps&R1){
    if(R1==fps({0}))return R0;//$O(nM(n))$
    return brute_gcd(R1,R0%R1);
}

// 'array<fps,4> x' represents the 2X2 matrix by
//  x[0] x[1]
//  x[2] x[3]
inline array<fps,4> a_mult(const array<fps,4>&A,const array<fps,4>&B){
    // A*B ; probably can optimize this like a lot
    return {A[0]*B[0]+A[1]*B[2],A[0]*B[1]+A[1]*B[3],
            A[2]*B[0]+A[3]*B[2],A[2]*B[1]+A[3]*B[3]};
} array<fps,4> e_half_gcd(fps R0,fps R1){
    R0.trunc();R1.trunc();
    // debug("enter_e",R0.F,R1.F);
    assert(R0.size()>=R1.size());
    int d=(R0.size()+1)/2; if(R1.size()<d||R1==fps({0}))//I
        return {fps({1}),fps({0}),
                fps({0}),fps({1})};
    assert(R1.size()>=d);
    assert(R0.size()>=d);
    auto M=e_half_gcd(R0>>d,R1>>d);
    // debug("startging here");
    tie(R0,R1)=make_pair(R0*M[0]+R1*M[1],R0*M[2]+R1*M[3]);
    R0.trunc();R1.trunc();
    if(R1.size()<d)return M;
    assert(R0.size()>=R1.size());
    // debug("enter_euclid");
    fps q=R0.euc_div(R1);
    // debug("outf_euclid");
    tie(R0,R1)=make_pair(R1,R0-q*R1);
    M=a_mult({fps({0}),fps({1}),
              fps({1}),    -q  },M);
    d=2*d-R1.size(); if(R1.size()<d)return M;
    // debug("???");
    return a_mult(e_half_gcd(R0>>d,R1>>d),M);
} fps half_gcd(fps R0,fps R1){
    R0.trunc();R1.trunc();
    if(R0.size()<R1.size())swap(R0,R1);
    while(R1!=fps({0})){
        if(R1.size()*2>R0.size()){
            // debug("here",R0.F,R1.F);
            auto M=e_half_gcd(R0,R1);
            // debug("lol",M[0].F,M[1].F,M[2].F,M[3].F);
            tie(R0,R1)=make_pair(R0*M[0]+R1*M[1],R0*M[2]+R1*M[3]);
            R0.trunc();R1.trunc();
        } else tie(R0,R1)=make_pair(R1,R0%R1);
    }return R0;
}

void solve() {
    // auto xd=a_mult({fps({1}),fps({0}),
    //             fps({0}),fps({1})},{fps({1}),fps({0}),
    //             fps({0}),fps({1})});
    const int n=500,m=77;
	fps S=r_fps(m),F=S*r_fps(n),G=S*r_fps(n);

    fps gc1=brute_gcd(F,G);gc1.trunc();gc1*=gc1.F.back().inv();
    fps gc2=half_gcd(F,G) ;gc2.trunc();gc2*=gc2.F.back().inv();

    // debug(F.F); debug(G.F);
    // debug(gc1.F); debug(gc2.F);
    // debug((F%gc1).F,(G%gc1).F); debug((F%gc2).F,(G%gc2).F);

    assert(gc1==gc2);

} int32_t main(){
	ios_base::sync_with_stdio(false);
    cin.tie(NULL);
	cout << setprecision(12) << fixed;
#ifdef OSVARP
    auto start = chrono::high_resolution_clock::now();
#endif

    int t = 10000;
    for(int i=1;i<=t;++i){
        if(i%10==0)cout << "vamos por ["<<i<<"/"<<t<<"]"<<endl;
        solve();
    } cout << "Estamos guchi"<<endl;

#ifdef OSVARP
    auto end = chrono::high_resolution_clock::now();
    struct rusage usage; getrusage(RUSAGE_SELF, &usage);
    cerr << "\n<Execution time: "
        << chrono::duration_cast<chrono::milliseconds>(end - start).count()
        << " ms>\n<Memory used: "
        << usage.ru_maxrss << " kilobytes>" << endl;
#endif
    return 0; }