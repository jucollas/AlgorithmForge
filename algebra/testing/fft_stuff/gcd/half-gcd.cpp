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

auto seed=std::chrono::steady_clock::now().time_since_epoch().count();
// auto seed=115654684;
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
namespace V1{
    // 'array<fps,4> x' represents the 2X2 matrix by
//  x[0] x[1]
//  x[2] x[3]
inline array<fps,4> a_mult(const array<fps,4>&A,const array<fps,4>&B){
    // A*B ; probably can optimize this like a lot
    return {A[0]*B[0]+A[1]*B[2],A[0]*B[1]+A[1]*B[3],
            A[2]*B[0]+A[3]*B[2],A[2]*B[1]+A[3]*B[3]};
} array<fps,4> e_half_gcd(fps R0,fps R1){
    R0.trunc();R1.trunc();
    assert(R0.size()>=R1.size());
    int d=(R0.size()+1)/2; if(R1.size()<d||R1==fps({0}))//I
        return {fps({1}),fps({0}),
                fps({0}),fps({1})};
    auto M=e_half_gcd(R0>>d,R1>>d);
    tie(R0,R1)=make_pair(R0*M[0]+R1*M[1],R0*M[2]+R1*M[3]);
    R0.trunc();R1.trunc();
    if(R1.size()<d||R1==fps({0}))return M;
    fps q=R0.euc_div(R1);
    tie(R0,R1)=make_pair(R1,(R0-q*R1).trunc());
    M=a_mult({fps({0}),fps({1}),
              fps({1}),    -q  },M);
    d=2*d-R1.size(); if(R1.size()<d||R1==fps({0}))return M;
    return a_mult(e_half_gcd(R0>>d,R1>>d),M);
} tuple<fps,fps,fps> half_gcd(fps R0,fps R1){
    R0.trunc();R1.trunc();
    bool sw=0;if(R0.size()<R1.size())swap(R0,R1),sw=1;
    array<fps,4> M={
        fps({1}),fps({0}),
        fps({0}),fps({1})
    }; while(R1!=fps({0})){
        if(R1.size()*2>R0.size()){
            auto Mo=e_half_gcd(R0,R1);
            tie(R0,R1)=make_pair(R0*Mo[0]+R1*Mo[1],R0*Mo[2]+R1*Mo[3]);
            R0.trunc();R1.trunc(); M=a_mult(Mo,M);
        } else { fps q=R0.euc_div(R1);
            M=a_mult({
                fps({0}),fps({1}),
                fps({1}),    -q
            },M); tie(R0,R1)=make_pair(R1,(R0-q*R1).trunc());
        }// M[0]*R0+M[1]*R1=GCD(R0,R1)
    }R0.trunc(); const mint p=R0.F.back().inv();
    if(sw)swap(M[0],M[1]);
    return {M[0].trunc()*p,M[1].trunc()*p,R0*p}; }
}
namespace V2{
// 'array<vector<mint>,4> x' represents the 2X2 matrix by
//  x[0] x[1]
//  x[2] x[3]
template<typename tint>struct gcd_mat{
    std::array<std::vector<tint>,4> x;int len;// len is the max degree
    gcd_mat()=default;
    gcd_mat(const std::array<std::vector<tint>,4>&xx,int ln):x(xx),len(ln){};
    inline void fft_double(){
        for(int i=0;i<4;++i)internal::fft_doubling<tint>(x[i]);
    } gcd_mat operator*(gcd_mat&o){
        const int nlen=len+o.len;
        while(  x[0].size()<=nlen||x[0].size()<o.x[0].size())  fft_double();
        while(o.x[0].size()<=nlen||o.x[0].size()<x[0].size())o.fft_double();
        const int n=x[0].size();
        
        rep(i,0,4)assert(x[i].size()==o.x[i].size()&&x[i].size()==n);
        FormalPowerSeries<tint>m0,m1,m2,m3;
        m0.F=x[0];m1.F=x[1];m2.F=x[2];m3.F=x[3];
        internal::fft<tint>(m0.F,1);
        internal::fft<tint>(m1.F,1);
        internal::fft<tint>(m2.F,1);
        internal::fft<tint>(m3.F,1);
        FormalPowerSeries<tint>o0,o1,o2,o3;
        o0.F=o.x[0];o1.F=o.x[1];o2.F=o.x[2];o3.F=o.x[3];
        internal::fft<tint>(o0.F,1);
        internal::fft<tint>(o1.F,1);
        internal::fft<tint>(o2.F,1);
        internal::fft<tint>(o3.F,1);


        std::array<std::vector<tint>,4> nx={
            std::vector<tint>(n),std::vector<tint>(n),
            std::vector<tint>(n),std::vector<tint>(n)
        };for(int i=0;i<n;++i){
            nx[0][i]=x[0][i]*o.x[0][i]+x[1][i]*o.x[2][i];
            nx[1][i]=x[0][i]*o.x[1][i]+x[1][i]*o.x[3][i];
            nx[2][i]=x[2][i]*o.x[0][i]+x[3][i]*o.x[2][i];
            nx[3][i]=x[2][i]*o.x[1][i]+x[3][i]*o.x[3][i];
        }

        auto n0=m0*o0+m1*o2;
        auto n1=m0*o1+m1*o3;
        auto n2=m2*o0+m3*o2;
        auto n3=m2*o1+m3*o3;
        n0.F.resize(n,0);internal::fft<tint>(n0.F,0);
        n1.F.resize(n,0);internal::fft<tint>(n1.F,0);
        n2.F.resize(n,0);internal::fft<tint>(n2.F,0);
        n3.F.resize(n,0);internal::fft<tint>(n3.F,0);
        assert(n0==nx[0]);
        assert(n1==nx[1]);
        assert(n2==nx[2]);
        assert(n3==nx[3]);

        return gcd_mat(nx,nlen);
    }pair<FormalPowerSeries<tint>,FormalPowerSeries<tint>>apply(
            FormalPowerSeries<tint>R0,FormalPowerSeries<tint>R1){
        std::vector<tint>&r0=R0.F,&r1=R1.F;
        const int n=std::max<int>(x[0].size(),1<<(ilog2(int(r0.size())-1)+1));
        // debug(r0.size(),r1.size(),n);
        FormalPowerSeries<tint>m0,m1,m2,m3;
        m0.F=x[0];m1.F=x[1];m2.F=x[2];m3.F=x[3];
        internal::fft<tint>(m0.F,1);
        internal::fft<tint>(m1.F,1);
        internal::fft<tint>(m2.F,1);
        internal::fft<tint>(m3.F,1);
        auto l0=R0,l1=R1;

        r0.resize(n,tint(0)); internal::fft<tint>(r0,0);
        r1.resize(n,tint(0)); internal::fft<tint>(r1,0);
        while(x[0].size()<n)fft_double();
        for(int i=0;i<n;++i){
            std::tie(r0[i],r1[i])=std::make_pair(x[0][i]*r0[i]+x[1][i]*r1[i],
                                                 x[2][i]*r0[i]+x[3][i]*r1[i]);
        }internal::fft<tint>(r0,1);internal::fft<tint>(r1,1);
        tie(l0,l1)=make_pair(
            (m0*l0+m1*l1).trunc(),
            (m2*l0+m3*l1).trunc()
            );
        assert(l0==R0);
        assert(l1==R1);
        return std::make_pair(R0.trunc(),R1.trunc());
    }
};template<typename tint> gcd_mat<tint> e_half_gcd(
        FormalPowerSeries<tint>R0,FormalPowerSeries<tint>R1){
    // debug("i_am_here",R0.F,R1.F);
    R0.trunc();R1.trunc();
    assert(R0.size()>=R1.size());
    // debug("i_am_here",R0.F,R1.F);
    int d=(R0.size()+1)/2; auto out_cnd=[&]()->bool{
        return R1.size()<d||R1==FormalPowerSeries<tint>({0});
    }; if(out_cnd()) return gcd_mat<tint>( //I
               {std::vector<tint>(1,1),std::vector<tint>(1,0),
                std::vector<tint>(1,0),std::vector<tint>(1,1)},0);
    // debug("ehalf",R0.F,R1.F,d);
    auto x=R0>>d,y=R1>>d;
    // debug("???",x.F,y.F);
    gcd_mat<tint> M=e_half_gcd(x,y);
    // debug("finishes",R0.F,R1.F,d);
    std::tie(R0,R1)=M.apply(R0,R1); if(out_cnd())return M; {
        // debug("error_here?",R0.F,R1.F,d);
        FormalPowerSeries<tint> q=-R0.euc_div(R1);
        // debug("error_here?",R0.F,R1.F,d);
        const int qn=q.size(),qe=1<<(ilog2(qn-1)+1);
        auto qq=q;
        q.F.resize(qe,tint(0)); internal::fft(q.F,tint(0));


        // std::vector<tint>xd(qe,tint(1)),xxd(qe,tint(0));xxd[0]=1;
        // internal::fft(xxd,0);
        // debug(xd,xxd);
        // for(int i=0;i<qe;++i)assert(xd[i]==xxd[i]);


        gcd_mat<tint> Mq({
            std::vector<tint>(qe,tint(0)),std::vector<tint>(qe,tint(1)),
            std::vector<tint>(qe,tint(1)),              q.F
        },qn);
        auto rr=(R0+qq*R1).trunc();
        std::tie(R0,R1)=Mq.apply(R0,R1);
        // debug("finds",R0.F,R1.F);   
        // debug(rr.F,R1.F);
        assert(rr==R1);
        M=Mq*M;
    } d=2*d-R1.size(); if(out_cnd())return M;
    // debug("ehalf2",R0.F,R1.F);
    return e_half_gcd(R0>>d,R1>>d)*M;
} template<typename tint> std::array<FormalPowerSeries<tint>,3> half_gcd(
                    FormalPowerSeries<tint>R0,FormalPowerSeries<tint>R1){
    R0.trunc();R1.trunc();
    bool sw=0;if(R0.size()<R1.size())swap(R0,R1),sw=1;
    // debug("started",R0.size(),R1.size());
    gcd_mat<tint> M({
        std::vector<tint>(1,tint(1)),std::vector<tint>(1,tint(0)),
        std::vector<tint>(1,tint(0)),std::vector<tint>(1,tint(1))
    },0); while(R1!=FormalPowerSeries<tint>({tint(0)})){
        // debug("here",R0.F,R1.F);
        if(R1.size()*2>R0.size()){
            gcd_mat<tint> Mo=e_half_gcd(R0,R1);
            std::tie(R0,R1)=Mo.apply(R0,R1); M=Mo*M;
        } else { FormalPowerSeries<tint> q=-R0.euc_div(R1);
            const int qn=q.size(),qe=1<<(ilog2(qn-1)+1);
            q.F.resize(qe,tint(0));internal::fft<tint>(q.F,0);
            gcd_mat<tint> Mo({
                std::vector<tint>(qe,tint(0)),std::vector<tint>(qe,tint(1)),
                std::vector<tint>(qe,tint(1)),              q.F
            },qn);
            std::tie(R0,R1)=Mo.apply(R0,R1);
            M=Mo*M;
        }// M[0]*R0+M[1]*R1=GCD(R0,R1)
    }// R0* and R1* are the original polynomials
    // R0*S+R1*T=gcd(R0*,R1*) and gcd(R0*,R1*) is monic
    R0.trunc(); const mint p=R0.F.back().inv();
    FormalPowerSeries<tint> S,T;S.F=M.x[0],T.F=M.x[1];
    internal::fft<tint>(S.F,1);internal::fft<tint>(T.F,1);
    std::array<FormalPowerSeries<tint>,3>res={
        S.trunc()*p,T.trunc()*p,R0*p
    }; if(sw)swap(res[0],res[1]);
    return res; }

}//namespace V2
namespace V3{
template<typename tint>struct gcd_mat{
    std::array<std::vector<tint>,4> x;int deg;// deg is the max degree
    gcd_mat()=default;
    gcd_mat(const std::array<std::vector<tint>,4>&xx,int ln):x(xx),deg(ln){};
    inline void fft_double(){
        for(int i=0;i<4;++i)internal::fft_doubling<tint>(x[i]);
    } gcd_mat<tint>&combine(gcd_mat&o){ deg+=o.deg;
        // o * this
        while(  x[0].size()<=deg)  fft_double();
        while(o.x[0].size()<=deg)o.fft_double();

        FormalPowerSeries<tint> x0,x1,x2,x3;
        x0.F=x[0];x1.F=x[1];x2.F=x[2];x3.F=x[3];
        internal::fft<tint>(x0.F,1);
        internal::fft<tint>(x1.F,1);
        internal::fft<tint>(x2.F,1);
        internal::fft<tint>(x3.F,1);

        FormalPowerSeries<tint> o0,o1,o2,o3;
        o0.F=o.x[0];o1.F=o.x[1];o2.F=o.x[2];o3.F=o.x[3];
        internal::fft<tint>(o0.F,1);
        internal::fft<tint>(o1.F,1);
        internal::fft<tint>(o2.F,1);
        internal::fft<tint>(o3.F,1);

        for(int i=0;i<x[0].size();++i){
            std::tie(x[0][i],x[2][i])=std::make_pair(
                o.x[0][i]*x[0][i]+o.x[1][i]*x[2][i],
                o.x[2][i]*x[0][i]+o.x[3][i]*x[2][i]);
            std::tie(x[1][i],x[3][i])=std::make_pair(
                o.x[0][i]*x[1][i]+o.x[1][i]*x[3][i],
                o.x[2][i]*x[1][i]+o.x[3][i]*x[3][i]);
        }

        auto n0=(o0*x0+o1*x2).trunc();
        auto n1=(o0*x1+o1*x3).trunc();
        auto n2=(o2*x0+o3*x2).trunc();
        auto n3=(o2*x1+o3*x3).trunc();
        rep(i,0,4)assert(x[i].size()==x[0].size());
        assert(n0.size()<=x[0].size());
        assert(n1.size()<=x[1].size());
        assert(n2.size()<=x[2].size());
        assert(n3.size()<=x[3].size());
        n0.F.resize(x[0].size(),0);internal::fft<tint>(n0.F,0);
        n1.F.resize(x[0].size(),0);internal::fft<tint>(n1.F,0);
        n2.F.resize(x[0].size(),0);internal::fft<tint>(n2.F,0);
        n3.F.resize(x[0].size(),0);internal::fft<tint>(n3.F,0);

        assert(x[0]==n0.F);
        assert(x[1]==n1.F);
        assert(x[2]==n2.F);
        assert(x[3]==n3.F);

        return *this;
    } gcd_mat<tint>&combine_q(FormalPowerSeries<tint>Q){
        gcd_mat<tint> ot(x,deg);
        int qe=1<<(ilog2(Q.size()-1)+1);
        gcd_mat<tint> oq({
            vector<tint>(qe,0),vector<tint>(qe,1),
            vector<tint>(qe,1),vector<tint>(qe,1)
        },Q.size()-1 );oq.x[3]=Q.F;
        oq.x[3].resize(qe,0);rep(i,0,qe)oq.x[3][i]=-oq.x[3][i];
        internal::fft<tint>(oq.x[3],0);
        ot.combine(oq);

        deg+=Q.size()-1;
        // ++deg;
        while(x[0].size()<=deg)fft_double();
        const int n=x[0].size(); vector<tint>&q=Q.F;
        q.resize(n,tint(0)); internal::fft<tint>(q,0);
        // | 0  1 | | a b |  = |   c    d  |
        // | 1 -q | | c d |  = | a-qc b-qd |
        for(int i=0;i<n;++i){
            std::tie(x[0][i],x[2][i])=std::make_pair(
                x[2][i]             ,
                x[0][i]-q[i]*x[2][i]);
            std::tie(x[1][i],x[3][i])=std::make_pair(
                x[3][i]             ,
                x[1][i]-q[i]*x[3][i]);
        }
        rep(i,0,4)assert(x[i]==ot.x[i]);

        return *this;
    } void apply(FormalPowerSeries<tint>&R0,FormalPowerSeries<tint>&R1)const{
        // Does M*(R0,R1) ; notice it does it in-place
        FormalPowerSeries<tint> x0,x1,x2,x3;
        x0.F=x[0];x1.F=x[1];x2.F=x[2];x3.F=x[3];
        internal::fft<tint>(x0.F,1);
        internal::fft<tint>(x1.F,1);
        internal::fft<tint>(x2.F,1);
        internal::fft<tint>(x3.F,1);
        auto o0=(x0*R0+x1*R1).trunc();
        auto o1=(x2*R0+x3*R1).trunc();
        const int off=1;
        std::vector<tint>&r0=R0.F,&r1=R1.F; if(x[0].size()>=off*R0.size()){
            // debug("cas1");
            const int n=x[0].size();
            r0.resize(n,tint(0)); internal::fft<tint>(r0,0);
            r1.resize(n,tint(0)); internal::fft<tint>(r1,0);
            for(int i=0;i<n;++i)std::tie(r0[i],r1[i])=std::make_pair(
                                        x[0][i]*r0[i]+x[1][i]*r1[i],
                                        x[2][i]*r0[i]+x[3][i]*r1[i]);
        }else { std::array<std::vector<tint>,4> y=x;
            while(y[0].size()<off*R0.size())for(int i=0;i<4;++i)
                internal::fft_doubling<tint>(y[i]);
            const int n=y[0].size();
            x3.trunc();
            //debug(x3.F);
            // debug(r0);
            // debug(r1);
            // debug(n);
            x3.F.resize(n,0);internal::fft<tint>(x3.F,0);
            // debug(x3.F);
            // debug(y[3]);

            r0.resize(n,tint(0)); internal::fft<tint>(r0,0);
            r1.resize(n,tint(0)); internal::fft<tint>(r1,0);
            for(int i=0;i<n;++i)std::tie(r0[i],r1[i])=std::make_pair(
                                        y[0][i]*r0[i]+y[1][i]*r1[i],
                                        y[2][i]*r0[i]+y[3][i]*r1[i]);
        } internal::fft<tint>(r0,1);R0.trunc();
          internal::fft<tint>(r1,1);R1.trunc();
        // debug(R0.F,o0.F);
        // debug(R1.F,o1.F);
        assert(R0==o0);
        assert(R1==o1);
      }
};template<typename tint> gcd_mat<tint> e_half_gcd(
        FormalPowerSeries<tint>R0,FormalPowerSeries<tint>R1){
    R0.trunc();R1.trunc();
    assert(R0.size()>=R1.size());
    int d=(R0.size()+1)/2; auto out_cnd=[&]()->bool{
        return R1.size()<d||R1==FormalPowerSeries<tint>({0});
    }; if(out_cnd()) return gcd_mat<tint>( //I
               {std::vector<tint>(1,1),std::vector<tint>(1,0),
                std::vector<tint>(1,0),std::vector<tint>(1,1)},0);
    gcd_mat<tint> M=e_half_gcd(R0>>d,R1>>d);
    int init=R0.size();
    M.apply(R0,R1); if(out_cnd())return M;
    // debug("ar",R0.size(),R1.size(),M.deg,init,d);
    FormalPowerSeries<tint> q=R0.euc_div(R1);
    // debug(R0.F,R1.F);
    // debug(q.F);
    M.combine_q(q);

    gcd_mat<tint> xd( //I
               {std::vector<tint>(1,1),std::vector<tint>(1,0),
                std::vector<tint>(1,0),std::vector<tint>(1,1)},0);
    xd.combine_q(q);
    auto r0=R0,r1=R1;xd.apply(r0,r1);
    std::tie(R0,R1)=std::make_pair(R1,(R0-q*R1).trunc());
    // rep(i,0,4){
    //     internal::fft<tint>(xd.x[i],1);
    //     debug("xd.x[i]",i,xd.x[i]);
    // }
    // debug(r0.F,r1.F);
    // debug(R0.F,R1.F);
    // debug(q.F,(-q).F);

    // debug(R0.size(),R1.size(),q.size());

    assert(r0==R0);
    assert(r1==R1);

    d=2*d-R1.size(); if(out_cnd())return M;
    gcd_mat<tint> Mo=e_half_gcd(R0>>d,R1>>d);
    return M.combine(Mo);
} template<typename tint> std::array<FormalPowerSeries<tint>,3> half_gcd(
                    FormalPowerSeries<tint>R0,FormalPowerSeries<tint>R1){
    R0.trunc();R1.trunc();
    bool sw=0;if(R0.size()<R1.size())swap(R0,R1),sw=1;
    gcd_mat<tint> M({
        std::vector<tint>(1,tint(1)),std::vector<tint>(1,tint(0)),
        std::vector<tint>(1,tint(0)),std::vector<tint>(1,tint(1))
    },0); while(R1!=FormalPowerSeries<tint>({tint(0)})){
        if(R1.size()*2>R0.size()){
            // debug("here",R0.size(),R1.size());
            gcd_mat<tint> Mo=e_half_gcd(R0,R1);
            Mo.apply(R0,R1);M.combine(Mo);
            // debug("out",Mo.deg,R0.size(),R1.size());
            // rep(i,0,4){
            //     internal::fft<tint>(Mo.x[i],1);
            //     debug("Mo",i,Mo.x[i]);
            // }
        } else { FormalPowerSeries<tint> q=R0.euc_div(R1);
            std::tie(R0,R1)=std::make_pair(R1,(R0-q*R1).trunc());
            M.combine_q(q); }
        // debug(R0.size(),R1.size(),M.deg);
        // exit(0);
    }// r0 and r1 are the original polynomials
    // r0*S+r1*T=gcd(r0,r1) and gcd(r0,r1) is monic
    R0.trunc(); const mint p=R0.F.back().inv();
    FormalPowerSeries<tint> S,T;S.F=M.x[0],T.F=M.x[1];
    internal::fft<tint>(S.F,1);internal::fft<tint>(T.F,1);
    std::array<FormalPowerSeries<tint>,3>res={
        S.trunc()*p,T.trunc()*p,R0*p
    }; if(sw)swap(res[0],res[1]);
    return res; }
}// namespace V3
void solve() {
    // auto xd=a_mult({fps({1}),fps({0}),
    //             fps({0}),fps({1})},{fps({1}),fps({0}),
    //             fps({0}),fps({1})});
    const int n=400,m=60;
	fps S=r_fps(m),F=S*r_fps(n),G=S*r_fps(n);

    fps gc1=brute_gcd(F,G);gc1.trunc();gc1*=gc1.F.back().inv();
    // debug("gc2???");
    fps gc2=get<2>(V1::half_gcd(F,G)) ;gc2.trunc();gc2*=gc2.F.back().inv();
    // debug(F.F); debug(G.F);
    // debug(gc1.F); debug(gc2.F);
    // debug((F%gc1).F,(G%gc1).F); debug((F%gc2).F,(G%gc2).F);
    assert(gc1==gc2);
    // debug("before_gc3");
    fps gc3=V2::half_gcd<mint>(F,G)[2] ;gc3.trunc();gc3*=gc3.F.back().inv();

    assert(gc2==gc3);
    fps gc4=V3::half_gcd<mint>(F,G)[2] ;

    assert(gc3==gc4);

    
    

} int32_t main(){
	ios_base::sync_with_stdio(false);
    cin.tie(NULL);
	cout << setprecision(12) << fixed;
#ifdef OSVARP
    auto start = chrono::high_resolution_clock::now();
#endif

    int t = 1000;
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