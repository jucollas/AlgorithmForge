/* Author: Oscar Vargas Pabon
Works in $O(M(n)\log n)$ for $M(n)$ the time to 
    multiplicate. Gcd for polynomials xd
*/
namespace unoptimized{
//https://judge.yosupo.jp/submission/425579 ____ 1424 ms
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
} // OPTIMIZED
// https://judge.yosupo.jp/submission/425851 _____ 631 ms
template<typename tint>struct gcd_mat{
    std::array<std::vector<tint>,4> x;int deg;// deg is the max degree
    gcd_mat()=default;
    gcd_mat(const std::array<std::vector<tint>,4>&xx,int ln):x(xx),deg(ln){};
    inline void fft_double(){
        for(int i=0;i<4;++i)internal::fft_doubling<tint>(x[i]);
    } gcd_mat<tint>&combine(gcd_mat&o){
        deg+=o.deg; // o * this
        while(  x[0].size()<=deg)  fft_double(); 
        while(o.x[0].size()<=deg)o.fft_double();
        for(int i=0;i<x[0].size();++i){
            std::tie(x[0][i],x[2][i])=std::make_pair(
                o.x[0][i]*x[0][i]+o.x[1][i]*x[2][i],
                o.x[2][i]*x[0][i]+o.x[3][i]*x[2][i]);
            std::tie(x[1][i],x[3][i])=std::make_pair(
                o.x[0][i]*x[1][i]+o.x[1][i]*x[3][i],
                o.x[2][i]*x[1][i]+o.x[3][i]*x[3][i]);
        } return *this;
    } gcd_mat<tint>&combine_q(FormalPowerSeries<tint>Q){
        deg+=Q.size()-1; while(x[0].size()<=deg)fft_double();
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
        } return *this;
    } void apply(FormalPowerSeries<tint>&R0,FormalPowerSeries<tint>&R1)const{
        // Does M*(R0,R1) ; notice it does it in-place
        std::vector<tint>&r0=R0.F,&r1=R1.F; if(x[0].size()>=R0.size()){
            const int n=x[0].size();
            r0.resize(n,tint(0)); internal::fft<tint>(r0,0);
            r1.resize(n,tint(0)); internal::fft<tint>(r1,0);
            for(int i=0;i<n;++i)std::tie(r0[i],r1[i])=std::make_pair(
                                        x[0][i]*r0[i]+x[1][i]*r1[i],
                                        x[2][i]*r0[i]+x[3][i]*r1[i]);
        }else { std::array<std::vector<tint>,4> y=x;
            while(y[0].size()<R0.size())for(int i=0;i<4;++i)
                internal::fft_doubling<tint>(y[i]);
            const int n=y[0].size();
            r0.resize(n,tint(0)); internal::fft<tint>(r0,0);
            r1.resize(n,tint(0)); internal::fft<tint>(r1,0);
            for(int i=0;i<n;++i)std::tie(r0[i],r1[i])=std::make_pair(
                                        y[0][i]*r0[i]+y[1][i]*r1[i],
                                        y[2][i]*r0[i]+y[3][i]*r1[i]);
        } internal::fft<tint>(r0,1);R0.trunc();
          internal::fft<tint>(r1,1);R1.trunc(); }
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
    M.apply(R0,R1); if(out_cnd())return M;
    FormalPowerSeries<tint> q=R0.euc_div(R1); M.combine_q(q);
    std::tie(R0,R1)=std::make_pair(R1,(R0-q*R1).trunc());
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
            gcd_mat<tint> Mo=e_half_gcd(R0,R1);
            Mo.apply(R0,R1);M.combine(Mo);
        } else { FormalPowerSeries<tint> q=R0.euc_div(R1);
            std::tie(R0,R1)=std::make_pair(R1,(R0-q*R1).trunc());
            M.combine_q(q); }
    }// r0 and r1 are the original polynomials
    // r0*S+r1*T=gcd(r0,r1) and gcd(r0,r1) is monic
    R0.trunc(); const mint p=R0.F.back().inv();
    FormalPowerSeries<tint> S,T;S.F=M.x[0],T.F=M.x[1];
    internal::fft<tint>(S.F,1);internal::fft<tint>(T.F,1);
    std::array<FormalPowerSeries<tint>,3>res={
        S.trunc()*p,T.trunc()*p,R0*p
    }; if(sw)swap(res[0],res[1]);
    return res; }