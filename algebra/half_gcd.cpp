/* Author: Oscar Vargas Pabon
Works in $O(M(n)\log n)$ for $M(n)$ the time to 
    multiplicate. Gcd for polynomials xd
*/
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