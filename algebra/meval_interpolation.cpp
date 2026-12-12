/*Author: Oscar Vargas Pabon

multipoint evaluation in $O(n\log^2 n)$. Notice Chirp-Z transform can do
	multipoint-eval on points $1,z,z^2,\ldots z^n$ in $O(n\log n)$.

Interpolation pending
*/
// https://judge.yosupo.jp/submission/423399  _ _ _ 1465ms
fps multipoint_eval_slow(const fps&F,const fps&P){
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
}

//https://judge.yosupo.jp/submission/423401  _ _ _ _ _ 722ms
fps multipoint_eval(const fps&F,const fps&P){
    const int n=P.size();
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
    dyc(dyc,inner_product(F,Tt.inv(n)),0,n-1,0);
    return R;
}