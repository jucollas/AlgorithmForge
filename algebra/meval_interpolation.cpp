/*Author: Oscar Vargas Pabon

multipoint evaluation in $O(n\log^2 n)$. Notice Chirp-Z transform can do
	multipoint-eval on points $1,z,z^2,\ldots z^n$ in $O(n\log n)$.
Interpolation works in the same $O(n\log^2 n)$. Similarly, there
    are situations where it can be sped up a little? */ 
//multip-eval  -> https://judge.yosupo.jp/submission/423399 ______ 1465 ms
//interpolation-> https://judge.yosupo.jp/submission/423567 ______ 2219 ms
vector<fps> calc_T(const fps&P,bool tp){
    const int n=P.size(); vector<fps> T(n*2-1);
    auto c_T=[&](auto rec,int l,int r,int ind)->void{
        if(l>=r)T[ind]={tp?P[l]:-P[l],tp?mint(-1):mint(1)};
        else{ const int m=(l+r)/2,rind=ind+2*(m-l+1);
            rec(rec,l,m,ind+1);rec(rec,m+1,r,rind);
            T[ind]=T[ind+1]*T[rind]; }
    };c_T(c_T,0,n-1,0); return T;
} fps multipoint_eval(const fps&F,const fps&P){
    const int n=P.size(); vector<fps> T=calc_T(P,1); fps R(n);
    auto dyc=[&](auto rec,fps G,int l,int r,int ind)->void{
        G%=T[ind]; if(l>=r)R[l]=G[0];
        else{ const int m=(l+r)/2,rind=ind+2*(m-l+1);
            rec(rec,G,l,m,ind+1);rec(rec,G,m+1,r,rind); }
    };dyc(dyc,F,0,n-1,0); return R; }
fps interpolation(const fps&X,const fps&Y){
    const int n=X.size();assert(Y.size()==n);
    vector<fps> T=calc_T(X,0);fps G=multipoint_eval(T[0].deriv(),X);
    auto dyc=[&](auto rec,int l,int r,int ind)->fps{
        if(l>=r)return {Y[l]/G[l]};
        const int m=(l+r)/2,rind=ind+2*(m-l+1);
        return rec(rec,l,m,ind+1)*T[rind]+rec(rec,m+1,r,rind)*T[ind+1];
    };return dyc(dyc,0,n-1,0); }


//multip-eval  -> https://judge.yosupo.jp/submission/423559 _____ 726  ms
//interpolation-> https://judge.yosupo.jp/submission/423566 _____ 1119 ms
vector<vector<mint>> calc_T(const fps&P,bool tp){
    const int n=P.size(); vector<vector<mint>> T(2*n-1);
    auto c_T=[&](auto rec,int l,int r,int ind)->void{
        if(l>=r){ T[ind]={tp?mint(1):-P[l],tp?-P[l]:mint(1)};
            internal::fft(T[ind],0);
        }else{ const int m=(l+r)/2,rind=ind+2*(m-l+1);
            rec(rec,l  ,m,ind+1);internal::fft_doubling(T[ind+1]);
            rec(rec,m+1,r,rind );internal::fft_doubling(T[rind ]);
            vector<mint>&ac=T[ind];
            int oi;if(m-l+1<=r-m)ac=T[ind+1],oi=rind;else ac=T[rind],oi=ind+1;
            while(ac.size()<T[oi].size())internal::fft_doubling(ac);
            rep(i,0,ac.size())ac[i]*=T[oi][i]; }
    };c_T(c_T,0,n-1,0); return T;
} fps multipoint_eval(const fps&F,const fps&P){
    const int n=P.size(),k=max<int>(n,F.size());
    vector<vector<mint>> T=calc_T(P,1);
    auto t_mult=[&](fps G,const vector<mint>&Tf)->fps{
        G.F.resize(Tf.size(),mint(0));
        internal::transposed_fft(G.F,1);
        rep(i,0,Tf.size())G[i]*=Tf[i];
        internal::transposed_fft(G.F,0);
        return G;
    }; fps R(n);
    auto dyc=[&](auto rec,fps G,int l,int r,int ind)->void{
        G.trunc(T[ind].size()/2); if(l>=r)R[l]=G[0];
        else{ const int m=(l+r)/2,rind=ind+2*(m-l+1);
            rec(rec,t_mult(G,T[ind+1]),m+1,r,rind );
            rec(rec,t_mult(G,T[rind ]),l  ,m,ind+1); }
    };internal::fft(T[0],1);fps Tt;Tt.F=T[0];Tt.trunc(n+1);
    dyc(dyc,inner_product(F,Tt.inv(k)),0,n-1,0);
    return R; }
fps interpolation(const fps&X,const fps&Y){
    const int n=X.size();assert(n==Y.size());
    vector<vector<mint>> T=calc_T(X,0);
    fps Tt;Tt.F=T[0];internal::fft(Tt.F,1);Tt.trunc(n+1);
    fps G=multipoint_eval(Tt.deriv(),X);
    auto dyc=[&](auto rec,int l,int r,int ind)->vector<mint>{
        if(l>=r)return {Y[l]/G[l]};
        const int m=(l+r)/2,rind=ind+2*(m-l+1);
        vector<mint> lf=rec(rec,l,m,ind+1),rf=rec(rec,m+1,r,rind);
        while(lf.size()<T[rind ].size())internal::fft_doubling(lf);
        rep(i,0,lf.size())lf[i]*=T[rind ][i];
        while(rf.size()<T[ind+1].size())internal::fft_doubling(rf);
        rep(i,0,rf.size())rf[i]*=T[ind+1][i];
        while(lf.size()<rf.size())internal::fft_doubling(lf);
        while(rf.size()<lf.size())internal::fft_doubling(rf);
        rep(i,0,lf.size())lf[i]+=rf[i];
        return lf;
    };fps R;R.F=dyc(dyc,0,n-1,0);internal::fft(R.F,1);
    return R.trunc(n); }