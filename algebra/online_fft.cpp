/* Author: Oscar Vargas Pabon
Remember that when doing fully relaxed (both F,G are computed at the same time)
	Then we may need to add before rec(rec,m+1,r) ->
	if(!l){
		ls=fps(m-l+1);rep(i,l,m+1)ls[i-l]=G[i];
		rs=fps(r-l+1);rep(i,l,r+1)rs[i-l]=F[i-l];
		rs*=ls;rep(i,m+1,r+1)F[i]+=rs[i-l];
	}
	to count the countributions of G that where yet to appear.
*/
fps cdq_fft(fps G,int n){
	// computes first n terms of $F=FG+1$
	// we assume $[x^0]G=0$
	fps F(n,0);F[0]=1;
    auto dyc=[&](auto rec,int l,int r)->void{
        if(l>=r)return;
        const int m=(l+r)/2; rec(rec,l,m);
        fps ls(m-l+1);rep(i,l,m+1)ls[i-l]=F[i];
        fps rs(r-l+1);rep(i,l,r+1)rs[i-l]=G[i-l];
        rs*=ls; rep(i,m+1,r+1)F[i]+=rs[i-l];
        rec(rec,m+1,r);
    };dyc(dyc,0,n-1);
    return F;
} fps cdq_fft_opti(fps G,int n){
	// computes first n terms of $F=FG+1$
	// we assume $[x^0]G=0$
    vector<vector<mint>> pG;for(int e=0;2*G.size()>=(1<<e);++e){
        pG.pb(vector<mint>(G.F.begin(),G.F.begin()+min(G.size(),1<<e)));
        pG.back().resize(1<<e,0);internal::fft<mint>(pG.back(),0);
    } const int C=30;
    fps F(n,0);F[0]=1;
    auto dyc=[&](auto rec,int l,int r)->void{
        if(r-l+1<=C){
            rep(i,l,r+1)rep(j,l,i)F[i]+=F[j]*G[i-j];
            return;
        } const int m=(l+r)/2,lgi=ilog2(r-l)+1; rec(rec,l,m);
        vector<mint> ls(F.F.begin()+l,F.F.begin()+m+1); ls.resize(1<<lgi,0);
        internal::fft<mint>(ls,0);
        rep(i,0,1<<lgi)ls[i]*=pG[lgi][i];
        internal::fft<mint>(ls,1);
        
        rep(i,m+1,r+1)F[i]+=ls[i-l];
        rec(rec,m+1,r);
    };dyc(dyc,0,n-1);
    return F;
}
// I think it is perhaps the mythical $O(n\log^2(n)/\log\log(n))$
// but if it has that complexity, its not well implemented xd
// https://codeforces.com/blog/entry/111399
fps cdq_fft_opti2(fps G,int n){
	// computes first n terms of $F=FG+1$
	// we assume $[x^0]G=0$
    vector<vector<vector<mint>>> pG;for(int e=0;2*G.size()>=(1<<e);++e){
    	pG.pb(vector<vector<mint>>());
    	for(int x=0;(x<<e)<G.size();++x){
        	pG.back().pb(vector<mint>(G.F.begin()+(x<<e),G.F.begin()+min(G.size(),(x+1)<<e)));
        	pG.back().back().resize(1<<e,0);internal::fft<mint>(pG.back().back(),0);
        }
    }
    const int C=32,B=20;static_assert(B<=C);
    fps F(n,0);F[0]=1;
    // debug("starting",C,B);
    auto dyc=[&](auto rec,int l,int r)->void{
        if(r-l+1<=C){
            rep(i,l,r+1)rep(j,l,i)F[i]+=F[j]*G[i-j];
            return;
        }const int spc=(r-l+1)%B>0,sz=(r-l+1)/B+spc,lgi=ilog2(2*sz-1)+1;
        vector<int>bnd(B+1,l);{int ex=(r-l+1)%B;rep(i,0,B)bnd[i+1]=bnd[i]+sz-(ex<=0&&spc),--ex;}
        vector<vector<mint>> fh; vector<mint> tt(1<<lgi);
        rep(i,0,B){
        	fill(all(tt),mint(0));
        	rep(j,0,i)if(i-j-1<pG[lgi].size())rep(k,0,1<<lgi)tt[k]+=fh[j][k]*pG[lgi][i-j-1][k];
        	if(i){
        		internal::fft<mint>(tt,1);
        		rep(j,bnd[i],bnd[i+1])F[j]+=tt[j-bnd[i]+sz];
        	} rec(rec,bnd[i],bnd[i+1]-1); if(i+1<B){
        		fill(all(tt),mint(0));
        		rep(j,bnd[i],bnd[i+1])tt[j-bnd[i]]=F[j];
        		internal::fft<mint>(tt,0);
        		fh.push_back(tt);
        	}
        } 
    };dyc(dyc,0,n-1);
    return F;
}

fps prefab_hand(const fps &d,const int n){
	//This is taken from fps_24/N . There is actually a simpler solution in O(nlgn)
	// to prefab using the fact that exp(log(H)) leaves exp( \sum_{r>0}d_r\sum_{i>0}x^{ir}/i )
	// I include this sol to exemplify online-fft

	// follows by xDlog trick

	// Generates the first n terms of $\prod_{r>0} (1-x^r)^{-d_r}$
	fps D(n,0); // I assume d[0]=0; D[0]=0;
	rep(i,1,d.size())if(i<n)rep(j,1,n/i+1) D[j*i]+=d[i]*mint(i);
	
	fps H(n+1,0); function<void(int,int)>cdq=[&](int l,int r){
		if(l>=r) H[l]=(l)?H[l]/mint(l):mint(1);
		else{ const int m=(l+r)/2; cdq(l,m);
			// Left-Hand H[l..m]
			fps lh(m-l+1);rep(i,l,m+1)lh[i-l]=H[i];
			
			// Small-D : only relevant D terms
			int szd=r-l+1;
			fps sd(szd);rep(i,0,szd)sd[i]=D[i];
			
			lh*=sd; // Contribution of lh to H(m..r]
			rep(i,m+1,r+1)H[i]+=lh[i-l];
			
			cdq(m+1,r);
		}
	};cdq(0,n); return H;
}