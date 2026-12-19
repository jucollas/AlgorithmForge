/* Author: Oscar Vargas Pabon

Based loosely on https://codeforces.com/blog/entry/54090
Can be extended to calculate other multiplicative functions such as
	$\phi(p^e)=p^{e-1}(p-1)$ or ad-hoc stuff (remember I can mantain the value of e
	to calculate certain weird multiplicative functions)
*/

int crb[max_n],mu[max_n];void sieve(int n){
    memset(crb,0,sizeof(int)*n);
    vector<int>prm;prm.reserve(n/10);
    crb[1]=mu[1]=1;rep(i,2,n){
        if(!crb[i])prm.pb(i),mu[i]=-1,crb[i]=i;
        for(int p:prm){if(i*1ll*p>=n)break;
            crb[i*p]=p;
            if(i%p==0){mu[i*p]=0;break;}
            mu[i*p]=mu[i]*mu[p];
        }
    }
}vector<pair<int,int>> get_decm(int x){
    vector<pair<int,int>> res;while(x>1){
        const int dv=crb[x]; res.emplace_back(dv,0);
        while(x%dv==0)x/=dv,++res.back().second;
    }return res;
}inline int d_am(const vector<pair<int,int>>&pe){
    int res=1;for(const auto&[p,e]:pe)res*=e+1; return res;
} vector<int> get_divi(const vector<pair<int,int>>&pe){
    vector<int> res={1};res.reserve(d_am(pe));
    for(const auto&[p,e]:pe){
        const int n=res.size();
        int pi=1;for(int i=0;i<e;++i){
            pi*=p;for(int j=0;j<n;++j)res.push_back(res[j]*pi);
        }
    }return res;
}inline vector<int> divisors(int x){return get_divi(get_decm(x));}