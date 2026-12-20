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
// auto seed=5846516548;
std::mt19937_64 rng_64( seed );
constexpr int ilog2( int num ) { return num<=0?-1:8*sizeof(int) - __builtin_clz( num ) - 1; }
template<typename tpow,typename texp=int64_t> constexpr tpow mpow(tpow x,uint64_t e,tpow m){tpow res=1;while(e){if(e&1)res=(texp(res)*x)%m;e>>=1;x=(texp(x)*x)%m;}return res;}

const int mod = 998244353;
#include "../../../modulo_int.cpp"


typedef mint tfps; typedef vector<tfps> fps; // fps renaming types

/* START OF NTT */
template<typename tint> constexpr int countr_zero_constexpr(tint n){if(n==tint(0))return -1;int x=0;while(!(n&(tint(1)<<x)))++x;return x;}
template<typename tint> constexpr tint primitive_root(tint m){ if ((27ull<<59)+1 == m ) return 5;
    if( (549755813881ull<<24)+1 == m || 998244353 == m )return 3;
    tint dec[32]={},dind=0,md=m-1; for(tint i=2;i*i<=md;++i)if(md%i==0){
        dec[dind++]=i; while(md%i==0)md/=i;
    } if(md>1)dec[dind++]=md; //tests for g such that $\forall_{p|(md-1)} g^{(md-1)/p}=1(mod md)$
    bool fnd=0; tint pr=1;while(!fnd){ ++pr; fnd=1; 
        for(tint i=0;i<dind&&fnd;++i){ // by properties, this will always end
            if constexpr ( std::is_same_v<tint,unsigned long long> )
                fnd=mpow<tint,__uint128_t>(pr,(m-1)/dec[i],m)!=1;
            else if constexpr ( std::is_same_v<tint,long long> )
                fnd=mpow<tint,__uint128_t>(pr,(m-1)/dec[i],m)!=1;
            else fnd=mpow<tint>(pr,(m-1)/dec[i],m)!=1; }
    } return pr;// std::cerr <<pr << " _ primitive root" << endl;
} template<class tfps> constexpr auto prec_rank_fft_root() {
    constexpr int rank=countr_zero_constexpr(tfps::mod()-1);
    std::array<tfps,rank+1> root; // precompute the roots
    root[rank]=tfps(primitive_root(tfps::mod())).pow((tfps::mod()-1)>>rank);
    for(int i=rank;i>0;--i)root[i-1]=root[i]*root[i];
    return root;
}template<class tfps> inline constexpr auto rank_fft_root = prec_rank_fft_root<tfps>();
template<typename tfps,long long N> inline constexpr tfps fft_root(){
    if constexpr(N<=0ll||countr_zero_constexpr(N)>=int(rank_fft_root<tfps>.size()))return tfps(0);
    return rank_fft_root<tfps>[countr_zero_constexpr(N)];
}template<typename tfps,long long N> inline constexpr tfps fft_iroot(){return fft_root<tfps,N>().inv();}

template<typename tfps,bool inv,int n> void butterfly_rec(tfps*a){
	if constexpr(n==2){ const tfps v=a[1];
		a[1]=a[0]-a[1]; a[0]+=v;
	} if constexpr(n<=1)return;
    constexpr int m=n/4;
    constexpr tfps wlen=inv?fft_iroot<tfps,n  >():fft_root<tfps,n  >();
    constexpr tfps wle2=inv?fft_iroot<tfps,n/2>():fft_root<tfps,n/2>();
    constexpr tfps w4  =inv?fft_iroot<tfps, 4 >():fft_root<tfps, 4 >();

    tfps wn=1,w2=1; for(int i=0;i<m;++i){
        const tfps ul= a[i]+a[i+2*m]    ,ur= a[i+m]+a[i+3*m];
		const tfps vl=(a[i]-a[i+2*m])*wn,vr=(a[i+m]-a[i+3*m])*wn*w4;
		a[i     ]= ul+ur;
		a[i+  m]=(ul-ur)*w2;
		a[i+2*m]= vl+vr;
		a[i+3*m]=(vl-vr)*w2;

		wn*=wlen; w2*=wle2; }
    butterfly_rec<tfps,inv,m>(a    );
    butterfly_rec<tfps,inv,m>(a+  m);
    butterfly_rec<tfps,inv,m>(a+2*m);
    butterfly_rec<tfps,inv,m>(a+3*m);
}template<typename tfps,bool inv=bool(0),int n=min<uint64_t>(1<<30,(tfps::mod()-1)&(1-tfps::mod()))>
void butterfly(std::vector<tfps>&a){
    if constexpr(n<=1)return;
    if (n==int(a.size()))butterfly_rec<tfps,inv,n>(a.data());
    else butterfly<tfps,inv,n/2>(a);
} template<typename tfps,bool inv,int n> void ibutterfly_rec(tfps*a){
	if constexpr(n==2){ const tfps v=a[1];
		a[1]=a[0]-a[1]; a[0]+=v;
	} if constexpr(n<=2)return;
	constexpr int m=n/4;
	constexpr tfps wlen=inv?fft_root<tfps,n  >():fft_iroot<tfps,n  >();
	constexpr tfps wle2=inv?fft_root<tfps,n/2>():fft_iroot<tfps,n/2>();
	constexpr tfps w4  =inv?fft_root<tfps, 4 >():fft_iroot<tfps, 4 >();

    ibutterfly_rec<tfps,inv,m>(a    );
    ibutterfly_rec<tfps,inv,m>(a+  m);
    ibutterfly_rec<tfps,inv,m>(a+2*m);
    ibutterfly_rec<tfps,inv,m>(a+3*m);

    tfps wn=1,w2=1;for(int i=0;i<m;++i){
    	a[i+m]*=w2;a[i+3*m]*=w2*wn;a[i+2*m]*=wn;
    	const tfps ul=a[i    ]+a[i+  m],vl=    a[i    ]-a[i+  m] ;
    	const tfps ur=a[i+2*m]+a[i+3*m],vr=w4*(a[i+2*m]-a[i+3*m]);
    	a[i    ]=ul+ur;
    	a[i+  m]=vl+vr;
    	a[i+2*m]=ul-ur;
    	a[i+3*m]=vl-vr;

    	wn*=wlen; w2*=wle2; }
}template<typename tfps,bool inv=bool(0),int n=min<uint64_t>(1<<30,(tfps::mod()-1)&(1-tfps::mod()))>
void ibutterfly(std::vector<tfps>&a){
    if constexpr(n<=1)return;
    if (n==int(a.size()))ibutterfly_rec<tfps,inv,n>(a.data());
    else ibutterfly<tfps,inv,n/2>(a);
}

template<typename tfps> inline void fft(std::vector<tfps>&a,bool invert){
    if(invert){ ibutterfly<tfps>(a);
        tfps n_1 = tfps(int(a.size())).inv();
        for (tfps&x:a)x*=n_1;
    }else butterfly<tfps>(a);
}

/* End of NTT */

void p_trunc(fps &F, int n,bool elim_0=1){
	F.resize(max(1,min<int>(F.size(),n)));
	if(elim_0)while(F.size()>1&&F.back()==0)F.pob();
} fps p_mult_naive(const fps&A,const fps &B){
	fps C(A.size()+B.size()-1,0); //C[i+j]=(C[i+j]+A[i]*1ll*B[j])%mod;
	if(A.size()>=B.size()) rep(i,0,A.size())rep(j,0,B.size()) C[i+j]+=A[i]*B[j];
	else                   rep(i,0,B.size())rep(j,0,A.size()) C[i+j]+=B[i]*A[j];
	return C;
}
void p_mult_fft(fps &A, fps B){
	// A'=A*B in O(nlgn)
	int nm=A.size()+B.size();
	int lgi=ilog2(nm-1)+1;if(lgi&1)++lgi;
	A.resize(1<<lgi,0);B.resize(1<<lgi,0);
	
	fps AA=A;
	// idebug(A);idebug(AA);
	fft(A,0);//return;
	// iter_fft(AA,0);
	// idebug(A);idebug(AA);
	// return;
	fft(B,0);
	// iter_fft(B,0);
	A=AA;
	rep(i,0,A.size())A[i]*=B[i];
	AA=A;
	
	// idebug(A);idebug(AA);
	fft(A,1);
	// iter_fft(AA,1);
	// idebug(AA);idebug(A);
	
	
	p_trunc(A,nm);
}
void p_mult(fps &A, const fps &B){
	/*auto cnt_zeros=[](const fps &F){int cnt=0;for(tfps ac:F){cnt+=ac==0;if(cnt>=Limit)return false;}return true;};
	else if(cnt_zeros(A)||cnt_zeros(B)) A=p_mult_sparse(A,B);*/
	static const int Limit=0;
	// A=p_mult_naive(A,B);
	if(min(A.size(),B.size())<=Limit)A=p_mult_naive(A,B);
	else p_mult_fft(A,B);
}
auto take_time=[](){return std::chrono::high_resolution_clock::now();};
auto get_durat=[](auto start){ return std::chrono::duration_cast<std::chrono::milliseconds>(take_time() - start).count(); };
int main(){
	ios_base::sync_with_stdio(false);
    cin.tie(NULL);
	cout << setprecision(12) << fixed;
	
	const bool ios=0;
	int n;
	if(ios)cin>>n;
	else scanf("%d",&n);
	
	// lint pm=0;cin>>pm;
	
	fps A(n);
	if(ios)rep(i,0,n)cin>>A[i];
	else rep(i,0,n){int tmp;scanf("%d",&tmp);A[i]=tmp;}
	
	fps B(n);
	if(ios)rep(i,0,n)cin>>B[i];
	else rep(i,0,n){int tmp;scanf("%d",&tmp);B[i]=tmp;}
	
	p_trunc(A,n); p_trunc(B,n);
	
	auto start=take_time();
	p_mult(B,A);
	auto milisec=get_durat(start);
	cerr << "best2radix time " << milisec << '\n';
	if(ios)rep(i,0,2*n)cout << (i<B.size()?int(B[i]):0) << ' ';
	else rep(i,0,2*n)printf("%d ",(i<B.size()?int(B[i]):0));
	cout << '\n';
	
	return 0;
}