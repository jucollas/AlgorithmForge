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
auto seed=5846516548;
std::mt19937_64 rng_64( seed );
constexpr int ilog2( int num ) { return num<=0?-1:8*sizeof(int) - __builtin_clz( num ) - 1; }
template<typename tpow,typename texp=int64_t> constexpr tpow mpow(tpow x,uint64_t e,tpow m){tpow res=1;while(e){if(e&1)res=(texp(res)*x)%m;e>>=1;x=(texp(x)*x)%m;}return res;}

const int mod=998244353;
#include"../../../modulo_int.cpp"
// #include"../../../montgomery_space.cpp"
#include"../../../formalPowerSeries.cpp"

inline vector<mint> gen_vec(int n){
	vector<mint>a(n);rep(i,0,n)a[i]=rng_64();
	return a;
}

 // copy-pasted shit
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

template<typename tfps>inline void bit_reversal(vector<tfps>&a){
	const int n=a.size();
	for(int i=1,j=0;i<n;++i){ int bit=n>>1;
        for(;j&bit;bit>>=1)j^=bit;//bit reversal
        j^=bit; if(i<j)swap(a[i],a[j]);
    }
}

namespace ver0{
template<typename tfps>void butterfly(tfps*a,int n){
	if(n<=1)return;
	if(n==2){std::tie(a[0],a[1])=std::make_pair(a[0]+a[1],a[0]-a[1]);return;}
	const int n4=n/4;
	butterfly<tfps>(a     ,n4);
	butterfly<tfps>(a+  n4,n4);
	butterfly<tfps>(a+2*n4,n4);
	butterfly<tfps>(a+3*n4,n4);

	tfps w=1,w2=1;for(int i=0;i<n4;++i){
		// a[i]  ; a[i+n4] ; a[i+2*n4] ; a[i+3*n4]
		// a_1[i]=a[i]+w_{n/2}^i a[i+n4]
		// a_1[i+2*n4]=a[i+2*n4]+w_{n/2}^i a[i+3*n4]
		// a_2[i]=a_1[i]+w_n^i a_1[i+2*n4]
		// a_2[i]= a[i]+w_{n/2}^i a[i+n4] + w_n^i(a[i+2*n4]+w_{n/2}^i a[i+3*n4])
		// a_2[i+  n4]=a[i] - w_{n/2}^i a[i+n4] + w_n^{i+n4}( a[i+2*n4] - w_{n/2}^i a[i+3*n4] )
		// a_2[i+  n4]=a[i] - w_{n/2}^i a[i+n4] + w_{n/2}^{2*i+n2}( a[i+2*n4] - w_{n/2}^i a[i+3*n4] )

		// a_2[i     ]=a[i] + w_{n/2}^i a[i+n4] + w_{n/2}^{2i} a[i+2*n4] + w_{n/2}^{3i} a[i+3*n4]
		// a_2[i+  n4]=a[i] - w_{n/2}^i a[i+n4] - w_{n/2}^{2i} a[i+2*n4] + w_{n/2}^{3i} a[i+3*n4] )
		// a_2[i+2*n4]=a[i] + w_{n/2}^i a[i+n4] - w_{n/2}^{2i} a[i+2*n4] - w_{n/2}^{3i} a[i+3*n4]
		// a_2[i+3*n4]=a[i] - w_{n/2}^i a[i+n4] + w_{n/2}^{2i} a[i+2*n4] - w_{n/2}^{3i} a[i+3*n4]

		// radix-2
		// ver1 _ 8 ~ 10 multiplications ; 8 additions
		/*
		std::tie(a[i],a[i+n4])=std::make_pair(
			a[i]+fft_root<tfps>(n/2).pow(i)*a[i+n4],
			a[i]-fft_root<tfps>(n/2).pow(i)*a[i+n4]
		); std::tie(a[i+2*n4],a[i+3*n4])=std::make_pair(
			a[i+2*n4]+fft_root<tfps>(n/2).pow(i)*a[i+3*n4],
			a[i+2*n4]-fft_root<tfps>(n/2).pow(i)*a[i+3*n4]
		); std::tie(a[i],a[i+2*n4])=std::make_pair(
			a[i]+fft_root<tfps>(n).pow(i)*a[i+2*n4],
			a[i]-fft_root<tfps>(n).pow(i)*a[i+2*n4]
		); std::tie(a[i+n4],a[i+3*n4])=std::make_pair(
			a[i+n4]+fft_root<tfps>(n).pow(i+n4)*a[i+3*n4],
			a[i+n4]-fft_root<tfps>(n).pow(i+n4)*a[i+3*n4] );
		continue;*/
		// ver2 ; 12~14 multiplications ; 12 additions ; suboptimal
		// std::tie(
		// a[i     ],
		// a[i+  n4],
		// a[i+2*n4],
		// a[i+3*n4])=std::make_tuple(
		// 	(a[i] + w* a[i+n4]) + fft_root<tfps>(n).pow(i   )*( a[i+2*n4] + w*a[i+3*n4] ) ,
		// 	(a[i] - w* a[i+n4]) + fft_root<tfps>(n).pow(i+n4)*( a[i+2*n4] - w*a[i+3*n4] ) ,
		// 	(a[i] + w* a[i+n4]) - fft_root<tfps>(n).pow(i   )*( a[i+2*n4] + w*a[i+3*n4] ) ,
		// 	(a[i] - w* a[i+n4]) - fft_root<tfps>(n).pow(i+n4)*( a[i+2*n4] - w*a[i+3*n4] ) 
		// );

		// 5~7 multiplications ; 8 additions
		a[i+n4]*=w2;a[i+3*n4]*=w2;
		tfps ul=a[i]+a[i+n4],vl=a[i]-a[i+n4];
		a[i+2*n4]*=w; a[i+3*n4]*=w;
		tfps ur=a[i+2*n4]+a[i+3*n4],vr=fft_root<tfps>(4)*(a[i+2*n4]-a[i+3*n4]);
		a[i     ]=ul+ur;
		a[i+  n4]=vl+vr;
		a[i+2*n4]=ul-ur;
		a[i+3*n4]=vl-vr;


		w2*=fft_root<tfps>(n/2);
		w *=fft_root<tfps>(n  );
	}
} template<typename tfps>void ibutterfly(tfps*a,int n){
	if(n<=1)return;
	if(n==2){std::tie(a[0],a[1])=std::make_pair(a[0]+a[1],a[0]-a[1]);return;}
	const int n4=n/4;
// const tfps u=a[i],v=a[i+m];
//         a[i]=u+v; a[i+m]=(u-v)*w; w*=wlen;
	tfps w=1,w2=1;for(int i=0;i<n4;++i){
		tfps w4=w*fft_root<tfps>(4);
		// 5~7 multiplications ; 8 additions
		/*
		  tie(a[i     ],a[i+2*n4])=make_pair(
			  a[i     ]+a[i+2*n4],
			 (a[i     ]-a[i+2*n4])*w
		);tie(a[i+  n4],a[i+3*n4])=make_pair(
			  a[i+  n4]+a[i+3*n4],
			 (a[i+  n4]-a[i+3*n4])*w4
		);tie( a[i    ],a[i+  n4])=make_pair(
			   a[i    ]+a[i+  n4],
			  (a[i    ]-a[i+  n4])*w2
		);tie(a[i+2*n4],a[i+3*n4])=make_pair(
			  a[i+2*n4]+a[i+3*n4],
			 (a[i+2*n4]-a[i+3*n4])*w2
		);  w *=fft_root<tfps>(n  ); w2*=fft_root<tfps>(n/2);
		continue;*/
		
		// std::tie(
		// a[i     ],
		// a[i+  n4],
		// a[i+2*n4],
		// a[i+3*n4])=std::make_tuple(
		// 	a[i]   +a[i+2*n4]   +a[i+n4]      +a[i+3*n4]      ,
		// 	a[i]*w2+a[i+2*n4]*w2-a[i+n4]*w2-a[i+3*n4]*w2,
		// 	a[i]*w -a[i+2*n4]*w +a[i+n4]*w4   -a[i+3*n4]*w4   ,
		// 	a[i]*w*w2-a[i+2*n4]*w*w2-a[i+  n4]*w4*w2+a[i+3*n4]*w4*w2
		// );

		// 5~7 multiplications / 8 additions
		tfps ul=a[i]+a[i+2*n4],ur=a[i+n4]+a[i+3*n4];
		tfps vl=(a[i]-a[i+2*n4])*w,vr=(a[i+n4]-a[i+3*n4])*w4;
		a[i     ]= ul+ur;
		a[i+  n4]=(ul-ur)*w2;
		a[i+2*n4]= vl+vr;
		a[i+3*n4]=(vl-vr)*w2;
		
		w *=fft_root<tfps>(n  );
		w2*=fft_root<tfps>(n/2);
	}
	ibutterfly<tfps>(a     ,n4);
	ibutterfly<tfps>(a+  n4,n4);
	ibutterfly<tfps>(a+2*n4,n4);
	ibutterfly<tfps>(a+3*n4,n4);
}

template<typename tfps>void fft(std::vector<tfps>&a,bool inv){
	const int n=a.size(); assert( (n&(n-1))==0 );
	ibutterfly<tfps>(a.data(),a.size());
	bit_reversal<tfps>(a);
	// butterfly<tfps>(a.data(),a.size());
	if(inv){
    	std::reverse(a.begin()+1,a.end());
    	const tfps ni=tfps(n).inv();
    	for(tfps&ac:a)ac*=ni; }
}

} // end namespace ver0

namespace ver1{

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
    if(invert){

    	ibutterfly<tfps>(a);
        tfps n_1 = tfps(int(a.size())).inv();
        for (tfps&x:a)x*=n_1;
    }else {
    	// butterfly<tfps>(a);
    	bit_reversal(a);
    	ibutterfly<tfps,bool(1)>(a);
    }
}

}// end namespace ver1

template<typename tfps>std::vector<tfps> convolution(std::vector<tfps>a,std::vector<tfps>b){
	const int n=int(a.size()+b.size())-1,ne=1<<(ilog2(n-1)+1);
	a.resize(ne,tfps(0));ver1::fft<tfps>(a,0);
	b.resize(ne,tfps(0));ver1::fft<tfps>(b,0);
	for(int i=0;i<ne;++i)a[i]*=b[i];
	ver1::fft<tfps>(a,1);a.resize(n); return a;
}

void solve() {
	const int n=1<<20,m=n;
	vector<mint> F=gen_vec(n),G=gen_vec(m);
	// F={1,2,3,4};
	// debug(F);
	vector<mint> Fo=F;
	internal::fft(F,0);bit_reversal(F);
	ver1::fft(Fo,0);
	// debug(F);
	// debug(Fo);
	assert(F==Fo);
	return;

	fps FF,GG;FF.F=F;GG.F=G;
	fps Rgood=FF*GG;
	vector<mint> R=convolution(F,G);



	assert(R.size()>=Rgood.size());
	rep(i,0,R.size())assert(R[i]==Rgood[i]);

} int32_t main(){
	ios_base::sync_with_stdio(false);
    cin.tie(NULL);
	cout << setprecision(12) << fixed;
#ifdef OSVARP
    auto start = chrono::high_resolution_clock::now();
#endif

    int t = 100;
    for(int i=1;i<=t;++i){
    	if(i%10==0)cout << "Going in ["<<i<<"/"<<t<<"]"<<endl;
    	solve();
    } cout << "Finished well" << endl;

#ifdef OSVARP
    auto end = chrono::high_resolution_clock::now();
    struct rusage usage; getrusage(RUSAGE_SELF, &usage);
    cerr << "\n<Execution time: "
        << chrono::duration_cast<chrono::milliseconds>(end - start).count()
        << " ms>\n<Memory used: "
        << usage.ru_maxrss << " kilobytes>" << endl;
#endif
    return 0; }