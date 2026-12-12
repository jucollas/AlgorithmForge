//https://codeforces.com/problemset/problem/553/E
struct fft_info{ vector<cmplx> omega;
    fft_info(int lgi){
        const int n=1<<lgi; omega.resize(n);
        omega[0]=1; for(int i=1;i<n;++i)
            omega[i]=omega[i-1]*knroot(n,1);
    } fft_info()=default;
};array<fft_info,30> f_info;
template<typename tfloat,int n,bool invert>
void butterfly(complex<tfloat>*A,int lgi){
    if constexpr(n<=1)return;
    const vector<complex<tfloat>>&om=f_info[lgi].omega;
    const int n2=n/2,l=(1<<(lgi-1))/n2;
    butterfly<tfloat,n2,invert>(A,lgi);
    butterfly<tfloat,n2,invert>(A+n2,lgi);
    int ind=0;for(int i=0;i<n2;++i){
        // debug(n,i,om[ind],l);
        complex<tfloat>v=A[i+n2]*om[ind];
        A[i+n2]=A[i]-v; A[i]+=v;

        if constexpr(!invert)ind=(ind+l)&((1<<lgi)-1);
        else ind=((1<<lgi)-l+ind)&((1<<lgi)-1); }
}template<typename tfloat,int n=(1<<30)>
void fft(vector<complex<tfloat>>&A,bool invert){
    if constexpr(n<=1)return;
    if(int(A.size())>=n){ const int lgi=ilog2(n);
        for (int i = 1, j = 0; i < n; i++) {
            int bit = n >> 1; // counting in reverse
            for (; j & bit; bit >>= 1) j ^= bit;
            j ^= bit;
            if (i < j) swap(A[i], A[j]);
        } if(f_info[lgi].omega.empty())f_info[lgi]=fft_info(lgi);
        if(invert){ butterfly<tfloat,n,bool(1)>(A.data(),lgi);
            cmplx i2(1,0);for(int i=0;i<lgi;++i)i2/=2;
            for(int i=0;i<n;++i)A[i]*=i2;
        } else butterfly<tfloat,n,bool(0)>(A.data(),lgi);
    }else fft<tfloat,n/2>(A,invert);
}

#else
struct fft_info{ vector<cmplx> omega;//,iomega;
    fft_info(int lgi){
        const int n=1<<lgi;
        omega.resize(n);//iomega.resize(n);
        cmplx w=knroot(n,1),iw=knroot(n,n-1);
        omega[0]=1;//iomega[0]=1;
        for(int i=1;i<n;++i)
            omega[i]=omega[i-1]*w;//,iomega[i]=iomega[i-1]*iw;
    } fft_info()=default;
};array<fft_info,24> f_info;
void fft( vector<cmplx> &A,bool invert ){ // Coley-Tuckey
    const int n=A.size(),lgi=ilog2(n);
    for (int i = 1, j = 0; i < n; i++) {
        int bit = n >> 1; // counting in reverse
        for (; j & bit; bit >>= 1) j ^= bit;
        j ^= bit;
        if (i < j) swap(A[i], A[j]);
    } if(f_info[lgi].omega.empty())f_info[lgi]=fft_info(lgi);
    // vector<cmplx> &om=(invert)?f_info[lgi].iomega:f_info[lgi].omega;
    vector<cmplx> &om=f_info[lgi].omega;
    for(int m=1,acb=1;m<=lgi;++m,acb<<=1){
        int l=1<<(lgi-m); for(int s=0;s<(1<<lgi);s+=1<<m){
            int ind=0; for(int j=0;j<acb;++j){
                // debug(m,s,j,om[ind],l);
                cmplx v=A[s+j+acb]*om[ind];
                A[s+j+acb]=A[s+j]-v; A[s+j]+=v;

                if (!invert)ind=(ind+l)&(n-1);
                else ind=((1<<lgi)-l+ind)&(n-1);
                // ind=(ind+l)&(n-1);//scared of non-optimized mod
    } } } if(invert){cmplx i2(1,0);for(int i=0;i<lgi;++i)i2/=2;
                     for(int i=0;i<n;++i)A[i]*=i2;} }