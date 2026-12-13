#ifndef OTOMACHI_POLYNOMIAL_MTT_FAST_CPP
#define OTOMACHI_POLYNOMIAL_MTT_FAST_CPP

////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/polynomial/mtt-fast.cpp
//
////////////////////////////////////////////////////////////////
// 运行需 AVX2 和 FMA。MinGW GCC 14.1 请用 -O2，-O0 下向量临时量可能未按 32 字节对齐。
// mtt_fast::mint::setM(1000000007); 更换模数后需重新构造系数。
// mtt_fast::poly f{1,2},g{3,4}; auto h=f*g;
namespace mtt_fast{
template<unsigned _M>
struct ModInt{
	static_assert(_M==0||(1<_M&&_M<=INT_MAX));
	static inline conditional_t<_M==0,unsigned,const unsigned> MOD=_M?_M:1000000007;
	static inline unsigned long long NEG_INV_M=-1ULL/MOD;
	static void setM(unsigned m);
	unsigned x;

	constexpr ModInt():x(0){}

	constexpr ModInt(unsigned y):x(y%MOD){}

	constexpr ModInt(int y):x((y%=static_cast<int>(MOD))<0?y+MOD:y){}

	constexpr ModInt(unsigned long long y):x(y%MOD){}

	constexpr ModInt(long long y):x((y%=static_cast<long long>(MOD))<0?y+MOD:y){}

	constexpr ModInt(long y):ModInt((long long)y){}

	constexpr ModInt(unsigned long y):ModInt((unsigned long long)y){}

	constexpr ModInt(__int128 y):ModInt((long long)(y%MOD)){}

	constexpr ModInt(__uint128_t y):ModInt((unsigned)(y%MOD)){}

	static constexpr unsigned mod(){return MOD;}

	constexpr unsigned val() const{return x;}

	// 已知 y 在 [0,MOD) 内时可跳过取模。
	static constexpr ModInt raw(unsigned y){
		assert(y<MOD);
		ModInt a;
		a.x=y;
		return a;
	}

	ModInt &operator+=(const ModInt &a){
		x+=a.x;
		if(x>=MOD) x-=MOD;
		return *this;
	}

	ModInt &operator-=(const ModInt &a){
		x-=a.x;
		if(x>=MOD) x+=MOD;
		return *this;
	}

	ModInt &operator*=(const ModInt &a){
		unsigned long long v=(unsigned long long)x*a.x;
		if constexpr(_M)
			x=v%MOD;
		else{
			unsigned q=(__uint128_t)NEG_INV_M*v>>64;
			unsigned r=unsigned(v)-q*MOD;
			x=r>=MOD?r-MOD:r;
		}
		return *this;
	}

	ModInt &operator/=(const ModInt &a){return (*this)*=a.inv();}

	friend bool operator==(const ModInt &a,const ModInt &b){return a.x==b.x;}

	friend bool operator!=(const ModInt &a,const ModInt &b){return a.x!=b.x;}

	explicit operator bool() const{return x!=0;}

	bool operator!() const{return x==0;}

	// 合数模下可用 try_inv() 判定是否可逆。普通除法仍要求除数可逆。
	optional<ModInt> try_inv() const{
		unsigned a=MOD,b=x;
		long long y=0,z=1;
		while(b){
			unsigned q=a/b;
			a-=q*b;
			swap(a,b);
			y-=q*z;
			swap(y,z);
		}
		if(a!=1) return nullopt;
		return raw(y<0?y+MOD:y);
	}

	ModInt inv() const{
		auto res=try_inv();
		assert(res);
		return *res;
	}

	template<class I=long long>
	ModInt pow(I k) const{
		static_assert(is_integral_v<I>&&sizeof(I)<=8);
		unsigned long long e=k;
		ModInt a=*this,b=1;
		if constexpr(is_signed_v<I>)
			if(k<0){
				a=a.inv();
				e=0-e;
			}
		while(e){
			if(e&1) b*=a;
			e>>=1;
			if(e) a*=a;
		}
		return b;
	}

	ModInt &operator++(){
		if(++x==MOD) x=0;
		return *this;
	}

	ModInt &operator--(){
		if(!x) x=MOD;
		--x;
		return *this;
	}

	ModInt operator++(int){
		ModInt a=*this;
		++*this;
		return a;
	}

	ModInt operator--(int){
		ModInt a=*this;
		--*this;
		return a;
	}

	ModInt operator+() const{return *this;}

	ModInt operator-() const{
		ModInt a;
		a.x=(x?MOD-x:0u);
		return a;
	}

	friend ModInt operator+(ModInt a,const ModInt &b){return a+=b;}

	friend ModInt operator-(ModInt a,const ModInt &b){return a-=b;}

	friend ModInt operator*(ModInt a,const ModInt &b){return a*=b;}

	friend ModInt operator/(ModInt a,const ModInt &b){return a/=b;}

	friend istream &operator>>(istream &i,ModInt &x){
		ll y;
		if(i>>y) x=ModInt(y);
		return i;
	}

	friend ostream &operator<<(ostream &o,const ModInt &x){
		o<<x.x;
		return o;
	}
};

// 基础组合数运算及阶乘、逆阶乘表。
// init(n) 将 fac、ifac、iv 预处理到 n。
using mint=ModInt<0>;
const unsigned &MOD=mint::MOD;

struct poly:vector<mint>{
	using vector<mint>::vector;
	using vector<mint>::operator=;
	poly()=default;

	poly(const vector<mint> &f):vector<mint>(f){}

	poly(vector<mint> &&f) noexcept:vector<mint>(move(f)){}

	bool operator==(const poly &g) const{return size()==g.size()&&equal(begin(),end(),g.begin());}

	bool operator!=(const poly &g) const{return !(*this==g);}

	// 计算 f(x)，时间 O(size())。空多项式按零处理。
	mint operator()(mint x) const{
		mint ans=0;
		for(int i=(int)size()-1;i>=0;i--) ans=ans*x+(*this)[i];
		return ans;
	}
};

using Poly=poly;
vector<mint> fac{1},ifac{1},iv{0,1};

// 要求 2<=mod<=INT_MAX。清空 fac、ifac、iv，旧值失效。
template<unsigned _M>
void ModInt<_M>::setM(unsigned m){
	static_assert(_M==0,"only the target modulus can change");
	assert(1<m&&m<=INT_MAX);
	MOD=m;
	NEG_INV_M=-1ULL/m;
	fac.assign(1,1);
	ifac.assign(1,1);
	mtt_fast::iv={0,1};
}

// 预处理阶乘到 n，要求 gcd(n!,MOD)=1。
void init(int n=0){
	assert(0<=n&&(unsigned)n<MOD);
	int m=fac.size();
	if(n<m) return;
	fac.resize(n+1);
	ifac.resize(n+1);
	iv.resize(max(n+1,2));
	for(int i=m;i<=n;i++) fac[i]=fac[i-1]*mint::raw(i);
	ifac[n]=fac[n].inv();
	for(int i=n;i>=m;i--){
		ifac[i-1]=ifac[i]*mint::raw(i);
		iv[i]=ifac[i]*fac[i-1];
	}
}

inline mint C(int x,int y){
	// 从 y 个元素中选出 x 个。
	if(x<0||y<x) return 0;
	init(y);
	return fac[y]*ifac[x]*ifac[y-x];
}

inline mint binom(int y,int x){return C(x,y);}

////////////////////////////////////////////////////////////////
//
// 任意模卷积模板，使用三质数 CRT。
////////////////////////////////////////////////////////////////
const int FFT_MAX=23;

template<unsigned MO>
struct MTTNTT{
	using num=ModInt<MO>;
	static constexpr unsigned MO2=MO*2;
	vector<num> FFT_RATIOS,INV_FFT_RATIOS;

	MTTNTT():FFT_RATIOS(FFT_MAX,1),INV_FFT_RATIOS(FFT_MAX,1){
		static_assert(MO<(1u<<30)&&((MO-1)%(1<<FFT_MAX)==0));
		vector<num> root(FFT_MAX+1),iroot(FFT_MAX+1);
		root[FFT_MAX]=num(3).pow((MO-1)>>FFT_MAX);
		iroot[FFT_MAX]=root[FFT_MAX].inv();
		for(int i=FFT_MAX;i;i--) root[i-1]=root[i]*root[i],iroot[i-1]=iroot[i]*iroot[i];
		num x=1,y=1;
		for(int i=0;i<FFT_MAX-1;i++){
			FFT_RATIOS[i]=root[i+2]*x;
			INV_FFT_RATIOS[i]=iroot[i+2]*y;
			x*=iroot[i+2];
			y*=root[i+2];
		}
	}

	// 正变换 as[rev(i)] <- \sum_j \zeta^(ij) as[j]
	void fft(num *as,int n) const{
		assert(!(n&(n-1)));
		assert(1<=n);
		assert(n<=1<<FFT_MAX);
		int m=n;
		if(m>>=1){
			for(int i=0;i<m;++i){
				const unsigned x=as[i+m].x;
				as[i+m].x=as[i].x+MO-x;
				as[i].x+=x;
			}
		}
		if(m>>=1){
			num prod=1U;
			for(int h=0,i0=0;i0<n;i0+=(m<<1)){
				for(int i=i0;i<i0+m;++i){
					const unsigned x=(prod*as[i+m]).x;
					as[i+m].x=as[i].x+MO-x;
					as[i].x+=x;
				}
				prod*=FFT_RATIOS[__builtin_ctz(++h)];
			}
		}
		for(;m;){
			if(m>>=1){
				num prod=1U;
				for(int h=0,i0=0;i0<n;i0+=(m<<1)){
					for(int i=i0;i<i0+m;++i){
						const unsigned x=(prod*as[i+m]).x;
						as[i+m].x=as[i].x+MO-x;
						as[i].x+=x;
					}
					prod*=FFT_RATIOS[__builtin_ctz(++h)];
				}
			}
			if(m>>=1){
				num prod=1U;
				for(int h=0,i0=0;i0<n;i0+=(m<<1)){
					for(int i=i0;i<i0+m;++i){
						const unsigned x=(prod*as[i+m]).x;
						as[i].x=(as[i].x>=MO2)?(as[i].x-MO2):as[i].x;
						as[i+m].x=as[i].x+MO-x;
						as[i].x+=x;
					}
					prod*=FFT_RATIOS[__builtin_ctz(++h)];
				}
			}
		}
		for(int i=0;i<n;++i){
			as[i].x=(as[i].x>=MO2)?(as[i].x-MO2):as[i].x;
			as[i].x=(as[i].x>=MO)?(as[i].x-MO):as[i].x;
		}
	}

	// 逆变换 as[i] <- (1/n) \sum_j \zeta^(-ij) as[rev(j)]
	void ifft(num *as,int n) const{
		assert(!(n&(n-1)));
		assert(1<=n);
		assert(n<=1<<FFT_MAX);
		int m=1;
		if(m<n>>1){
			num prod=1U;
			for(int h=0,i0=0;i0<n;i0+=(m<<1)){
				for(int i=i0;i<i0+m;++i){
					const unsigned long long y=as[i].x+MO-as[i+m].x;
					as[i].x+=as[i+m].x;
					as[i+m].x=(prod.x*y)%MO;
				}
				prod*=INV_FFT_RATIOS[__builtin_ctz(++h)];
			}
			m<<=1;
		}
		for(;m<n>>1;m<<=1){
			num prod=1U;
			for(int h=0,i0=0;i0<n;i0+=(m<<1)){
				for(int i=i0;i<i0+(m>>1);++i){
					const unsigned long long y=as[i].x+MO2-as[i+m].x;
					as[i].x+=as[i+m].x;
					as[i].x=(as[i].x>=MO2)?(as[i].x-MO2):as[i].x;
					as[i+m].x=(prod.x*y)%MO;
				}
				for(int i=i0+(m>>1);i<i0+m;++i){
					const unsigned long long y=as[i].x+MO-as[i+m].x;
					as[i].x+=as[i+m].x;
					as[i+m].x=(prod.x*y)%MO;
				}
				prod*=INV_FFT_RATIOS[__builtin_ctz(++h)];
			}
		}
		if(m<n){
			for(int i=0;i<m;++i){
				const unsigned y=as[i].x+MO2-as[i+m].x;
				as[i].x+=as[i+m].x;
				as[i+m].x=y;
			}
		}
		const num invN=num(n).inv();
		for(int i=0;i<n;++i){
			as[i]*=invN;
		}
	}
};

template<unsigned MO>
vector<ModInt<MO>> convolution(const poly &f,const poly &g,int n){
	static const MTTNTT<MO> ntt;
	vector<ModInt<MO>> a(n);
	for(size_t i=0;i<f.size();++i) a[i]=f[i].x;
	ntt.fft(a.data(),n);
	if(&f==&g){
		for(auto &x:a) x*=x;
	} else{
		vector<ModInt<MO>> b(n);
		for(size_t i=0;i<g.size();++i) b[i]=g[i].x;
		ntt.fft(b.data(),n);
		for(int i=0;i<n;++i) a[i]*=b[i];
	}
	ntt.ifft(a.data(),n);
	a.resize(f.size()+g.size()-1);
	return a;
}

// 支持合数模，卷积长度至多为 2^23。
poly mtt_exact(const poly &f,const poly &g){
	if(f.empty()||g.empty()) return {};
	assert(f.size()+g.size()-1<=(1<<FFT_MAX));
	int m=f.size()+g.size()-1;
	poly h(m);
	if(min(f.size(),g.size())<=32){
		// 短边最多 32 项。以四行一组累加，4*(MOD-1)^2 + MOD-1 可用 ull 表示。
		const auto &x=f.size()<=g.size()?f:g;
		const auto &y=f.size()<=g.size()?g:f;
		int i=0;
		for(;i+4<=int(x.size());i+=4){
			for(int j=3;j<int(y.size());++j){
				ull v=h[i+j].x;
				for(int t=0;t<4;++t) v+=1ULL*x[i+t].x*y[j-t].x;
				h[i+j]=v;
			}
			for(int t=0;t<4;++t){
				for(int j=0;j<3-t;++j) h[i+t+j]+=x[i+t]*y[j];
				for(int j=int(y.size())-t;j<int(y.size());++j) h[i+t+j]+=x[i+t]*y[j];
			}
		}
		for(;i<int(x.size());++i)
			for(int j=0;j<int(y.size());++j) h[i+j]+=x[i]*y[j];
		return h;
	}
	constexpr unsigned mod1=998244353,mod2=167772161,mod3=469762049;
	constexpr unsigned long long mod12=1ull*mod1*mod2;
	static const unsigned inv1=ModInt<mod2>(mod1).inv().x;
	static const unsigned inv2=ModInt<mod3>(mod12).inv().x;
	assert((__int128)min(f.size(),g.size())*(MOD-1)*(MOD-1)<(__int128)mod12*mod3);
	int n=1;
	while(n<m) n<<=1;
	// 模数恰为变换质数，或系数上界足够小时，跳过多余的变换。
	auto convert=[&](const auto &values){
		for(int i=0;i<m;++i) h[i]=values[i].x;
	};
	if(MOD==mod2){
		convert(convolution<mod2>(f,g,n));
		return h;
	}
	if(MOD==mod3){
		convert(convolution<mod3>(f,g,n));
		return h;
	}
	auto a=convolution<mod1>(f,g,n);
	if(MOD==mod1){
		convert(a);
		return h;
	}
	// 按实际系数估计上界。即使目标模数很大，布尔多项式通常只需一次卷积。
	auto peak=[](const poly &x){
		unsigned value=0;
		for(const auto &v:x) value=max(value,v.x);
		return value;
	};
	unsigned x_max=peak(f),y_max=&f==&g?x_max:peak(g);
	__uint128_t bound=(__uint128_t)min(f.size(),g.size())*x_max*y_max;
	if(bound<mod1){
		convert(a);
		return h;
	}
	auto b=convolution<mod2>(f,g,n);
	auto low=[&](int i){
		ull t=(b[i].x+mod2-a[i].x%mod2)*1ull*inv1%mod2;
		return t*mod1+a[i].x;
	};
	if(bound<mod12){
		for(int i=0;i<m;++i) h[i]=low(i);
		return h;
	}
	auto c=convolution<mod3>(f,g,n);
	const ull scale=mod12%MOD;
	for(int i=0;i<m;++i){
		ull x=low(i),y=(c[i].x+mod3-x%mod3)*inv2%mod3;
		h[i]=x+scale*y;
	}
	return h;
}

// 二次格提升参考所提供的 cp-algorithms FFT。
#ifdef __clang__
#pragma clang attribute push(__attribute__((target("avx2,fma"))), apply_to = function)
#else
#pragma GCC push_options
#pragma GCC target("avx2,fma")
#pragma GCC optimize("O3", "no-unroll-loops")
#endif

struct MTTFFT{
	struct Point{
		vector<double> x,y;

		Point(int n):x(n),y(n){}
	};

	vector<double> w{1,1},v{0,0};
	unsigned mod=0,root=0,d=0;
	ll a=0,b=0,c=0,e=0;
	double scale=1;

	static unsigned power(unsigned x,unsigned k,unsigned p){
		unsigned y=1;
		for(;k;k>>=1,x=1ull*x*x%p)
			if(k&1) y=1ull*y*x%p;
		return y;
	}

	static unsigned sqrt(unsigned x,unsigned p){
		if(p%4==3) return power(x,(p+1)/4,p);
		unsigned q=p-1,z=2;
		int s=__builtin_ctz(q);
		q>>=s;
		while(power(z,(p-1)/2,p)!=p-1) z++;
		unsigned c=power(z,q,p),t=power(x,q,p),r=power(x,(q+1)/2,p);
		while(t!=1){
			int i=0;
			unsigned v=t;
			while(v!=1) v=1ull*v*v%p,i++;
			unsigned h=power(c,1u<<(s-i-1),p);
			r=1ull*r*h%p;
			c=1ull*h*h%p;
			t=1ull*t*c%p;
			s=i;
		}
		return r;
	}

	void setM(unsigned p){
		if(mod==p) return;
		mod=p;
		d=0;
		if(p<3||!(p&1)) return;
		for(ll i=3;i*i<=p;i+=2)
			if(p%i==0) return;
		for(unsigned i=1;i<min(p,256u);i++)
			if(power(p-i,(p-1)/2,p)==1){
				d=i;
				break;
			}
		if(!d) return;
		root=sqrt(p-d,p);
		scale=std::sqrt(double(d));
		__int128 x=p,y=0,z=-(ll)root,t=1;
		auto norm=[&](__int128 x,__int128 y){
			return x*x+d*y*y;
		};
		while(true){
			if(norm(x,y)>norm(z,t)) swap(x,z),swap(y,t);
			__int128 v=x*z+d*y*t,l=norm(x,y);
			__int128 k=(2*v+(v>=0?l:-l))/(2*l);
			if(!k||norm(z-k*x,t-k*y)>=norm(z,t)) break;
			z-=k*x;
			t-=k*y;
		}
		a=x;
		b=y;
		c=z;
		e=t;
		assert(abs(a*e-b*c)==p);
	}

	void setN(int n){
		for(int k=w.size();k<n;k<<=1){
			w.resize(k*2);
			v.resize(k*2);
			long double step=acosl(-1)/k;
			for(int i=k/2;i<k;i++){
				w[i*2]=w[i];
				v[i*2]=v[i];
				long double x=step*(2*i-k+1);
				w[i*2+1]=cosl(x);
				v[i*2+1]=sinl(x);
			}
		}
	}

	// 在寄存器内合并正变换最后两层和逆变换最初两层。
	template<bool inv>
	void leaf(double *px,double *py,int n){
		for(int i=0;i<n;i+=4){
			auto x=_mm256_loadu_pd(px+i);
			auto y=_mm256_loadu_pd(py+i);
			if constexpr(inv){
				auto u=_mm256_permute4x64_pd(x,0xb1);
				auto v=_mm256_permute4x64_pd(y,0xb1);
				x=_mm256_blend_pd(x+u,u-x,0xa);
				y=_mm256_blend_pd(y+v,v-y,0xa);
				u=x;
				x=_mm256_blend_pd(x,y,8);
				y=_mm256_blend_pd(y,-u,8);
				u=_mm256_permute4x64_pd(x,0x4e);
				v=_mm256_permute4x64_pd(y,0x4e);
				x=_mm256_blend_pd(x+u,u-x,0xc);
				y=_mm256_blend_pd(y+v,v-y,0xc);
			} else{
				auto u=_mm256_permute4x64_pd(x,0x4e);
				auto v=_mm256_permute4x64_pd(y,0x4e);
				x=_mm256_blend_pd(x+u,u-x,0xc);
				y=_mm256_blend_pd(y+v,v-y,0xc);
				u=x;
				x=_mm256_blend_pd(x,-y,8);
				y=_mm256_blend_pd(y,u,8);
				u=_mm256_permute4x64_pd(x,0xb1);
				v=_mm256_permute4x64_pd(y,0xb1);
				x=_mm256_blend_pd(x+u,u-x,0xa);
				y=_mm256_blend_pd(y+v,v-y,0xa);
			}
			_mm256_storeu_pd(px+i,x);
			_mm256_storeu_pd(py+i,y);
		}
	}

	// 正变换按频率抽取，逆变换按时间抽取。实部和虚部分开存放，省去重排。
	template<bool inv>
	void pass(double *px,double *py,int n,int k){
		for(int l=0;l<n;l+=k*2){
			int j=0;
			for(;j+3<k;j+=4){
				int i=l+j;
				auto x=_mm256_loadu_pd(px+i);
				auto y=_mm256_loadu_pd(py+i);
				auto z=_mm256_loadu_pd(px+i+k);
				auto t=_mm256_loadu_pd(py+i+k);
				auto u=_mm256_loadu_pd(w.data()+k+j);
				auto v0=_mm256_loadu_pd(v.data()+k+j);
				__m256d rx,ry,sx,sy;
				if(inv){
					auto p=_mm256_fmadd_pd(z,u,_mm256_mul_pd(t,v0));
					auto q=_mm256_fmsub_pd(t,u,_mm256_mul_pd(z,v0));
					rx=x+p;
					ry=y+q;
					sx=x-p;
					sy=y-q;
				} else{
					rx=x+z;
					ry=y+t;
					x-=z;
					y-=t;
					sx=_mm256_fmsub_pd(x,u,_mm256_mul_pd(y,v0));
					sy=_mm256_fmadd_pd(y,u,_mm256_mul_pd(x,v0));
				}
				_mm256_storeu_pd(px+i,rx);
				_mm256_storeu_pd(py+i,ry);
				_mm256_storeu_pd(px+i+k,sx);
				_mm256_storeu_pd(py+i+k,sy);
			}
		}
	}

	template<bool inv>
	void fft(Point &a){
		int n=a.x.size();
		setN(n);
		double *x=a.x.data(), *y=a.y.data();
		int block=min(n,8192);
		if constexpr(!inv)
			for(int k=n/2;k>=block;k>>=1) pass<false>(x,y,n,k);
		for(int i=0;i<n;i+=block){
			if constexpr(inv) leaf<true>(x+i,y+i,block);
			for(int k=inv?4:block/2;inv?k<block:k>=4;inv?k<<=1:k>>=1)
				pass<inv>(x+i,y+i,block,k);
			if constexpr(!inv) leaf<false>(x+i,y+i,block);
		}
		if constexpr(inv)
			for(int k=block;k<n;k<<=1) pass<true>(x,y,n,k);
	}

	static __m256d round(__m256d x){return _mm256_round_pd(x,_MM_FROUND_TO_NEAREST_INT|_MM_FROUND_NO_EXC);}

	// 独立随机舍入使提升后的系数大致以零为中心。
	void read(Point &f,const poly &g,ull seed){
		double det=double(a)*e-double(b)*c;
		auto qa=_mm256_set1_pd(e/det),qb=_mm256_set1_pd(-b/det);
		auto va=_mm256_set1_pd(a),vb=_mm256_set1_pd(b);
		auto vc=_mm256_set1_pd(c),ve=_mm256_set1_pd(e);
		auto vs=_mm256_set1_pd(scale),iv=_mm256_set1_pd(0x1p-32);
		__m256i state=_mm256_set_epi64x(seed+3,seed+2,seed+1,seed);
		int n=g.size(),i=0;
		for(;i+3<n;i+=4){
			state^=_mm256_slli_epi64(state,13);
			state^=_mm256_srli_epi64(state,7);
			state^=_mm256_slli_epi64(state,17);
			auto lo=_mm256_castsi256_si128(state);
			auto hi=_mm256_extracti128_si256(state,1);
			auto noise=_mm256_cvtepi32_pd(_mm_unpacklo_epi64(lo,hi))*iv;
			auto x=_mm256_cvtepi32_pd(_mm_loadu_si128((const __m128i *)(g.data()+i)));
			auto q=round(x*qa+noise),t=round(x*qb+noise);
			auto re=_mm256_fnmadd_pd(t,vc,_mm256_fnmadd_pd(q,va,x));
			auto im=_mm256_fnmadd_pd(t,ve,-q*vb)*vs;
			_mm256_storeu_pd(f.x.data()+i,re);
			_mm256_storeu_pd(f.y.data()+i,im);
		}
		for(;i<n;i++){
			seed^=seed<<13;
			seed^=seed>>7;
			seed^=seed<<17;
			double x=g[i].x,noise=int(seed)*0x1p-32;
			double q=nearbyint(x*e/det+noise),t=nearbyint(-x*b/det+noise);
			f.x[i]=x-q*a-t*c;
			f.y[i]=(-q*b-t*e)*scale;
		}
	}

	bool usable(int n,int m){
		setM(MOD);
		// 这是保守的经验界，不能保证浮点运算绝对精确。
		return d&&(__uint128_t)(n+m-1)*d*MOD*MOD<=((__uint128_t)1<<84);
	}

	poly mul(const poly &f,const poly &g){
		int m=f.size()+g.size()-1,n=1;
		while(n<m) n<<=1;
		Point a(n),b(n);
		read(a,f,0x123456789abcdefull);
		read(b,g,0xfedcba987654321ull);
		fft<false>(a);
		fft<false>(b);
		for(int i=0;i<n;i+=4){
			auto x=_mm256_loadu_pd(a.x.data()+i);
			auto y=_mm256_loadu_pd(a.y.data()+i);
			auto z=_mm256_loadu_pd(b.x.data()+i);
			auto t=_mm256_loadu_pd(b.y.data()+i);
			_mm256_storeu_pd(a.x.data()+i,_mm256_fmsub_pd(x,z,y*t));
			_mm256_storeu_pd(a.y.data()+i,_mm256_fmadd_pd(x,t,y*z));
		}
		fft<true>(a);
		poly h(m);
		for(int i=0;i<m;i++){
			ll x=llround(a.x[i]/n)%MOD,y=llround(a.y[i]/(n*scale))%MOD;
			h[i]=x+y*root;
		}
		return h;
	}
};

#ifdef __clang__
#pragma clang attribute pop
#else
#pragma GCC pop_options
#endif
MTTFFT mtt;

// 奇质数模优先用格上的 FFT，其他模数或过长的输入用精确 CRT。
poly operator*(const poly &f,const poly &g){
	if(f.empty()||g.empty()) return {};
	assert(f.size()+g.size()-1<=(1<<FFT_MAX));
	if(min(f.size(),g.size())<=32||MOD==998244353||MOD==167772161||MOD==469762049||
	    !mtt.usable(f.size(),g.size()))
		return mtt_exact(f,g);
	return mtt.mul(f,g);
}

// 转置乘法 (f/g)[i] = sum_j f[i+j]*g[j]。
// 互相关 h[i]=sum f[i+j]*g[j]，不表示多项式除法。
poly operator/(const poly &f,poly g){
	if(f.empty()||g.empty()) return poly(f.size());
	int m=g.size();
	reverse(g.begin(),g.end());
	g=f*g;
	return poly(g.begin()+m-1,g.end());
}

void operator+=(poly &f,const poly &g){
	if(f.size()<g.size()) f.resize(g.size());
	for(int i=0;i<(int)g.size();i++) f[i]+=g[i];
}

poly operator+(poly f,const poly &g){
	f+=g;
	return f;
}

void operator-=(poly &f,const poly &g){
	if(f.size()<g.size()) f.resize(g.size());
	for(int i=0;i<(int)g.size();i++) f[i]-=g[i];
}

poly operator-(poly f,const poly &g){
	f-=g;
	return f;
}

poly operator*(poly f,mint x){
	for(auto &y:f) y*=x;
	return f;
}

poly operator*(mint x,poly f){
	for(auto &y:f) y*=x;
	return f;
}

// 一趟 Horner 同时求 f(x) 和导数 f'(x)，O(n)。
pair<mint,mint> eval_deriv(const poly &f,mint x){
	mint y=0,dy=0;
	for(auto it=f.rbegin();it!=f.rend();++it){
		dy=dy*x+y;
		y=y*x+*it;
	}
	return {y,dy};
}

mint eval(const poly &f,mint x){return f(x);}

// 形式幂级数求逆，常数项必须可逆。
// 形式幂级数长度至多为 2^22，除数必须模 MOD 可逆。
poly inv(const poly &f){
	assert(!f.empty()&&f[0]&&f.size()<=(1<<(FFT_MAX-1)));
	int n=f.size();
	poly g{f[0].inv()};
	while((int)g.size()<n){
		int m=min(n,(int)g.size()*2);
		poly h=poly(f.begin(),f.begin()+m)*g;
		h.resize(m);
		for(auto &x:h) x=-x;
		h[0]+=2;
		g=g*h;
		g.resize(m);
	}
	return g;
}

poly diff(poly f){
	if(f.empty()) return {};
	for(int i=1;i<(int)f.size();i++) f[i-1]=f[i]*i;
	f.pop_back();
	return f;
}

poly integ(poly f){
	int n=f.size();
	init(n);
	f.resize(n+1);
	for(int i=n;i;i--) f[i]=f[i-1]*iv[i];
	f[0]=0;
	return f;
}

// 形式幂级数对数。要求 f[0]=1，积分所用分母均可逆。
poly ln(const poly &f){
	assert(!f.empty()&&f[0].x==1&&f.size()<(size_t)MOD&&f.size()<=(1<<(FFT_MAX-1)));
	poly g=diff(f)*inv(f);
	g.resize(f.size()-1);
	return integ(move(g));
}

// 形式幂级数指数。要求 f[0]=0，积分所用分母均可逆。
poly exp(const poly &f){
	assert(!f.empty()&&!f[0]&&f.size()<(size_t)MOD&&f.size()<=(1<<(FFT_MAX-1)));
	int n=f.size();
	poly g{1};
	while((int)g.size()<n){
		int m=min(n,(int)g.size()*2);
		poly h=g;
		h.resize(m);
		h=ln(h);
		for(int i=0;i<m;i++) h[i]=f[i]-h[i];
		h[0]+=1;
		g=g*h;
		g.resize(m);
	}
	return g;
}

struct PolyGCD{
	struct Mat{
		poly a{1},b,c,d{1};
	};

	static void trim(poly &a){
		while(!a.empty()&&!a.back()) a.pop_back();
	}

	static poly high(const poly &a,int k){return poly(a.begin()+min(k,(int)a.size()),a.end());}

	static void apply(const Mat &m,poly &a,poly &b){
		poly x=m.a*a+m.b*b,y=m.c*a+m.d*b;
		trim(x);
		trim(y);
		a=move(x);
		b=move(y);
	}

	static Mat mul(const Mat &x,const Mat &y){
		Mat z{x.a*y.a+x.b*y.c,x.a*y.b+x.b*y.d,x.c*y.a+x.d*y.c,x.c*y.b+x.d*y.d};
		trim(z.a);
		trim(z.b);
		trim(z.c);
		trim(z.d);
		return z;
	}

	static poly div(poly &a,const poly &b){
		int n=a.size(),m=b.size(),k=n-m+1;
		poly q(k);
		if(min(m,k)<=32){
			mint v=b.back().inv();
			for(int i=k-1;i>=0;i--){
				q[i]=a[i+m-1]*v;
				for(int j=0;j<m;j++) a[i+j]-=q[i]*b[j];
			}
		} else{
			poly x(a.rbegin(),a.rbegin()+k),y(b.rbegin(),b.rend());
			y.resize(k);
			q=x*inv(move(y));
			q.resize(k);
			reverse(q.begin(),q.end());
			a-=q*b;
		}
		a.resize(m-1);
		trim(a);
		return q;
	}

	static void step(Mat &m,poly &a,poly &b){
		poly q=div(a,b);
		swap(a,b);
		poly x=m.a-q*m.c,y=m.b-q*m.d;
		trim(x);
		trim(y);
		m.a=move(m.c);
		m.b=move(m.d);
		m.c=move(x);
		m.d=move(y);
	}

	static Mat solve(poly a,poly b){
		int k=(a.size()+1)/2;
		Mat m;
		if((int)b.size()<=k) return m;
		if(a.size()<=64){
			while((int)b.size()>k) step(m,a,b);
			return m;
		}
		m=solve(high(a,k),high(b,k));
		apply(m,a,b);
		if((int)b.size()<=k) return m;
		step(m,a,b);
		if((int)b.size()<=k) return m;
		int j=2*k-(int)a.size()+1;
		return mul(solve(high(a,j),high(b,j)),m);
	}
};

// 最短阶数 d=c.size()-1，满足 c[0]=1 且 i>=d 时 sum c[j]*a[i-j]=0。
// 半欧几里得算法，时间 O(n log² n)。模数须为质数，保留末尾的零。
poly bm(const poly &a){
	if(a.size()<=64){
		poly c{1},b{1};
		int len=0,shift=1;
		mint inv_d=1;
		for(int i=0;i<(int)a.size();i++){
			mint d=a[i];
			for(int j=1;j<=len;j++) d+=c[j]*a[i-j];
			if(!d){
				shift++;
				continue;
			}
			bool grow=2*len<=i;
			poly old;
			if(grow) old=c;
			mint v=d*inv_d;
			if(c.size()<b.size()+shift) c.resize(b.size()+shift);
			for(int j=0;j<(int)b.size();j++) c[j+shift]-=v*b[j];
			if(grow){
				len=i+1-len;
				b=move(old);
				inv_d=d.inv();
				shift=1;
			} else
				shift++;
		}
		c.resize(len+1);
		return c;
	}
	poly x(a.size()+1),y(a.rbegin(),a.rend());
	x.back()=1;
	PolyGCD::trim(y);
	if(y.empty()) return {1};
	auto m=PolyGCD::solve(x,y);
	PolyGCD::apply(m,x,y);
	while(y.size()>=m.d.size()) PolyGCD::step(m,x,y);
	poly c=move(m.d);
	assert(!c.empty()&&c.back());
	mint v=c.back().inv();
	reverse(c.begin(),c.end());
	for(mint &i:c) i*=v;
	return c;
}

// 返回 [x^k] f/g，要求 g[0] 可逆且 k>=0。
mint coef(poly numerator,poly denominator,ll k){
	assert(k>=0&&!denominator.empty()&&denominator[0]);
	auto take_parity=[](poly &f,int parity){
		size_t out=0;
		for(size_t i=parity;i<f.size();i+=2) f[out++]=f[i];
		f.resize(out);
	};
	// Bostan–Mori：Q(x)Q(-x) 只含偶次项。分子取与 k 同奇偶的项后，下标减半。
	while(k&&!numerator.empty()){
		if(k<(ll)numerator.size()) numerator.resize(k+1);
		if(k<(ll)denominator.size()) denominator.resize(k+1);
		poly reflected=denominator;
		for(size_t i=1;i<reflected.size();i+=2) reflected[i]=-reflected[i];
		numerator=move(numerator)*reflected;
		denominator=move(denominator)*move(reflected);
		take_parity(numerator,k&1);
		take_parity(denominator,0);
		k>>=1;
	}
	return numerator.empty()?mint(0):numerator[0]/denominator[0];
}

// 推出递推式后求第 k 项，从 0 编号。
// d 阶递推至少提供 2*d 项。
mint kth(poly f,ll k){
	assert(k>=0);
	if(k<(ll)f.size()) return f[k];
	poly g=bm(f);
	f.resize(g.size()-1);
	poly s=f*g;
	s.resize(g.size()-1);
	return coef(move(s),move(g),k);
}

// [x^0..x^(n-1)] f^k，非负整数幂。适用于合数模，约定 f^0=1。
// 时间 O(M(n) log(k+1))，每次实际卷积长度须在当前模板范围内。
// 例：pow_trunc(poly{0,1,1},2,4) 得到 {0,0,1,2}。
poly pow_trunc(const poly &f,ull k,int n){
	assert(n>=0);
	if(!n) return {};
	poly ans{1};
	if(!k){
		ans.resize(n);
		return ans;
	}
	int end=min<size_t>(n,f.size()),lo=0;
	while(lo<end&&!f[lo]) ++lo;
	if(lo==end||(lo&&k>(ull)(n-1)/lo)) return poly(n);
	// 写成 f=x^lo*g，提前扣除 k*lo 次幂；上面的除法判断保证乘积不会溢出。
	int skip=lo*k,keep=n-skip;
	end=min(end,lo+keep);
	while(end>lo&&!f[end-1]) --end;
	poly base(f.begin()+lo,f.begin()+end);
	// 第一个置位直接赋值，若它也是最后一个置位，则直接接管已有缓冲区。
	bool first=true;
	for(;k;k>>=1){
		if(k&1){
			if(first)
				ans=k==1?move(base):base;
			else
				ans=ans*base;
			first=false;
			if((int)ans.size()>keep) ans.resize(keep);
		}
		if(k>1){
			base=base*base;
			if((int)base.size()>keep) base.resize(keep);
		}
	}
	ans.insert(ans.begin(),skip,0);
	ans.resize(n);
	return ans;
}

// 求所有多项式的积，空集合返回 {1}。
// 每次先合并最短的两个多项式，传入 move(a) 可省去输入拷贝。
poly prod(vector<poly> factors){
	using T=poly::value_type;
	using Entry=pair<size_t,int>;
	assert(factors.size()<=INT_MAX);
	priority_queue<Entry,vector<Entry>,greater<Entry>> shortest;
	T scale=1;
	size_t length=1;
	for(int i=0;i<(int)factors.size();++i){
		const auto &f=factors[i];
		if(f.empty()) return {};
		assert(f.size()-1<=poly().max_size()-length);
		length+=f.size()-1;
		if(f.size()==1)
			scale*=f[0];
		else
			shortest.emplace(f.size(),i);
	}
	// 常数因子只在最后统一乘一次。即使乘积为零也保留完整的输出长度。
	if(!scale) return poly(length);
	if(shortest.empty()) return {scale};
	auto pop_index=[&]{
		int id=shortest.top().second;
		shortest.pop();
		return id;
	};
	while(shortest.size()>1){
		int left=pop_index(),right=pop_index();
		factors[left]=move(factors[left])*move(factors[right]);
		poly().swap(factors[right]);
		shortest.emplace(factors[left].size(),left);
	}
	poly &result=factors[shortest.top().second];
	if(scale!=T(1))
		for(T &x:result) x*=scale;
	return move(result);
}

// FFT 存在舍入风险，需要精确卷积时使用 mtt_exact(f,g)。
} // 命名空间 mtt_fast

// 同名短写归最先粘贴的版本。混用时用 mtt_fast:: 限定本版接口。
#ifndef OTOMACHI_POLY_ALIAS
#define OTOMACHI_POLY_ALIAS
using mtt_fast::coef,mtt_fast::kth,mtt_fast::pow_trunc,mtt_fast::prod;
using mtt_fast::diff,mtt_fast::integ,mtt_fast::ln,mtt_fast::exp,mtt_fast::FFT_MAX;
using mtt_fast::MTTFFT,mtt_fast::mtt_exact;
using mtt_fast::MTTNTT,mtt_fast::convolution;
using mtt_fast::poly,mtt_fast::Poly;
using mtt_fast::PolyGCD,mtt_fast::bm,mtt_fast::eval,mtt_fast::eval_deriv;
#endif
#ifndef OTOMACHI_MOD_INT_ALIAS
#define OTOMACHI_MOD_INT_ALIAS
using mtt_fast::ModInt;
#endif
#ifndef OTOMACHI_MINT_ALIAS
#define OTOMACHI_MINT_ALIAS
using mtt_fast::mint,mtt_fast::MOD,mtt_fast::fac,mtt_fast::ifac,mtt_fast::iv,mtt_fast::C,mtt_fast::binom;
#endif
#ifndef OTOMACHI_INIT_ALIAS
#define OTOMACHI_INIT_ALIAS
using mtt_fast::init;
#endif
#ifndef OTOMACHI_INV_ALIAS
#define OTOMACHI_INV_ALIAS
using mtt_fast::inv;
#endif

#endif
