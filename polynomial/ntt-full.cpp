#ifndef OTOMACHI_POLYNOMIAL_NTT_FULL_CPP
#define OTOMACHI_POLYNOMIAL_NTT_FULL_CPP

////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/polynomial/ntt-full.cpp
//
////////////////////////////////////////////////////////////////
// ntt_full::poly f{1,2},g{3,4}; auto h=f*g;
namespace ntt_full{
template<unsigned _M>
struct ModInt{
	static constexpr unsigned MOD=_M;
	static_assert(1<MOD&&MOD<=INT_MAX);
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
		x=static_cast<unsigned long long>(x)*a.x%MOD;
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

//////////////////////////////////////////////////////////////////

const int MOD=998244353;
using mint=ModInt<MOD>;
vector<mint> fac{1},ifac{1},iv{0,1};

void init(int n=0){
	assert(0<=n&&n<MOD);
	int m=fac.size();
	if(n<m) return;
	n=max(n,(int)min(2ll*m,(ll)MOD-1));
	fac.resize(n+1);
	ifac.resize(n+1);
	iv.resize(max(n+1,2));
	for(int i=m;i<=n;i++){
		fac[i]=fac[i-1]*i;
		if(i>1) iv[i]=-(MOD/i)*iv[MOD%i];
		ifac[i]=ifac[i-1]*iv[i];
	}
}

inline mint C(int x,int y){
	// 从 y 个元素中选出 x 个。
	if(x<0||y<x) return 0;
	init(y);
	return fac[y]*ifac[x]*ifac[y-x];
}

inline mint binom(int y,int x){return C(x,y);}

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

// NTT 单位根与蝶形更新所用的比值。
constexpr unsigned MO=998244353U;
constexpr unsigned MO2=2U*MO;
constexpr int FFT_MAX=23;
constexpr array<mint,FFT_MAX+1> FFT_ROOTS={1U,998244352U,911660635U,372528824U,929031873U,452798380U,
    922799308U,781712469U,476477967U,166035806U,258648936U,584193783U,63912897U,350007156U,666702199U,
    968855178U,629671588U,24514907U,996173970U,363395222U,565042129U,733596141U,267099868U,15311432U};
constexpr array<mint,FFT_MAX+1> INV_FFT_ROOTS={1U,998244352U,86583718U,509520358U,337190230U,87557064U,
    609441965U,135236158U,304459705U,685443576U,381598368U,335559352U,129292727U,358024708U,814576206U,
    708402881U,283043518U,3707709U,121392023U,704923114U,950391366U,428961804U,382752275U,469870224U};
constexpr array<mint,FFT_MAX> FFT_RATIOS={911660635U,509520358U,369330050U,332049552U,983190778U,123842337U,
    238493703U,975955924U,603855026U,856644456U,131300601U,842657263U,730768835U,942482514U,806263778U,
    151565301U,510815449U,503497456U,743006876U,741047443U,56250497U,867605899U};
constexpr array<mint,FFT_MAX> INV_FFT_RATIOS={86583718U,372528824U,373294451U,645684063U,112220581U,692852209U,
    155456985U,797128860U,90816748U,860285882U,927414960U,354738543U,109331171U,293255632U,535113200U,
    308540755U,121186627U,608385704U,438932459U,359477183U,824071951U,103369235U};

// 正变换 as[rev(i)] <- \sum_j \zeta^(ij) as[j]
void fft(mint *as,int n){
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
		mint prod=1U;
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
			mint prod=1U;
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
			mint prod=1U;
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
void ifft(mint *as,int n){
	assert(!(n&(n-1)));
	assert(1<=n);
	assert(n<=1<<FFT_MAX);
	int m=1;
	if(m<n>>1){
		mint prod=1U;
		for(int h=0,i0=0;i0<n;i0+=(m<<1)){
			for(int i=i0;i<i0+m;++i){
				// < 2 MO
				const unsigned long long y=as[i].x+MO-as[i+m].x;
				as[i].x+=as[i+m].x;          // < 2 MO
				as[i+m].x=(prod.x*y)%MO; // < MO
			}
			prod*=INV_FFT_RATIOS[__builtin_ctz(++h)];
		}
		m<<=1;
	}
	for(;m<n>>1;m<<=1){
		mint prod=1U;
		for(int h=0,i0=0;i0<n;i0+=(m<<1)){
			for(int i=i0;i<i0+(m>>1);++i){
				// < 4 MO
				const unsigned long long y=as[i].x+MO2-as[i+m].x;
				as[i].x+=as[i+m].x; // < 4 MO
				// < 2 MO
				as[i].x=(as[i].x>=MO2)?(as[i].x-MO2):as[i].x;
				as[i+m].x=(prod.x*y)%MO; // < MO
			}
			for(int i=i0+(m>>1);i<i0+m;++i){
				// < 2 MO
				const unsigned long long y=as[i].x+MO-as[i+m].x;
				as[i].x+=as[i+m].x;          // < 2 MO
				as[i+m].x=(prod.x*y)%MO; // < MO
			}
			prod*=INV_FFT_RATIOS[__builtin_ctz(++h)];
		}
	}
	if(m<n){
		for(int i=0;i<m;++i){
			const unsigned y=as[i].x+MO2-as[i+m].x; // < 4 MO
			as[i].x+=as[i+m].x;                         // < 4 MO
			as[i+m].x=y;                                // < 4 MO
		}
	}
	const mint invN=mint(n).inv();
	for(int i=0;i<n;++i){
		as[i]*=invN;
	}
}

void fft(poly &as){fft(as.data(),as.size());}

void ifft(poly &as){ifft(as.data(),as.size());}

// ----------------------------------------------------------------

poly operator*(const poly &f,const poly &g){
	if(f.empty()||g.empty()) return {};
	assert(f.size()+g.size()-1<=(1<<FFT_MAX));
	if(min(f.size(),g.size())<=32){
		poly h(f.size()+g.size()-1);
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
	int n=f.size()+g.size()-1,len=1;
	while(len<n) len<<=1;
	poly a(len);
	copy(f.begin(),f.end(),a.begin());
	fft(a);
	if(&f==&g){
		for(auto &x:a) x*=x;
	} else{
		poly b(len);
		copy(g.begin(),g.end(),b.begin());
		fft(b);
		for(int i=0;i<len;++i) a[i]*=b[i];
	}
	ifft(a);
	a.resize(n);
	return a;
}

// 互相关 h[i]=sum f[i+j]*g[j]，不表示多项式除法。
poly operator/(poly f,poly g){
	if(f.empty()||g.empty()) return poly(f.size());
	int m=g.size();
	reverse(g.begin(),g.end());
	g=f*g;
	for(int i=0;i<(int)f.size();i++) f[i]=g[i+m-1];
	return f;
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
	for(mint &i:f) i*=x;
	return f;
}

poly operator*(mint x,poly f){
	for(mint &i:f) i*=x;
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

// 形式幂级数求逆，每轮只计算新增加的高半段。
poly inv(poly f){
	assert(!f.empty()&&f[0]&&f.size()<=(1<<FFT_MAX));
	int n=f.size();
	poly g{f[0].inv()},a,b;
	for(int m=1;m<n;m<<=1){
		int t=m<<1;
		a.assign(f.begin(),f.begin()+min(n,t));
		a.resize(t);
		b=g;
		b.resize(t);
		fft(a);
		fft(b);
		for(int i=0;i<t;i++) a[i]*=b[i];
		ifft(a);
		fill(a.begin(),a.begin()+m,0);
		fft(a);
		for(int i=0;i<t;i++) a[i]*=b[i];
		ifft(a);
		g.resize(min(n,t));
		for(int i=m;i<(int)g.size();i++) g[i]=-a[i];
	}
	return g;
}

poly integ(poly f){
	int n=f.size();
	ntt_full::init(n);
	f.resize(n+1);
	for(int i=n;i>=1;i--) f[i]=f[i-1]*ntt_full::iv[i];
	f[0]=0;
	return f;
}

poly diff(poly f){
	if(f.empty()) return {};
	int n=f.size();
	for(int i=0;i<n-1;i++) f[i]=f[i+1]*(i+1);
	f.pop_back();
	return f;
}

// 形式幂级数对数。要求 f[0]=1，积分所用分母均可逆。
poly ln(poly f){
	assert(!f.empty()&&f[0].x==1);
	int n=f.size();
	poly g=diff(f)*inv(f);
	g.resize(n-1);
	return integ(move(g));
}

// 形式幂级数指数。要求 f[0]=0，积分所用分母均可逆。
poly exp(poly f){
	assert(!f.empty()&&!f[0]);
	int n=f.size();
	poly g{1};
	// 倍增公式 exp(f)=g*(1+f-ln(g)) mod x^(2*m)。
	for(int m=1;m<n;m<<=1){
		int t=min(n,m<<1);
		g.resize(t);
		poly h=ln(g),a(t-m);
		for(int i=m;i<t;i++) a[i-m]=f[i]-h[i];
		g.resize(m);
		a=g*a;
		g.resize(t);
		for(int i=m;i<t;i++) g[i]=a[i-m];
	}
	return g;
}

// 要求 f[0]=1，选取常数项为 1 的平方根。
poly sqrt(poly f){
	assert(!f.empty()&&f[0].x==1);
	int n=f.size();
	poly g{1};
	mint v=mint(2).inv();
	for(int m=1;m<n;m<<=1){
		int t=min(n,m<<1);
		g.resize(t);
		poly h=poly(f.begin(),f.begin()+t)*inv(g);
		for(int i=m;i<t;i++) g[i]=h[i]*v;
	}
	return g;
}

// 多项式除法，满足 f=q*g+r，要求 g.back()!=0。
void divmod(poly f,poly g,poly &q,poly &r){
	assert(!g.empty()&&g.back()&&(&q!=&r));
	if(f.size()<g.size()){
		q={0};
		r=move(f);
		return;
	}
	int n=f.size(),m=g.size(),k=n-m+1;
	poly a(f.rbegin(),f.rbegin()+k),b(g.rbegin(),g.rend());
	b.resize(k);
	q=a*inv(b);
	q.resize(k);
	reverse(q.begin(),q.end());
	b=q*g;
	r.resize(m-1);
	for(int i=0;i<m-1;i++) r[i]=f[i]-b[i];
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
		int k=max({m.a.size(),m.b.size(),m.c.size(),m.d.size()});
		if(k>64&&min(a.size(),b.size())>64){
			int len=k+max(a.size(),b.size())-1,n=1;
			while(n<len) n<<=1;
			array<poly,4> f{m.a,m.b,m.c,m.d};
			for(poly &v:f){
				v.resize(n);
				fft(v);
			}
			a.resize(n);
			b.resize(n);
			fft(a);
			fft(b);
			for(int i=0;i<n;i++){
				mint x=f[0][i]*a[i]+f[1][i]*b[i];
				b[i]=f[2][i]*a[i]+f[3][i]*b[i];
				a[i]=x;
			}
			ifft(a);
			ifft(b);
			a.resize(len);
			b.resize(len);
			trim(a);
			trim(b);
			return;
		}
		poly x=m.a*a+m.b*b,y=m.c*a+m.d*b;
		trim(x);
		trim(y);
		a=move(x);
		b=move(y);
	}

	static Mat mul(const Mat &x,const Mat &y){
		int k=max({x.a.size(),x.b.size(),x.c.size(),x.d.size()});
		int l=max({y.a.size(),y.b.size(),y.c.size(),y.d.size()});
		if(min(k,l)>64){
			int len=k+l-1,n=1;
			while(n<len) n<<=1;
			array<poly,4> a{x.a,x.b,x.c,x.d},b{y.a,y.b,y.c,y.d},c;
			for(poly &v:a){
				v.resize(n);
				fft(v);
			}
			for(poly &v:b){
				v.resize(n);
				fft(v);
			}
			for(int i=0;i<4;i++){
				c[i].resize(n);
				for(int j=0;j<n;j++)
					c[i][j]=a[i/2*2][j]*b[i%2][j]+a[i/2*2+1][j]*b[i%2+2][j];
				ifft(c[i]);
				c[i].resize(len);
				trim(c[i]);
			}
			return {move(c[0]),move(c[1]),move(c[2]),move(c[3])};
		}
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
// 半欧几里得算法，时间 O(n log² n)。在域上运算，保留末尾的零。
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
		// 位逆序频谱中相邻两点正好是 w 和 -w。两式共用 Q 的频谱，
		// 分母仅含偶次项，取每对的乘积后做半长逆变换即可。
		if(denominator.size()>32&&numerator.size()<=2*denominator.size()){
			int n=numerator.size()+denominator.size()-1;
			int m=denominator.size(),len=1;
			while(len<max(n,2*m-1)) len*=2;
			numerator.resize(len);
			denominator.resize(len);
			fft(numerator);
			fft(denominator);
			for(int i=0;i<len;i+=2){
				numerator[i]*=denominator[i+1];
				numerator[i+1]*=denominator[i];
				denominator[i/2]=denominator[i]*denominator[i+1];
			}
			denominator.resize(len/2);
			ifft(numerator);
			ifft(denominator);
			numerator.resize(n);
			denominator.resize(m);
			take_parity(numerator,k&1);
			k>>=1;
			continue;
		}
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

// 直接访问 fac、ifac 或 iv 前先调用 init(n)。

// 多点求值和插值共用乘积树，系数从低次到高次存放。
struct PolyTree{
private:
	int n=0;
	poly x,ig;
	vector<poly> g;

	void build(int u,int l,int r){
		if(l==r){
			g[u]={-x[l],1};
			return;
		}
		int m=(l+r)>>1,v=u+2*(m-l+1);
		build(u+1,l,m);
		build(v,m+1,r);
		g[u]=g[u+1]*g[v];
	}

	// 与翻转后的 b 做互相关，取前 k 项。
	static poly down(const poly &a,const poly &b,int k){
		k=min(k,(int)a.size());
		int m=b.size()-1;
		if(k<=32){
			poly c(k);
			for(int i=0;i<k;i++)
				for(int j=0;j<=m&&i+j<(int)a.size();j++) c[i]+=a[i+j]*b[m-j];
			return c;
		}
		poly c=a*b;
		return poly(c.begin()+m,c.begin()+m+k);
	}

	// 根节点的互相关过长时，仍遵守原变换长度限制。
	static poly rem(poly a,const poly &b){
		if(a.size()<b.size()) return a;
		int k=a.size()-b.size()+1;
		poly q(a.rbegin(),a.rbegin()+k),v(b.rbegin(),b.rend());
		v.resize(k);
		q=q*inv(v);
		q.resize(k);
		reverse(q.begin(),q.end());
		q=q*b;
		a.resize(b.size()-1);
		for(int i=0;i<(int)a.size();i++) a[i]-=q[i];
		return a;
	}

	void eval_rem(poly a,int u,int l,int r,poly &ans) const{
		if(r-l<32){
			for(int i=l;i<=r;i++) ans[i]=ntt_full::eval(a,x[i]);
			return;
		}
		int m=(l+r)>>1,v=u+2*(m-l+1);
		eval_rem(rem(a,g[u+1]),u+1,l,m,ans);
		eval_rem(rem(move(a),g[v]),v,m+1,r,ans);
	}

	void eval(poly a,int u,int l,int r,poly &ans) const{
		if(a.empty()) return;
		if(l==r){
			ans[l]=a[0];
			return;
		}
		int m=(l+r)>>1,v=u+2*(m-l+1);
		eval(down(a,g[v],m-l+1),u+1,l,m,ans);
		eval(down(a,g[u+1],r-m),v,m+1,r,ans);
	}

	poly join(const poly &a,int u,int l,int r) const{
		if(l==r) return {a[l]};
		int m=(l+r)>>1,v=u+2*(m-l+1);
		return join(a,u+1,l,m)*g[v]+join(a,v,m+1,r)*g[u+1];
	}

public:
	PolyTree()=default;

	explicit PolyTree(poly a){set(move(a));}

	// 重设求值点。传入空序列时清空树和缓存。
	void set(poly a={}){
		assert(a.size()<(1u<<23));
		x=move(a);
		n=x.size();
		ig.clear();
		g.clear();
		if(n){
			g.resize(2*n-1);
			build(0,0,n-1);
		}
	}

	// 求 f(x[i])，允许重复求值点。时间 O(M(m)+M(n)log(n))，m=f.size()。
	// 根节点只求一次逆，之后用转置乘法。求值点不变时复用缓存。
	poly eval(const poly &f){
		poly ans(n);
		if(!n||f.empty()) return ans;
		if(n<=32||f.size()<=32){
			for(int i=0;i<n;i++) ans[i]=ntt_full::eval(f,x[i]);
			return ans;
		}
		int m=f.size();
		if(m>(1<<22)){
			eval_rem(f,0,0,n-1,ans);
			return ans;
		}
		if((int)ig.size()<m){
			poly a(g[0].rbegin(),g[0].rend());
			a.resize(m);
			ig=inv(a);
		}
		poly a(ig.begin(),ig.begin()+m);
		reverse(a.begin(),a.end());
		eval(down(f,a,n),0,0,n-1,ans);
		return ans;
	}

	// 返回通过各点 (x[i],y[i]) 的 n 个插值系数，横坐标的两两之差必须可逆。
	// 时间 O(n log² n)，空间 O(n log n)。空输入返回空序列。
	poly interp(const poly &y){
		assert(y.size()==x.size());
		if(!n) return {};
		poly d=eval(diff(g[0])),pre(n+1,1);
		for(int i=0;i<n;i++){
			assert(d[i]);
			pre[i+1]=pre[i]*d[i];
		}
		mint v=pre[n].inv();
		for(int i=n-1;i>=0;i--){
			mint t=v*pre[i];
			v*=d[i];
			d[i]=y[i]*t;
		}
		return join(d,0,0,n-1);
	}
};

// 单次多点求值。多次使用相同的求值点时复用 PolyTree。
poly eval(poly f,poly x){
	if(x.size()<=32||f.size()<=32){
		poly ans(x.size());
		for(int i=0;i<(int)x.size();i++) ans[i]=eval(f,x[i]);
		return ans;
	}
	return PolyTree(move(x)).eval(f);
}

struct PolyComp{
	static void solve(poly &x,const poly &f,int m,int n,mint w){
		int o=m*n;
		if(n==1){
			if(!w){
				x=f;
				x.resize(o);
				return;
			}
			init(2*m-1);
			x.resize(m+1);
			mint v=ifac[m-1];
			for(int i=0;i<=m;i++){
				x[m-i]=v*fac[m-1+i]*ifac[i];
				v*=w;
			}
			x=x*f;
			x.erase(x.begin(),x.begin()+m);
			x.resize(o);
			return;
		}
		poly y(4*o),z(2*o),u(2*o);
		for(int i=0;i<m;i++) copy_n(x.begin()+i*n,n,y.begin()+2*i*n);
		y[2*o]=1;
		fft(y);
		for(int i=0;i<2*o;i++) z[i]=y[2*i]*y[2*i+1];
		ifft(z);
		z[0]-=1;
		for(int i=1;i<2*m;i++) copy_n(z.begin()+i*n,n/2,z.begin()+i*(n/2));
		z.resize(o);
		solve(z,f,2*m,n/2,w);
		for(int i=0;i<2*m;i++) copy_n(z.begin()+i*(n/2),n/2,u.begin()+i*n);
		fft(u);
		x.resize(4*o);
		for(int i=0;i<2*o;i++){
			x[2*i]=y[2*i+1]*u[i];
			x[2*i+1]=y[2*i]*u[i];
		}
		ifft(x);
		for(int i=0;i<m;i++) copy_n(x.begin()+2*(i+m)*n,n,x.begin()+i*n);
		x.resize(o);
	}
};

// 求 f(g(x)) mod x^n，n 默认为 f.size()。允许 g[0] 非零。
// 时间 O(k log² k)，k=max(n,f.size())，至多支持 2^21 个系数。
poly compose(poly f,const poly &g,int n=-1){
	if(n<0) n=f.size();
	assert(0<=n&&n<=(1<<21));
	if(!n) return {};
	mint w=g.empty()?mint(0):g[0];
	if(!w&&f.size()>(size_t)n) f.resize(n);
	assert(f.size()<=(1<<21));
	if(f.empty()) return poly(n);
	if(n<=32){
		poly x(n),y(n);
		for(int i=(int)f.size()-1;i>=0;i--){
			fill(y.begin(),y.end(),0);
			for(int j=0;j<n;j++)
				for(int k=0;k<min(n-j,(int)g.size());k++) y[j+k]+=x[j]*g[k];
			y[0]+=f[i];
			swap(x,y);
		}
		return x;
	}
	int k=1;
	while(k<max(n,(int)f.size())) k<<=1;
	poly x(k);
	for(int i=0;i<min(n,(int)g.size());i++) x[i]=-g[i];
	PolyComp::solve(x,f,1,k,w);
	x.resize(n);
	return x;
}

// 求满足 g(0)=0、f(g(x))=x mod x^n 的 g。要求 f[0]=0，且 f[1] 和 1..n-1 可逆。
// 时间 O(n log² n)，空间 O(n)。n 默认为 f.size()。
poly revert(poly f,int n=-1){
	if(n<0) n=f.size();
	assert(0<=n&&n<=(1<<21));
	if(!n) return {};
	assert(f.empty()||!f[0]);
	if(n==1) return {0};
	assert(f.size()>1&&f[1]);
	if(n==2) return {0,f[1].inv()};
	f.resize(n);
	int len=1;
	while(len<n) len<<=1;
	poly x(2*len),y(2*len),u(4*len),v(4*len),rt(2*len);
	rt[0]=1;
	for(int i=1;i<2*len;i<<=1){
		mint w=mint(3).pow((MOD-1)/(4*i)).inv();
		for(int j=0;j<i;j++) rt[i+j]=rt[j]*w;
	}
	mint w=f[1].inv(),p=-1,c=mint(2).inv();
	for(int i=1;i<n;i++){
		p*=w;
		x[i]=f[i]*p;
	}
	y[0]=1;
	int j=1;
	for(int i=n;i>1;j<<=1){
		int o=(i+1)/2,m=1;
		while(m<4*i*j) m<<=1;
		u.assign(m,0);
		v.assign(m,0);
		for(int k=0;k<j;k++){
			copy_n(x.begin()+i*k,i,u.begin()+2*i*k);
			copy_n(y.begin()+i*k,i,v.begin()+2*i*k);
		}
		u[2*i*j]=1;
		fft(u);
		fft(v);
		x.resize(m/2);
		y.resize(m/2);
		for(int k=0;k<m/2;k++){
			x[k]=u[2*k]*u[2*k+1];
			mint a=u[2*k+1]*v[2*k],b=u[2*k]*v[2*k+1];
			y[k]=(i&1)?(a+b)*c:(a-b)*rt[k]*c;
		}
		ifft(x);
		ifft(y);
		if(4*i*j==m) x[0]-=1;
		for(int k=1;k<2*j;k++){
			copy_n(x.begin()+i*k,o,x.begin()+o*k);
			copy_n(y.begin()+i*k,o,y.begin()+o*k);
		}
		i=o;
	}
	y.resize(j);
	reverse(y.begin(),y.end());
	y.resize(n);
	init(n-1);
	for(int i=1;i<n;i++) y[i]*=(n-1)*iv[i];
	reverse(y.begin(),y.end());
	y.resize(n-1);
	y=exp(ln(move(y))*(-iv[n-1]))*w;
	y.insert(y.begin(),0);
	return y;
}

// 插值任意给定的点，返回次数小于 n 的多项式的 n 个系数。
// 时间 O(n log² n)，空间 O(n log n)。横坐标的两两之差必须可逆。
poly interp(vector<mint> x,vector<mint> y){return PolyTree(move(x)).interp(y);}

// 返回 f(exp(x)) mod x^n，n=f.size()，要求 1..n-1 可逆。
// 也可用于求 i![x^i]f(exp(x))=sum_j f[j]*j^i，时间 O(n log² n)。
poly compose_exp(poly f){
	int n=f.size();
	if(!n) return {};
	init(n-1);
	function<pair<poly,poly>(int,int)> solve=[&](int l,int r){
		if(l==r) return make_pair(poly{f[l]},poly{1,-mint(l)});
		int m=(l+r)/2;
		auto a=solve(l,m),b=solve(m+1,r);
		return make_pair(a.first*b.second+b.first*a.second,a.second*b.second);
	};
	auto a=solve(0,n-1);
	poly g=a.first*inv(a.second);
	g.resize(n);
	for(int i=0;i<n;i++) g[i]*=ifac[i];
	return g;
}

// 各变换保持长度 n=a.size()，要求 1..n-1 可逆。
// 计算 b[i]=sum_{j<=i} C(i,j)*c^(i-j)*a[j]，时间 O(n log n)。
// upper=true 时 b[i]=sum_{j>=i} C(j,i)*c^(j-i)*a[j]=[x^i]a(x+c)。
// c=1 为正变换，c=-1 为逆变换。一般情形下用 -c 还原。
// 下三角变换对所有子集累加权值。上三角变换选出 i 个标记性质，
// 取 c=-1 可还原恰好满足 i 个性质的方案数。
poly binom_transform(poly a,mint c=1,bool upper=false){
	int n=a.size();
	if(!n) return {};
	init(n-1);
	poly b(n);
	mint p=1;
	for(int i=0;i<n;i++){
		a[i]*=upper?fac[i]:ifac[i];
		b[i]=p*ifac[i];
		p*=c;
	}
	if(upper) reverse(a.begin(),a.end());
	a=a*b;
	a.resize(n);
	if(upper) reverse(a.begin(),a.end());
	for(int i=0;i<n;i++) a[i]*=upper?ifac[i]:fac[i];
	return a;
}

// b[i]=sum_{j<=i} (-1)^j*C(i,j)*a[j]，连续做两次还原 a。
// upper=true 时枚举 j>=i，使用 C(j,i)，符号仍为 (-1)^j。
poly binom_involution(poly a,bool upper=false){
	for(int i=1;i<(int)a.size();i+=2) a[i]=-a[i];
	return binom_transform(move(a),1,upper);
}

// c(i,j) 为无符号第一类斯特林数，S(i,j) 为第二类斯特林数。
// kind=1 时 b[i]=sum c(i,j)*a[j]，逆变换用 (-1)^(i-j)*S(i,j)。
// kind=2 时 b[i]=sum S(i,j)*a[j]，逆变换用 (-1)^(i-j)*c(i,j)。
// 默认 0<=j<=i。upper=true 时使用转置矩阵，此时 i<=j<n。
// 下三角变换 kind=1，将幂和转为上升阶乘和。inverse=true 时做逆变换。
// 下三角变换 kind=2，划分为 j 个集合时权值为 a[j]。
// 下三角逆变换 kind=2，将幂和转为下降阶乘和。
// 上三角变换 kind=2，将幂系数转为下降阶乘系数。
// 上三角变换 kind=1，将上升阶乘系数转为幂系数。
// 返回值不除以阶乘，时间 O(n log² n)。
poly stirling_transform(poly a,int kind=2,bool inverse=false,bool upper=false){
	assert(kind==1||kind==2);
	int n=a.size();
	if(!n) return {};
	init(n-1);
	bool first=(kind==1)!=inverse;
	if(upper){
		if(first){
			function<pair<poly,poly>(int,int)> solve=[&](int l,int r){
				if(l==r) return make_pair(poly{inverse?-mint(l):mint(l),1},poly{a[l]});
				int m=(l+r)/2;
				auto x=solve(l,m),y=solve(m+1,r);
				return make_pair(x.first*y.first,x.second+x.first*y.second);
			};
			a=solve(0,n-1).second;
			a.resize(n);
			return a;
		}
		poly x(n);
		for(int i=0;i<n;i++) x[i]=inverse?-mint(i):mint(i);
		a=binom_transform(eval(move(a),move(x)),-1);
		for(int i=0;i<n;i++){
			a[i]*=ifac[i];
			if(inverse&&(i&1)) a[i]=-a[i];
		}
		return a;
	}
	poly g(n);
	for(int i=0;i<n;i++) a[i]*=ifac[i];
	for(int i=1;i<n;i++){
		g[i]=first?iv[i]:ifac[i];
		if(inverse&&!(i&1)) g[i]=-g[i];
	}
	a=compose(move(a),g,n);
	for(int i=0;i<n;i++) a[i]*=fac[i];
	return a;
}

// 第一类无符号斯特林数第 n 行 {c(n,0),...,c(n,n)}，即 x*(x+1)*...*(x+n-1) 的各项系数。
// sign=true 时返回 s(n,k)=(-1)^(n-k)*c(n,k)，对应下降阶乘。
// 时间 O(n log n)，要求 1..n 可逆，n=0 时返回 {1}。
poly stirling1(int n,bool sign=false){
	assert(n>=0);
	if(!n) return {1};
	init(n);
	poly a{1};
	for(int k=31-__builtin_clz((unsigned)n);k>=0;k--){
		int m=a.size()-1;
		a=a*binom_transform(a,mint(m),true);
		if(n>>k&1){
			a.push_back(0);
			for(int i=(int)a.size()-1;i>0;i--) a[i]=a[i-1]+a[i]*mint(2*m);
			a[0]*=mint(2*m);
		}
	}
	if(sign)
		for(int i=0;i<=n;i++)
			if((n-i)&1) a[i]=-a[i];
	return a;
}

// 第二类斯特林数第 n 行 {S(n,0),...,S(n,n)}，把 n 个标号元素划分为 k 个非空集合。
// 时间 O(n log n)，要求 1..n 可逆，n=0 时返回 {1}。
poly stirling2(int n){
	assert(n>=0);
	init(n);
	poly a(n+1),b(n+1);
	for(int i=0;i<=n;i++){
		a[i]=mint(i).pow(n)*ifac[i];
		b[i]=(i&1)?-ifac[i]:ifac[i];
	}
	a=a*b;
	a.resize(n+1);
	return a;
}

// 取一列。kind=1 返回 c(i,k)，kind=2 返回 S(i,k)，其中 0<=i<=n。
// sign=true 仅适用于 kind=1，返回 (-1)^(i-k)*c(i,k)。
// 时间 O(n log n)，要求 1..n 可逆，k>n 时结果全为零。
poly stirling_col(int n,int k,int kind=2,bool sign=false){
	assert(n>=0&&k>=0&&(kind==1||kind==2)&&(!sign||kind==1));
	poly a(n+1);
	if(k>n) return a;
	if(!k){
		a[0]=1;
		return a;
	}
	init(n);
	int m=n-k+1;
	poly g(m);
	for(int i=0;i<m;i++) g[i]=kind==1?iv[i+1]:ifac[i+1];
	g=exp(ln(g)*mint(k));
	for(int i=0;i<m;i++){
		a[i+k]=g[i]*fac[i+k]*ifac[k];
		if(sign&&(i&1)) a[i+k]=-a[i+k];
	}
	return a;
}

// 变换中用到的阶乘必须可逆。
} // 命名空间 ntt_full

// 同名短写归最先粘贴的版本。混用时用 ntt_full:: 限定本版接口。
#ifndef OTOMACHI_POLY_ALIAS
#define OTOMACHI_POLY_ALIAS
using ntt_full::coef,ntt_full::kth,ntt_full::pow_trunc,ntt_full::prod;
using ntt_full::compose_exp,ntt_full::binom_transform,ntt_full::binom_involution;
using ntt_full::diff,ntt_full::integ,ntt_full::ln,ntt_full::exp,ntt_full::FFT_MAX;
using ntt_full::fft,ntt_full::ifft,ntt_full::sqrt,ntt_full::divmod,ntt_full::MO,ntt_full::MO2;
using ntt_full::FFT_ROOTS,ntt_full::INV_FFT_ROOTS,ntt_full::FFT_RATIOS,ntt_full::INV_FFT_RATIOS;
using ntt_full::poly,ntt_full::Poly;
using ntt_full::PolyGCD,ntt_full::bm,ntt_full::eval,ntt_full::eval_deriv;
using ntt_full::PolyTree,ntt_full::PolyComp,ntt_full::interp,ntt_full::compose,ntt_full::revert;
using ntt_full::stirling_transform,ntt_full::stirling_col,ntt_full::stirling1,ntt_full::stirling2;
#endif
#ifndef OTOMACHI_MOD_INT_ALIAS
#define OTOMACHI_MOD_INT_ALIAS
using ntt_full::ModInt;
#endif
#ifndef OTOMACHI_MINT_ALIAS
#define OTOMACHI_MINT_ALIAS
using ntt_full::mint,ntt_full::MOD,ntt_full::fac,ntt_full::ifac,ntt_full::iv,ntt_full::C,ntt_full::binom;
#endif
#ifndef OTOMACHI_INIT_ALIAS
#define OTOMACHI_INIT_ALIAS
using ntt_full::init;
#endif
#ifndef OTOMACHI_INV_ALIAS
#define OTOMACHI_INV_ALIAS
using ntt_full::inv;
#endif

#endif
