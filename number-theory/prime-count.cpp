// 已内嵌 number-theory/basic.hpp

#ifndef OTOMACHI_NUMBER_THEORY_BASIC_HPP
#define OTOMACHI_NUMBER_THEORY_BASIC_HPP

// 扩展 number-theory/congruences.cpp
struct COE;
// 扩展 number-theory/linear-sieve.cpp
struct LinearSieve;
// 扩展结束

// using NT=NumberTheory; auto x=NT::pow_mod(-2,5,13); // x=7
// 基础部分含最大公约数、模幂和扩展欧几里得。其余方法见对应文件。
struct NumberTheory{
	using ll=long long;
	using ull=unsigned long long;

	// 二进制最大公约数。先转无符号再取绝对值，兼容 LLONG_MIN。
	template<class A,class B>
	static ull gcd(A a,B b){
		static_assert(is_integral_v<A>&&is_integral_v<B>&&sizeof(A)<=8&&sizeof(B)<=8);
		ull x=a<0?-ull(a):ull(a),y=b<0?-ull(b):ull(b);
		if(!x||!y) return x|y;
		int c=__builtin_ctzll(x|y);
		x>>=__builtin_ctzll(x),y>>=__builtin_ctzll(y);
		while(x!=y){
			if(x<y) swap(x,y);
			x-=y;
			x>>=__builtin_ctzll(x);
		}
		return y<<c;
	}

	// 指数非负，模数为任意正的 64 位无符号数。小模数的乘积用 64 位即可。
	static ull pow_mod(__int128 a,ull e,ull m){
		assert(m);
		if(m==1) return 0;
		if(a<0||a>=m){
			a%=m;
			if(a<0) a+=m;
		}
		auto power=[&](auto x){
			ull r=1;
			while(e){
				if(e&1) r=r*x%m;
				e>>=1;
				if(e) x=x*x%m;
			}
			return r;
		};
		return m<=UINT_MAX?power(ull(a)):power(__uint128_t(a));
	}

	// 返回 {g,x,y}，满足 ax+by=g>=0。用 128 位兼容 LLONG_MIN。
	static tuple<__int128,__int128,__int128> exgcd(ll a,ll b){
		__int128 r=a,s=b,x=1,y=0,u=0,v=1;
		while(s){
			__int128 q=r/s;
			tie(r,s)=make_tuple(s,r-q*s);
			tie(x,u)=make_tuple(u,x-q*u);
			tie(y,v)=make_tuple(v,y-q*v);
		}
		if(r<0) return {-r,-x,-y};
		return {r,x,y};
	}

	// 扩展 number-theory/modular-arithmetic.cpp
	static ll inv(ll a,ll m);
	static optional<pair<ll,ll>> solve_congruence(ll a,ll b,ll m);

	// 扩展 number-theory/congruences.cpp
	static COE crt(const vector<pair<ll,ll>> &equations);
	static COE excrt(const vector<pair<ll,ll>> &equations);
	static COE crt(const vector<ll> &r,const vector<ll> &m);
	static COE excrt(const vector<ll> &r,const vector<ll> &m);
	static ll bsgs(ll a,ll b,ll m);
	static ll exbsgs(ll a,ll b,ll m);

	// 扩展 number-theory/pollard-rho.cpp
	static bool is_prime(ull n);
	static vector<pair<ull,int>> factorize(ull n);
	static vector<ull> divisors(ull n);
	static ull euler_phi(ull n);

	// 扩展 number-theory/modular-roots.cpp
	static optional<ull> primitive_root(ull m);
	static optional<ull> multiplicative_order(ull a,ull m);
	static optional<ull> cipolla(ull a,ull p);

	// 扩展 number-theory/floor-sum.cpp
	static __int128 floor_sum(ll n,ll m,ll a,ll b);
	static __int128 floor_sum(ll l,ll r,ll a,ll b,ll m);

	// 扩展 number-theory/linear-sieve.cpp
	static LinearSieve sieve(int n);

	// 扩展 number-theory/segmented-sieve.cpp
	static vector<ll> primes(ll l,ll r);

	// 扩展 number-theory/prime-count.cpp
	static ll prime_count(ll n);
	// 扩展结束
};

// 扩展 number-theory/linear-sieve.cpp number-theory/pollard-rho.cpp
// 同一短名兼容 is_prime[n] 查筛表和 is_prime(n) 做 64 位素性测试。
namespace prime_query_detail{
struct Query{
	bool operator()(unsigned long long n) const;
	static vector<char> &table();

	char &operator[](size_t i) const{return table()[i];}
	size_t size() const{return table().size();}
	bool empty() const{return table().empty();}
	auto begin() const{return table().begin();}
	auto end() const{return table().end();}
	operator vector<char> &() const{return table();}
};
inline constexpr Query is_prime{};
} // 命名空间 prime_query_detail
// 扩展结束

#endif

#ifndef OTOMACHI_NUMBER_THEORY_PRIME_COUNT_CPP
#define OTOMACHI_NUMBER_THEORY_PRIME_COUNT_CPP

////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/number-theory/prime-count.cpp
//
////////////////////////////////////////////////////////////////

struct Prime_Count{
	ll n=0;
	int m=0;
	vector<int> f{0};
	vector<ll> g{0};
	Prime_Count()=default;

	explicit Prime_Count(ll n){setN(n);}

	void set(){setN(0);}

	// 预处理 pi(floor(n/i))，时间 O(n^(3/4)/log n)，空间 O(sqrt(n))。
	void setN(ll _n){
		assert(_n>=0);
		n=_n;
		ll k=sqrtl(n);
		while(k&&k>n/k) k--;
		while(k+1<=n/(k+1)) k++;
		assert(k<INT_MAX);
		m=k;
		f.resize(m+1);
		g.resize(m+1);
		f[0]=g[0]=0;
		for(int i=1;i<=m;i++) f[i]=i-1,g[i]=n/i-1;
		for(int p=2;p<=m;p++)
			if(f[p]!=f[p-1]){
				int c=f[p-1],r=min<ll>(m,n/(1ll*p*p)),l=min(r,m/p);
				for(int i=1;i<=l;i++) g[i]-=g[i*p]-c;
				ll q=n/p;
			// q < 2^52 时 double 除法的误差小于 1/i，可精确下取整。
#ifndef __FAST_MATH__
				if(q<(1LL<<52)){
					double value=q;
					for(int i=l+1;i<=r;++i) g[i]-=f[int(value/i)]-c;
				} else
#endif
				{
					for(int i=l+1;i<=r;++i) g[i]-=f[q/i]-c;
				}
				int i=m;
				for(int q=m/p;q>=p;q--){
					int d=f[q]-c;
					while(i>=q*p) f[i--]-=d;
				}
			}
	}

	// 判断能否直接查询，避免把任意 x 当成整除分块的端点。
	bool supports(ll x) const{return 0<=x&&x<=n&&(x<=m||n/(n/x)==x);}

	// O(1) 返回不超过 x 的质数个数，要求 x=floor(n/i) 或 x=0。
	ll query(ll x) const{
		assert(0<=x&&x<=n);
		if(x<=m) return f[x];
		ll k=n/x;
		assert(n/k==x);
		return g[k];
	}
};

// 只查一次 pi(n) 时可直接调用。需要多次查询整除分块端点时复用 Prime_Count。
inline ll NumberTheory::prime_count(ll n){return n<2?0:Prime_Count(n).query(n);}

#endif
