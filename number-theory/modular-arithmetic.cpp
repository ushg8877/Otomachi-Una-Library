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

#ifndef OTOMACHI_NUMBER_THEORY_MODULAR_ARITHMETIC_CPP
#define OTOMACHI_NUMBER_THEORY_MODULAR_ARITHMETIC_CPP

////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/number-theory/modular-arithmetic.cpp
//
////////////////////////////////////////////////////////////////

using ull=unsigned long long;

inline ull gcd(ull x,ull y){return NumberTheory::gcd(x,y);}

inline ull lcm(ull x,ull y){
	if(!x||!y) return 0;
	x/=gcd(x,y);
	assert(x<=ULLONG_MAX/y);
	return x*y;
}

// 返回 {gcd(x,M),y}，满足 x*y=gcd(x,M) (mod M)，0<=y<M/gcd(x,M)。
inline pair<ll,ll> inv_gcd(ll x,ll M){
	assert(M>0);
	if(x<0||x>=M){
		x%=M;
		if(x<0) x+=M;
	}
	ll a=M,b=x,y=0,z=1;
	while(b){
		ll q=a/b,c=a-q*b,w=y-q*z;
		a=b;
		b=c;
		y=z;
		z=w;
	}
	if(y<0) y+=M/a;
	return {a,y};
}

// 线性同余方程 a*x=b (mod m) 的解为 x=r (mod period)，无解返回 nullopt。
// 例：solve_congruence(6,9,15) 得到 {4,5}。
inline optional<pair<ll,ll>> solve_congruence(ll a,ll b,ll m){
	auto [g,inv_a]=inv_gcd(a,m);
	if(b%g) return nullopt;
	ll period=m/g;
	ll r=(__int128)inv_a*(b/g)%period;
	if(r<0) r+=period;
	return pair<ll,ll>{r,period};
}

inline ll NumberTheory::inv(ll x,ll M){
	auto [g,y]=inv_gcd(x,M);
	assert(g==1);
	return y;
}

#ifndef OTOMACHI_INV_ALIAS
#define OTOMACHI_INV_ALIAS
inline ll inv(ll x,ll M){return NumberTheory::inv(x,M);}
#endif

// 同余方程的构造、合并与判定。
struct COE{
	ll r,M;

	COE():r(0),M(1){}

	COE(ll _r,ll _M):r(_r),M(_M){
		assert(M>0);
		if(r<0||r>=M){
			r%=M;
			if(r<0) r+=M;
		}
	}

	inline bool empty() const{return M==-1;}

	inline bool accept(ll x) const{
		if(empty()) return false;
		if(0<=x&&x<M) return x==r;
		x%=M;
		return (x<0?x+M:x)==r;
	}

	inline COE &operator+=(const COE &x){
		if(empty()||x.empty()){
			M=-1;
			return *this;
		}
		ll r1=x.r,m1=x.M;
		if(M<m1){
			swap(r,r1);
			swap(M,m1);
		}
		if(M%m1==0){
			if(r%m1!=r1) M=-1;
			return *this;
		}
		auto [g,i]=inv_gcd(M,m1);
		if((r1-r)%g){
			M=-1;
			return *this;
		}
		ll u=m1/g;
		assert(M<=LLONG_MAX/u);
		ll k=(__int128)((r1-r)/g)*i%u;
		r+=k*M;
		M*=u;
		if(r<0) r+=M;
		return *this;
	}

	inline COE operator+(const COE &x) const{return COE(*this)+=x;}
};

inline optional<pair<ll,ll>> NumberTheory::solve_congruence(ll a,ll b,ll m){return ::solve_congruence(a,b,m);}

#endif
