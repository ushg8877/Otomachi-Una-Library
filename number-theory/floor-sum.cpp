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

#ifndef OTOMACHI_NUMBER_THEORY_FLOOR_SUM_CPP
#define OTOMACHI_NUMBER_THEORY_FLOOR_SUM_CPP

////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/number-theory/floor-sum.cpp
//
////////////////////////////////////////////////////////////////

// 欧几里得递降。a 和 b 可为负数，使用向下取整；结果及分解后的中间和须能用 __int128 表示。
// floor_sum(n,m,a,b) 计算 i=0..n-1；floor_sum(l,r,a,b,m) 计算非负下标闭区间。
namespace floor_sum_detail{
using Wide=__int128;

inline Wide sum(Wide n,ll m,Wide a,Wide b){
	assert(n>=0&&m>0);
	if(n==0) return 0;
	Wide ans=0;
	for(;;){
		// 抽出整倍数，使 0<=a,b<m；负数不能直接用 C++ 的截断商。
		Wide qa=a/m-(a%m<0);
		Wide qb=0;
		if(b<0||b>=m) qb=b/m-(b%m<0);
		ans+=n*(n-1)/2*qa+n*qb;
		a-=qa*m;
		b-=qb*m;
		Wide end=n*a+b;
		if(end<m) return ans;
		if(end<=ULLONG_MAX){
			n=ull(end)/ull(m);
			b=ull(end)%ull(m);
		} else{
			n=end/m;
			b=end%m;
		}
		ll next_mod=ll(a);
		a=m;
		m=next_mod;
	}
}
} // 命名空间 floor_sum_detail

__int128 floor_sum(ll n,ll m,ll a,ll b){return floor_sum_detail::sum(n,m,a,b);}

__int128 floor_sum(ll l,ll r,ll a,ll b,ll m){
	assert(l>=0&&m>0);
	if(l>r) return 0;
	return floor_sum_detail::sum((__int128)r-l+1,m,a,(__int128)a*l+b);
}

inline __int128 NumberTheory::floor_sum(ll n,ll m,ll a,ll b){return ::floor_sum(n,m,a,b);}

inline __int128 NumberTheory::floor_sum(ll l,ll r,ll a,ll b,ll m){return ::floor_sum(l,r,a,b,m);}

#endif
