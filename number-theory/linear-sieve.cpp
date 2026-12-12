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

#ifndef OTOMACHI_NUMBER_THEORY_LINEAR_SIEVE_CPP
#define OTOMACHI_NUMBER_THEORY_LINEAR_SIEVE_CPP

////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/number-theory/linear-sieve.cpp
//
////////////////////////////////////////////////////////////////

// auto s=NumberTheory::sieve(100); auto f=s.factorize(72); // {{2,3},{3,2}}
// 每个合数按最小质因子生成一次，时间和空间 O(n)。可同时持有多个范围的筛表。
struct LinearSieve{
	vector<char> is_prime;
	vector<int> prime,minp,phi,mu;
	int m=0; // 兼容原模板，prime[1..m] 为质数表。

	LinearSieve()=default;

	explicit LinearSieve(int n){init(n);}

	void init(int n){
		assert(0<=n&&n<INT_MAX);
		is_prime.assign(n+1,false);
		prime.assign(1,0);
		prime.reserve(n/12+1);
		minp.assign(n+1,0);
		phi.assign(n+1,0);
		mu.assign(n+1,0);
		if(n) phi[1]=mu[1]=1;
		for(int i=2;i<=n;++i){
			if(!minp[i]){
				prime.push_back(i);
				is_prime[i]=true;
				minp[i]=i;
				phi[i]=i-1;
				mu[i]=-1;
			}
			if(i>n/2) continue;
			// 单独处理 2，偶数不再进入奇质数循环。
			int even=i*2;
			minp[even]=2;
			if(!(i&1)){
				phi[even]=phi[i]*2;
				continue;
			}
			phi[even]=phi[i];
			mu[even]=-mu[i];
			for(size_t j=2;j<prime.size();++j){
				int p=prime[j];
				ll x=1LL*i*p;
				if(x>n) break;
				minp[x]=p;
				if(p==minp[i]){
					phi[x]=phi[i]*p;
					break; // 含平方因子，mu[x]=0。
				}
				phi[x]=phi[i]*(p-1);
				mu[x]=-mu[i];
			}
		}
		m=int(prime.size())-1;
	}

	vector<pair<int,int>> factorize(int x) const{
		assert(x>0&&x<(int)minp.size());
		vector<pair<int,int>> powers;
		while(x>1){
			int p=minp[x],e=0;
			do{
				x/=p;
				++e;
			} while(minp[x]==p);
			powers.emplace_back(p,e);
		}
		return powers;
	}
};

inline LinearSieve NumberTheory::sieve(int n){return LinearSieve(n);}

// 兼容旧版全局筛表。混用时调用 linear_sieve::init(n)，原始标记数组为 linear_sieve::is_prime。
#ifndef LINEAR_SIEVE_NO_GLOBALS
namespace linear_sieve{
LinearSieve sieve_table;
auto &is_prime=sieve_table.is_prime;
auto &prime=sieve_table.prime;
auto &minp=sieve_table.minp;
auto &phi=sieve_table.phi;
auto &mu=sieve_table.mu;
int &m=sieve_table.m;

void init(int n){sieve_table.init(n);}
} // 命名空间 linear_sieve

inline vector<char> &prime_query_detail::Query::table(){return linear_sieve::is_prime;}

using linear_sieve::m;
using linear_sieve::minp;
using linear_sieve::mu;
using linear_sieve::phi;
using linear_sieve::prime;
using linear_sieve::sieve_table;
using prime_query_detail::is_prime;
#ifndef OTOMACHI_INIT_ALIAS
#define OTOMACHI_INIT_ALIAS
using linear_sieve::init;
#endif
#endif

#endif
