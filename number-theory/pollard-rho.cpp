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

#ifndef OTOMACHI_NUMBER_THEORY_POLLARD_RHO_CPP
#define OTOMACHI_NUMBER_THEORY_POLLARD_RHO_CPP

////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/number-theory/pollard-rho.cpp
//
////////////////////////////////////////////////////////////////

using ull=unsigned long long;
using u128=__uint128_t;

inline ull rho_gcd(ull x,ull y){return NumberTheory::gcd(x,y);}

namespace rho_detail{
// 奇数模的 Montgomery 乘法。采用减法消去低 64 位，避免加法版在大模数时丢掉第 129 位。
struct Arithmetic{
	ull mod,inv,one,square_r;

	explicit Arithmetic(ull n):mod(n),inv(n){
		assert(n&1);
		for(int i=0;i<5;++i) inv*=2-n*inv;
		one=-n%n;
		square_r=-u128(n)%n;
	}

	// x < mod * 2^64。x 和 t 的低位相同，故只减高位，差在 (-mod,mod)。
	ull reduce(u128 x) const{
		u128 t=u128(ull(x)*inv)*mod;
		ull a=x>>64,b=t>>64;
		return a-b+(a<b?mod:0);
	}

	ull mul(ull a,ull b) const{return reduce(u128(a)*b);}

	ull decode(ull x) const{return reduce(x);}

	ull power(ull a,ull e) const{
		ull result=one,base=mul(a,square_r);
		while(e){
			if(e&1) result=mul(result,base);
			e>>=1;
			if(e) base=mul(base,base);
		}
		return result;
	}
};
} // 命名空间 rho_detail

inline bool NumberTheory::is_prime(ull n){
	if(n<2||!(n&1)) return n==2;
	if(n<=13) return n!=9;
	if(n%3==0||n%5==0||n%7==0||n%11==0||n%13==0) return false;
	if(n<17*17) return true;
	const rho_detail::Arithmetic ring(n);
	// n-1=d*2^s；底数的 d 次幂为 1，或逐次平方途中出现 -1，则通过本轮。
	int s=__builtin_ctzll(n-1);
	ull d=(n-1)>>s;
	auto passes=[&](ull base){
		if(base==0) return true;
		ull x=ring.power(base,d);
		if(x==ring.one||x==n-ring.one) return true;
		for(int i=1;i<s;++i){
			x=ring.mul(x,x);
			if(x==n-ring.one) return true;
		}
		return false;
	};
	if(n<4759123141ULL){
		for(unsigned a:{2,7,61})
			if(!passes(a)) return false;
	} else{
		for(unsigned a:{2,325,9375,28178,450775,9780504,1795265022})
			if(!passes(a)) return false;
	}
	return true;
}

inline bool prime_query_detail::Query::operator()(ull n) const{return NumberTheory::is_prime(n);}
using prime_query_detail::is_prime;

ull pollard_rho(ull n){
	assert(n>=2);
	for(unsigned p:{2,3,5,7})
		if(n%p==0) return p;
	if(NumberTheory::is_prime(n)) return n;
	ull root=sqrtl(n);
	if(root*root==n) return root;
	const rho_detail::Arithmetic ring(n);
	static thread_local mt19937_64 rng;
	auto distance=[](ull x,ull y){
		return x>=y?x-y:y-x;
	};
	auto attempt=[&]() -> ull{
		ull c=rng()%(n-1)+1,y=rng()%(n-1)+1;
		auto advance=[&](ull x){
			return ring.reduce(u128(x)*x+c);
		};
		// Brent 倍增。每批只做一次 gcd，Montgomery 因子与 n 互质，不影响 gcd。
		for(ull length=1;length;length<<=1){
			ull x=y,batch=min(length,256ULL);
			for(ull i=0;i<length;i+=batch){
				ull previous=y,product=ring.one;
				for(ull j=0;j<batch;++j){
					y=advance(y);
					product=ring.mul(product,distance(y,x));
				}
				ull g=rho_gcd(product,n);
				if(g==1) continue;
				if(g<n) return g;
				// 一批中混入多个因子或碰撞，逐个回放；整环碰撞时重选参数。
				for(ull j=0;j<batch;++j){
					previous=advance(previous);
					g=rho_gcd(distance(previous,x),n);
					if(g>1) return g;
				}
			}
		}
		return n;
	};
	for(;;){
		ull d=attempt();
		if(d<n) return d;
	}
}

// factor 返回有重复的升序质因子，factorize 返回 {质数,指数}。
// 先剥离小质因子，避免对每个小因子重复进行素性测试。
vector<ull> factor(ull x){
	assert(x>=1);
	vector<ull> ans;
	for(unsigned p:{2,3,5,7,11,13,17,19,23,29,31,37})
		while(x%p==0){
			ans.push_back(p);
			x/=p;
		}
	auto split=[&](auto &&self,ull v) -> void{
		if(v==1) return;
		ull d=pollard_rho(v);
		if(d==v){
			ans.push_back(v);
			return;
		}
		self(self,d);
		self(self,v/d);
	};
	split(split,x);
	sort(ans.begin(),ans.end());
	return ans;
}

vector<pair<ull,int>> factorize(ull x){
	vector<pair<ull,int>> powers;
	for(ull p:factor(x)){
		if(powers.empty()||powers.back().first!=p) powers.emplace_back(p,0);
		++powers.back().second;
	}
	return powers;
}

ull euler_phi(ull x){
	ull value=x;
	for(auto [p,e]:factorize(x)) value=value/p*(p-1);
	return value;
}

// 全部正约数，升序；支持 1..ULLONG_MAX。
vector<ull> divisors(ull n){
	auto powers=factorize(n);
	size_t count=1;
	for(auto [p,e]:powers) count*=e+1;
	vector<ull> ans;
	ans.reserve(count);
	ans.push_back(1);
	for(auto [p,e]:powers){
		size_t base=ans.size();
		ull q=1;
		for(int j=0;j<e;++j){
			q*=p;
			for(size_t k=0;k<base;++k) ans.push_back(ans[k]*q);
		}
	}
	sort(ans.begin(),ans.end());
	return ans;
}

inline vector<pair<ull,int>> NumberTheory::factorize(ull n){return ::factorize(n);}

inline vector<ull> NumberTheory::divisors(ull n){return ::divisors(n);}

inline ull NumberTheory::euler_phi(ull n){return ::euler_phi(n);}

#endif
