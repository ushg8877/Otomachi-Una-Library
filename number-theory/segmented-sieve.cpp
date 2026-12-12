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

#ifndef OTOMACHI_NUMBER_THEORY_SEGMENTED_SIEVE_CPP
#define OTOMACHI_NUMBER_THEORY_SEGMENTED_SIEVE_CPP

// 区间筛，先建表至 floor(sqrt(max_r))，按块枚举 [l,r] 内的质数。
// SegmentedSieve s(1000000000000LL); s.visit(90,110,[](ll p){cout<<p<<'\n';});
// 也可直接 auto ps=s.primes(90,110)。visit 的额外空间为 O(block)。
// 每块至多存 block 个奇数，计算起点需要遍历不超过 sqrt(r) 的质数，区间很长时宜调大 block。
struct SegmentedSieve{
	ll limit;
	vector<int> base;

	explicit SegmentedSieve(ll max_r):limit(max_r){
		assert(limit>=0);
		ll n=sqrtl(limit);
		while(n&&n>limit/n) --n;
		while(n+1<=limit/(n+1)) ++n;
		assert(n<INT_MAX);
		if(n>=2) base.push_back(2);
		vector<bool> composite(n/2+1);
		for(int p=3;p<=n;p+=2)
			if(!composite[p/2]){
				base.push_back(p);
				for(ll i=1LL*p*p/2;i<=n/2;i+=p) composite[i]=true;
			}
	}

	template<class Visit>
	void visit(ll l,ll r,Visit &&report,int block=1<<18) const{
		assert(r<=limit&&block>0);
		if(l<=2&&r>=2) report(2LL);
		l=max(l,3LL)|1;
		vector<char> composite;
		while(l<=r){
			int len=int(min<ll>((r-l)/2+1,block));
			ll hi=l+2LL*(len-1);
			composite.assign(len,0);
			for(size_t j=1;j<base.size();++j){
				ll p=base[j];
				if(p*p>hi) break;
				// 下标 i 表示 l+2i。若上一个倍数对应偶数，取紧邻的奇倍数。
				ll offset=p-1-(l-1)%p;
				if(offset&1) offset+=p;
				for(ll i=max(p*p-l,offset)/2;i<len;i+=p) composite[i]=1;
			}
			for(int i=0;i<len;++i)
				if(!composite[i]) report(l+2LL*i);
			l=hi+2;
		}
	}

	vector<ll> primes(ll l,ll r) const{
		vector<ll> ans;
		visit(l,r,[&](ll p){ans.push_back(p);});
		return ans;
	}
};

// 多次查询时直接复用同一份 SegmentedSieve。
inline vector<ll> NumberTheory::primes(ll l,ll r){
	if(l>r||r<2) return {};
	return SegmentedSieve(r).primes(l,r);
}

#endif
