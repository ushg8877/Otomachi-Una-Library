// 已内嵌 math/basic.hpp math/comb-lucas.hpp math/stirling.hpp

#ifndef OTOMACHI_MATH_MOD_INT_CPP
#define OTOMACHI_MATH_MOD_INT_CPP

////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/math/mod-int.cpp
//
////////////////////////////////////////////////////////////////
// 同时使用多种模数时，用 static_mod::mint 和 static_mod::C 明确指定静态模数。
namespace static_mod{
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

	using canonical_mod32=void;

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

	ModInt operator--(int){
		ModInt t=*this;
		--*this;
		return t;
	}

	ModInt operator++(int){
		ModInt t=*this;
		++*this;
		return t;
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
// init(n) 将 fac、ifac、inv 预处理到 n。
const int MOD=998244353;
using mint=ModInt<MOD>;
vector<mint> fac{1},ifac{1},inv{0,1};

void init(int n=0){
	assert(0<=n&&n<MOD);
	int m=fac.size();
	if(n<m) return;
	n=max(n,(int)min(2ll*m,(ll)MOD-1));
	fac.resize(n+1);
	ifac.resize(n+1);
	inv.resize(max(n+1,2));
	for(int i=m;i<=n;i++){
		fac[i]=fac[i-1]*i;
		if(i>1) inv[i]=-(MOD/i)*inv[MOD%i];
		ifac[i]=ifac[i-1]*inv[i];
	}
}

inline mint C(int x,int y){
	// 从 y 个元素中选出 x 个。
	if(x<0||y<x) return 0;
	init(y);
	return fac[y]*ifac[x]*ifac[y-x];
}

inline mint binom(int y,int x){return C(x,y);}

inline mint Apple_in_Box(int n,int m){
	// 将 n 个苹果分到 m 个盒子，每盒至少一个。
	return C(m-1,n-1);
}

inline mint Apple_in_Box(int n,int m,int k){
	// 将 n 个苹果分到 m 个盒子，
	// 前 k 个盒子不能为空，其余盒子可以为空。
	assert(0<=k&&k<=m);
	return Apple_in_Box(n+(m-k),m);
}

// 除数必须可逆，阶乘表要求模数为质数。
} // 命名空间 static_mod

// 短名由最先提供它的模板导出。模板内部始终使用本命名空间的定义。
using static_mod::Apple_in_Box;
#ifndef OTOMACHI_MOD_INT_ALIAS
#define OTOMACHI_MOD_INT_ALIAS
using static_mod::ModInt;
#endif
#ifndef OTOMACHI_MINT_ALIAS
#define OTOMACHI_MINT_ALIAS
using static_mod::binom;
using static_mod::C;
using static_mod::fac;
using static_mod::ifac;
using static_mod::mint;
using static_mod::MOD;
#endif
#ifndef OTOMACHI_INIT_ALIAS
#define OTOMACHI_INIT_ALIAS
using static_mod::init;
#endif
#ifndef OTOMACHI_INV_ALIAS
#define OTOMACHI_INV_ALIAS
using static_mod::inv;
#endif

#endif

#ifndef OTOMACHI_MATH_BASIC_HPP
#define OTOMACHI_MATH_BASIC_HPP

// Comb<> 固定使用 static_mod::mint。Comb<static_mod::ModInt<10007>> cb；cb.C(n,k) 表示 n 选 k。
// Mint 的模数 p 必须是质数；常规阶乘、C、P 的上界 n<p，H 要求 n+k-1<p。
// 首次或扩容均摊 O(n)，已预处理的 C/P/H 为 O(1)。Lucas 按 p 进制拆位，适合小质数。
template<class Mint=static_mod::mint>
struct Comb{
	vector<Mint> fac{1},ifac{1};
	unsigned saved_mod=Mint::mod();

	void init(int n){
		// 如使用动态模数，切换后清空旧阶乘表。
		if(saved_mod!=Mint::mod()){
			saved_mod=Mint::mod();
			fac={1};
			ifac={1};
		}
		int p=int(saved_mod),old=int(fac.size());
		assert(0<=n&&n<p);
		if(n<old) return;
		int end=int(min<long long>(p-1,max<long long>(n,2LL*old)));
		fac.resize(end+1);
		ifac.resize(end+1);
		for(int i=old;i<=end;++i) fac[i]=fac[i-1]*i;
		ifac[end]=fac[end].inv();
		for(int i=end;i>old;--i) ifac[i-1]=ifac[i]*i;
	}

	Mint C(int n,int k){
		if(k<0||k>n) return 0;
		init(n);
		return fac[n]*ifac[k]*ifac[n-k];
	}

	// k 很小而 n 很大时只预处理到 k。要求 k<p，时间 O(k)。
	Mint C_small_k(ull n,int k){
		if(k<0||(ull)k>n) return 0;
		init(k);
		Mint ans=ifac[k];
		for(int i=0;i<k;++i) ans*=Mint(n-i);
		return ans;
	}

	// 多项式系数 (sum a_i)! / prod a_i!。
	Mint multinomial(const vector<int> &counts){
		ll total=0;
		for(int count:counts){
			if(count<0) return 0;
			total+=count;
		}
		assert(total<Mint::mod());
		init(int(total));
		Mint ans=fac[total];
		for(int count:counts) ans*=ifac[count];
		return ans;
	}

	Mint P(int n,int k){
		if(k<0||k>n) return 0;
		init(n);
		return fac[n]*ifac[n-k];
	}

	// 从 n 类中可重复地选 k 个，不计顺序。
	Mint H(int n,int k){
		if(n<0||k<0) return 0;
		if(!n) return k==0?1:0;
		assert((long long)n+k-1<Mint::mod());
		return C(int((long long)n+k-1),k);
	}

	// 扩展 math/comb-lucas.hpp
	Mint Lucas(unsigned long long n,unsigned long long k);
	Mint Catalan(int n);

	// 扩展 math/stirling.hpp
	static Mint stirling(int n,int k,bool first);
	static Mint Stirling1(int n,int k);
	static Mint Stirling2(int n,int k);
	// 扩展结束
};

#endif

#ifndef OTOMACHI_MATH_COMB_LUCAS_HPP
#define OTOMACHI_MATH_COMB_LUCAS_HPP

template<class Mint>
auto Comb<Mint>::Lucas(unsigned long long n,unsigned long long k) -> Mint{
	if(k>n) return 0;
	unsigned p=Mint::mod();
	if(p==2) return Mint(int((n&k)==k));
	Mint ans=1;
	while(k){
		int a=n%p,b=k%p;
		if(b>a) return 0;
		// 大质数模下避免为 C(10^9,2) 分配整张阶乘表。
		int take=min(b,a-b);
		if(take){
			if(a>=1000000&&take<a/16)
				ans*=C_small_k(a,take);
			else
				ans*=C(a,b);
		}
		n/=p;
		k/=p;
	}
	return ans;
}

// 半长为 n 的 Dyck 路条数 C(2n,n)-C(2n,n+1)。
template<class Mint>
auto Comb<Mint>::Catalan(int n) -> Mint{
	assert(n>=0);
	return Lucas(2ULL*n,n)-Lucas(2ULL*n,(unsigned long long)n+1);
}

#endif

#ifndef OTOMACHI_MATH_STIRLING_HPP
#define OTOMACHI_MATH_STIRLING_HPP

// Stirling1 返回无符号第一类（恰好 k 个循环），Stirling2 为第二类（k 个非空集合）。
// 时间 O(nk)，空间 O(k)。有符号第一类再乘 (-1)^(n-k)。
template<class Mint>
auto Comb<Mint>::stirling(int n,int k,bool first) -> Mint{
	if(k<0||k>n) return 0;
	vector<Mint> dp(k+1);
	dp[0]=1;
	for(int i=1;i<=n;++i){
		for(int j=min(i,k);j>=1;--j) dp[j]=dp[j-1]+dp[j]*(first?i-1:j);
		dp[0]=0;
	}
	return dp[k];
}

template<class Mint>
auto Comb<Mint>::Stirling1(int n,int k) -> Mint{
	return stirling(n,k,true);
}

template<class Mint>
auto Comb<Mint>::Stirling2(int n,int k) -> Mint{
	return stirling(n,k,false);
}

#endif

#ifndef OTOMACHI_MATH_COMB_CPP
#define OTOMACHI_MATH_COMB_CPP

#endif
