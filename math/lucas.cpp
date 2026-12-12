#ifndef OTOMACHI_MATH_LUCAS_CPP
#define OTOMACHI_MATH_LUCAS_CPP

// 小质数模组合数。例：Lucas cb(7); cb.C(23, 7) == 3。
// p 必须是质数。预处理 O(p) 时间和空间，单次查询 O(log_p n)。
// n、k 为非负 64 位整数。合数模用 math/composite-binomial.cpp。
struct Lucas{
private:
	int p;
	ull reciprocal;
	vector<int> fac,ifac;

	unsigned reduce(ull x) const{
		ull q=(__uint128_t(x)*reciprocal)>>64;
		unsigned r=unsigned(x-q*p);
		return r>=unsigned(p)?r-p:r;
	}

	// 同一质数下反复拆位，预存倒数，乘高位得到的商至多小 1。
	int digit(ull &x) const{
		ull quotient=(__uint128_t(x)*reciprocal)>>64;
		unsigned rem=unsigned(x-quotient*p);
		x=quotient+(rem>=unsigned(p));
		return int(rem>=unsigned(p)?rem-p:rem);
	}

public:
	explicit Lucas(int prime):p(prime){
		assert(p>=2);
		reciprocal=ULLONG_MAX/p;
		fac.resize(p);
		ifac.resize(p);
		fac[0]=1;
		for(int i=1;i<p;++i) fac[i]=1LL*fac[i-1]*i%p;
		// Wilson 定理给出 (p-1)! = -1，其逆元也是 -1。
		assert(fac[p-1]==p-1);
		ifac[p-1]=p-1;
		for(int i=p-1;i>0;--i) ifac[i-1]=1LL*ifac[i]*i%p;
	}

	int C(ull n,ull k) const{
		if(k>n) return 0;
		if(p==2) return (n&k)==k;
		ll ans=1;
		while(k){
			int a=digit(n),b=digit(k);
			if(b>a) return 0;
			ull part=reduce(1ULL*fac[a]*ifac[b]);
			ans=reduce(reduce(ans*ifac[a-b])*part);
		}
		return int(ans);
	}
};

// 单次查询不建表。每位只乘 min(b, a-b) 项，最后统一求一次逆元。
inline int lucas(ull n,ull k,int p){
	assert(p>=2);
	if(k>n) return 0;
	if(p==2) return (n&k)==k;
	ll num=1,den=1;
	while(k){
		int a=n%p,b=k%p;
		if(b>a) return 0;
		b=min(b,a-b);
		for(int i=1;i<=b;++i){
			num=num*(a-i+1)%p;
			den=den*i%p;
		}
		n/=p;
		k/=p;
	}
	for(int e=p-2;e;e>>=1){
		if(e&1) num=num*den%p;
		den=den*den%p;
	}
	return int(num);
}

#endif
