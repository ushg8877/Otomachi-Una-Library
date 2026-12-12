#pragma once
#include "basic.hpp"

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
