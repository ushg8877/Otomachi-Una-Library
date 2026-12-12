////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/number-theory/prime-count.cpp
//
////////////////////////////////////////////////////////////////
#pragma once
#include "basic.hpp"

// 手动粘贴从这里开始，接在 NumberTheory 定义之后。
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
