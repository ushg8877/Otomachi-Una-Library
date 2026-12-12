#pragma once
#include "basic.hpp"

// 手动粘贴从这里开始，接在 NumberTheory 定义之后。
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
