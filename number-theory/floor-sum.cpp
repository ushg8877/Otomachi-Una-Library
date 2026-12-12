////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/number-theory/floor-sum.cpp
//
////////////////////////////////////////////////////////////////
#pragma once
#include "basic.hpp"

// 手动粘贴从这里开始，接在 NumberTheory 定义之后。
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
