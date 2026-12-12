#pragma once
#include "basic.hpp"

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
