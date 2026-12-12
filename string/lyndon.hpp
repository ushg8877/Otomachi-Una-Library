#pragma once
#include "basic.hpp"

namespace cp::seq{
template<class S>
int min_rotation(const S &s){
	const int n=s.size();
	if(!n) return 0;
	int i=0,j=1,k=0;
	while(i<n&&j<n&&k<n){
		const auto &x=s[(std::size_t(i)+k)%n];
		const auto &y=s[(std::size_t(j)+k)%n];
		if(x==y){
			++k;
			continue;
		}
		if(y<x){
			i+=k+1;
			if(i==j) ++i;
		} else{
			j+=k+1;
			if(i==j) ++j;
		}
		k=0;
	}
	return std::min(i,j);
}

// Duval，返回字典序非增的 Lyndon 因子的闭区间，O(n)。
template<class S>
std::vector<std::pair<int,int>> lyndon(const S &s){
	std::vector<std::pair<int,int>> out;
	int n=s.size();
	for(int i=0;i<n;){
		int j=i+1,k=i;
		while(j<n&&!(s[j]<s[k])){
			k=s[k]==s[j]?k+1:i;
			++j;
		}
		int len=j-k;
		while(i<=k){
			out.emplace_back(i,i+len-1);
			i+=len;
		}
	}
	return out;
}
} // 命名空间 cp::seq

namespace cp{
inline auto String::min_rotation() const{return seq::min_rotation(s);}
inline auto String::lyndon_factorization() const{return seq::lyndon(s);}
} // 命名空间 cp
