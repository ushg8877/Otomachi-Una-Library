#pragma once
#include "mod-coeff.hpp"

// cp::Polynomial<int> a{0,1,1,2,3,5}; auto c=a.berlekamp_massey(); // {1,1}
namespace cp::seq{

// O(n²)。在质数模下由前缀推得最短递推 c，a[i]=sum c[j]*a[i-1-j]。
template<class S>
auto berlekamp_massey(const S &src,int mod=998244353){
	auto a=poly_detail::normalize(src,mod);
	std::vector<int> cur{1},prev{1};
	int len=0,shift=1,last=1;
	for(int i=0;i<int(a.size());++i){
		__uint128_t acc=a[i];
		for(int j=1;j<=len;++j) acc+=1ULL*cur[j]*a[i-j];
		long long d=acc%mod;
		if(!d){
			++shift;
			continue;
		}
		bool grow=2LL*len<=i;
		std::vector<int> old;
		if(grow) old=cur;
		long long c=d*poly_detail::inv(last,mod)%mod;
		cur.resize(std::max(cur.size(),prev.size()+shift));
		for(int j=0;j<int(prev.size());++j){
			int diff=cur[j+shift]-int(c*prev[j]%mod);
			cur[j+shift]=diff<0?diff+mod:diff;
		}
		if(grow){
			len=i+1-len;
			prev=std::move(old);
			last=int(d);
			shift=1;
		} else
			++shift;
	}
	std::vector<int> out(len);
	for(int i=0;i<len;++i) out[i]=cur[i+1]?mod-cur[i+1]:0;
	return out;
}
} // 命名空间 cp::seq

namespace cp{
template<class T>
auto Sequence<T>::berlekamp_massey(int mod) const{
	return seq::berlekamp_massey(a,mod);
}
} // 命名空间 cp
