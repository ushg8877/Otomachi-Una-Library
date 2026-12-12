#pragma once
#include "basic.hpp"

namespace cp::seq{
// 字符也可以是任意可比较的序列元素。所有位置从 0 编号。
template<class S>
std::vector<int> kmp_pi(const S &s){
	std::vector<int> p(s.size());
	for(int i=1,j=0;i<int(s.size());++i){
		while(j&&!(s[i]==s[j])) j=p[j-1];
		if(s[i]==s[j]) ++j;
		p[i]=j;
	}
	return p;
}

// 最小正周期允许最后一段不完整。空串返回 0；整段重复另检查 size()%period。
template<class S>
int min_period(const S &s){
	return s.empty()?0:int(s.size())-kmp_pi(s).back();
}

template<class S,class P>
std::vector<int> kmp_find(const S &s,const P &pattern){
	std::vector<int> hits;
	if(pattern.size()>s.size()) return hits;
	if(pattern.empty()){
		hits.resize(s.size()+1);
		std::iota(hits.begin(),hits.end(),0);
		return hits;
	}
	auto p=kmp_pi(pattern);
	for(int i=0,j=0;i<int(s.size());++i){
		while(j&&!(s[i]==pattern[j])) j=p[j-1];
		if(s[i]==pattern[j]) ++j;
		if(j==int(p.size())){
			hits.push_back(i+1-j);
			j=p[j-1];
		}
	}
	return hits;
}

template<class S>
std::vector<int> z_func(const S &s){
	int n=s.size();
	std::vector<int> z(n);
	if(n) z[0]=n;
	for(int i=1,l=0,r=0;i<n;++i){
		if(i<r){
			// 匹配在已知区间内结束，无需再比较右端字符。
			z[i]=z[i-l];
			if(z[i]<r-i) continue;
			z[i]=r-i;
		}
		while(i+z[i]<n&&s[z[i]]==s[i+z[i]]) ++z[i];
		if(i+z[i]>r) l=i,r=i+z[i];
	}
	return z;
}
} // 命名空间 cp::seq

namespace cp{
inline auto String::min_period() const{return seq::min_period(s);}
inline auto String::kmp_pi() const{return seq::kmp_pi(s);}
inline auto String::kmp_find(std::string_view pattern) const{return seq::kmp_find(s,pattern);}
inline auto String::z_func() const{return seq::z_func(s);}
} // 命名空间 cp
