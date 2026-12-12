#pragma once
#include "bm.hpp"
#include "ntt.hpp"

// cp::Polynomial<int> a{0,1,1,2,3,5}; auto x=a.linear_recurrence_kth(10); // 55
namespace cp::seq{

// Bostan–Mori，第 k 项从 0 计；给定 d 阶递推及最少 d 项初值，O(M(d) log(k+1))。
template<class S,class R,class=decltype(std::declval<const R &>().size())>
int linear_recurrence_kth(const S &src,const R &coeff,std::uint64_t k,int mod=998244353){
	using namespace poly_detail;
	auto a=normalize(src,mod),c=normalize(coeff,mod);
	if(k<a.size()) return a[std::size_t(k)];
	if(a.size()<c.size()) throw std::invalid_argument("too few initial values");
	if(c.empty()) return 0;
	a.resize(c.size());
	Poly q(c.size()+1);
	q[0]=1;
	for(std::size_t i=0;i<c.size();++i) q[i+1]=c[i]?mod-c[i]:0;
	auto p=trunc_mul(a,q,int(c.size()),mod);
	while(k){
		if(k<p.size()) p.resize(std::size_t(k)+1);
		if(k<q.size()) q.resize(std::size_t(k)+1);
		auto neg=q;
		for(std::size_t i=1;i<neg.size();i+=2)
			if(neg[i]) neg[i]=mod-neg[i];
		auto num=mul(p,neg,mod),den=mul(q,neg,mod);
		p.resize((num.size()+1-(k&1))/2);
		if(p.empty()) return 0;
		for(std::size_t i=0;i<p.size();++i) p[i]=num[2*i+(k&1)];
		for(std::size_t i=0;i<q.size();++i) q[i]=den[2*i];
		k>>=1;
	}
	return int(1LL*p[0]*inv(q[0],mod)%mod);
}

template<class S>
int linear_recurrence_kth(const S &a,std::uint64_t k,int mod=998244353){
	auto c=berlekamp_massey(a,mod);
	return linear_recurrence_kth(a,c,k,mod);
}
} // 命名空间 cp::seq

namespace cp{
template<class T>
auto Sequence<T>::linear_recurrence_kth(unsigned long long k,int mod) const{
	return seq::linear_recurrence_kth(a,k,mod);
}

template<class T>
auto Sequence<T>::linear_recurrence_kth(const Sequence &coeff,unsigned long long k,int mod) const{
	return seq::linear_recurrence_kth(a,coeff.a,k,mod);
}
} // 命名空间 cp
