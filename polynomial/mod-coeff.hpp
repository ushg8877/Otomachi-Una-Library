#pragma once
#include "basic.hpp"

// 系数按升幂给出，模运算的结果规范到 [0,mod)。
namespace cp::seq::poly_detail{
using Poly=std::vector<int>;

inline int inv(int a,int p){
	long long x=a,y=p,u=1,v=0;
	while(y){
		auto q=x/y;
		auto r=x%y;
		x=y;
		y=r;
		auto t=u-q*v;
		u=v;
		v=t;
	}
	if(x!=1) throw std::domain_error("coefficient is not invertible");
	return int((u%p+p)%p);
}

inline void check_mod(int p){
	if(p<2) throw std::invalid_argument("expected modulus >= 2");
}

template<class T>
int residue(const T &x,int p){
	if constexpr(std::is_integral_v<T>){
		if constexpr(std::is_signed_v<T>){
			if(x>=0&&x<p) return int(x);
			using Wide=std::conditional_t<(sizeof(T)<=8),long long,__int128>;
			auto r=Wide(x)%p;
			return int(r<0?r+p:r);
		} else
			return int(x%static_cast<unsigned>(p));
	} else
		return int(x.val()%static_cast<unsigned>(p));
}

template<class S>
Poly normalize(const S &s,int p){
	check_mod(p);
	Poly a;
	a.reserve(s.size());
	for(auto x:s) a.push_back(residue(x,p));
	return a;
}
} // 命名空间 cp::seq::poly_detail
