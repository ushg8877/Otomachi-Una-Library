#pragma once
#include "transform-size.hpp"

// cp::Polynomial<long long> f{1,2},g{3,4}; auto h=f.fwt_xor(g); // {11,10}
namespace cp::seq{
namespace poly_detail{
enum class BitOp{Or,And,Xor};

// 只有模整数可以把除法换成乘逆元。大整数等自定义类型要逐层精确除以 2。
template<class T,class=void>
inline constexpr bool modular=false;
template<class T>
inline constexpr bool modular<T,std::void_t<decltype(T::mod()),decltype(std::declval<T>().inv())>> = true;

template<BitOp op,bool inverse,class T>
void bit_transform(std::vector<T> &a){
	for(std::size_t k=1;k<a.size();k*=2)
		for(std::size_t i=0;i<a.size();i+=2*k)
			for(std::size_t j=0;j<k;++j){
				T x=a[i+j],y=a[i+j+k];
				if constexpr(op==BitOp::Or){
					a[i+j+k]=inverse?y-x:y+x;
				} else if constexpr(op==BitOp::And){
					a[i+j]=inverse?x-y:x+y;
				} else if constexpr(std::is_integral_v<T>){
					using W=std::conditional_t<(sizeof(T)<=4),long long,__int128>;
					W u=W(x)+y,v=W(x)-y;
					if(inverse){
						u/=2;
						v/=2;
					}
					if(u<std::numeric_limits<T>::lowest()||u>std::numeric_limits<T>::max()||
					    v<std::numeric_limits<T>::lowest()||v>std::numeric_limits<T>::max())
						throw std::overflow_error("FWT coefficient out of range");
					a[i+j]=T(u);
					a[i+j+k]=T(v);
				} else{
					a[i+j]=x+y;
					a[i+j+k]=x-y;
					if constexpr(op==BitOp::Xor&&inverse&&!modular<T>){
						a[i+j]=a[i+j]/T(2);
						a[i+j+k]=a[i+j+k]/T(2);
					}
				}
			}
	// 模域中的逆变换最后统一归一化，一次求逆即可。
	if constexpr(modular<T>&&inverse&&op==BitOp::Xor){
		if(a.size()>1){
			T half=T(1)/T(2),scale=half;
			for(std::size_t k=2;k<a.size();k*=2) scale=scale*half;
			for(T &x:a) x=x*scale;
		}
	}
}

template<BitOp op,class S,class R>
auto bit_convolve(const S &a,const R &b){
	using T=typename S::value_type;
	if(a.empty()||b.empty()) return std::vector<T>{};
	auto n=padded(std::max(a.size(),b.size()));
	std::vector<T> x(a.begin(),a.end()),y(b.begin(),b.end());
	x.resize(n);
	y.resize(n);
	bit_transform<op,false>(x);
	bit_transform<op,false>(y);
	for(std::size_t i=0;i<n;++i) x[i]=x[i]*y[i];
	bit_transform<op,true>(x);
	return x;
}
} // 命名空间 poly_detail

// 位卷积，长度补到不小于两个输入的最小二次幂。整数中间结果须可表示；模域 XOR 要求 2 可逆。
template<class S,class R>
auto fwt_or(const S &a,const R &b){
	return poly_detail::bit_convolve<poly_detail::BitOp::Or>(a,b);
}

template<class S,class R>
auto fwt_and(const S &a,const R &b){
	return poly_detail::bit_convolve<poly_detail::BitOp::And>(a,b);
}

template<class S,class R>
auto fwt_xor(const S &a,const R &b){
	return poly_detail::bit_convolve<poly_detail::BitOp::Xor>(a,b);
}
} // 命名空间 cp::seq

namespace cp{
template<class T>
auto Sequence<T>::fwt_or(const Sequence &b) const{
	return seq::fwt_or(a,b.a);
}

template<class T>
auto Sequence<T>::fwt_and(const Sequence &b) const{
	return seq::fwt_and(a,b.a);
}

template<class T>
auto Sequence<T>::fwt_xor(const Sequence &b) const{
	return seq::fwt_xor(a,b.a);
}
} // 命名空间 cp
