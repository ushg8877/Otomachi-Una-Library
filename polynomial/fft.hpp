#pragma once
#include "transform-size.hpp"

// cp::Polynomial<int> f{1,2},g{3,4}; auto h=f.fft_mul(g); // {3,10,8}
namespace cp::seq{
namespace poly_detail{
template<class V>
void bit_reverse(V &a){
	for(std::size_t i=1,j=0;i<a.size();++i){
		auto k=a.size()/2;
		for(;j&k;k/=2) j^=k;
		j^=k;
		if(i<j) std::swap(a[i],a[j]);
	}
}
} // 命名空间 poly_detail

// FFT：浮点序列返回 long double，整数序列四舍五入到 long long。
// 系数过大时浮点误差可超过 0.5；需要严格模运算时使用 ntt_mul。O(N log N)。
template<class S,class R>
auto fft_mul(const S &a,const R &b){
	using A=typename S::value_type;
	using B=typename R::value_type;
	using Out=std::conditional_t<std::is_integral_v<A>&&std::is_integral_v<B>,long long,long double>;
	using C=std::complex<long double>;
	std::vector<Out> ans;
	if(a.empty()||b.empty()) return ans;
	auto n=poly_detail::padded(a.size()+b.size()-1);
	std::vector<C> f(n),g(n);
	for(std::size_t i=0;i<a.size();++i) f[i]=static_cast<long double>(a[i]);
	for(std::size_t i=0;i<b.size();++i) g[i]=static_cast<long double>(b[i]);
	auto transform=[&](std::vector<C> &x,bool inverse){
		poly_detail::bit_reverse(x);
		for(std::size_t h=1;h<n;h*=2){
			long double angle=(inverse?-1:1)*std::acos(-1.0L)/h;
			C step=std::polar(1.0L,angle);
			for(std::size_t i=0;i<n;i+=2*h){
				C w=1;
				for(std::size_t j=0;j<h;++j){
					C s=x[i+j],t=x[i+h+j]*w;
					x[i+j]=s+t;
					x[i+h+j]=s-t;
					w*=step;
				}
			}
		}
	};
	transform(f,false);
	transform(g,false);
	for(std::size_t i=0;i<n;++i) f[i]*=g[i];
	transform(f,true);
	ans.resize(a.size()+b.size()-1);
	for(std::size_t i=0;i<ans.size();++i){
		long double x=f[i].real()/n;
		if constexpr(std::is_integral_v<Out>){
			x=std::round(x);
			if(x<-std::ldexp(1.0L,63)||x>=std::ldexp(1.0L,63))
				throw std::overflow_error("FFT coefficient out of range");
			ans[i]=static_cast<long long>(x);
		} else
			ans[i]=x;
	}
	return ans;
}
} // 命名空间 cp::seq

namespace cp{
template<class T>
auto Sequence<T>::fft_mul(const Sequence &b) const{
	return seq::fft_mul(a,b.a);
}
} // 命名空间 cp
