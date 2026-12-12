#pragma once
#include "basic.hpp"

// FFT、NTT、FWT 都补齐到不小于所需长度的最小二次幂。
namespace cp::seq::poly_detail{
inline std::size_t padded(std::size_t need){
	std::size_t n=1;
	while(n<need){
		if(n>std::numeric_limits<std::size_t>::max()/2) throw std::length_error("transform too large");
		n*=2;
	}
	return n;
}
} // 命名空间 cp::seq::poly_detail
