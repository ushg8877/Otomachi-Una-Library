#pragma once
#include "basic.hpp"
#include "../string/all.hpp"

namespace cp{
template<class T>
auto Sequence<T>::kmp_pi() const{
	return seq::kmp_pi(a);
}

template<class T>
auto Sequence<T>::kmp_find(const Sequence &pattern) const{
	return seq::kmp_find(a,pattern.a);
}

template<class T>
auto Sequence<T>::z_func() const{
	return seq::z_func(a);
}

template<class T>
auto Sequence<T>::manacher() const{
	return seq::manacher(a);
}

template<class T>
auto Sequence<T>::rolling_hash() const{
	return seq::rolling_hash(a);
}

template<class T>
template<class Encode>
auto Sequence<T>::rolling_hash(Encode encode) const{
	return seq::rolling_hash(a,std::move(encode));
}

template<class T>
auto Sequence<T>::suffix_array() const{
	return seq::make_suffix_array(a,[](const auto &v){return seq::arg_sort(v);});
}

template<class T>
auto Sequence<T>::build_sam() const{
	return seq::build_sam(a);
}

template<class T>
auto Sequence<T>::build_pam() const{
	return seq::build_pam(a);
}

template<class T>
auto Sequence<T>::build_ac_automaton(const std::vector<std::vector<T>> &patterns){
	return seq::build_ac(patterns);
}

template<class T>
auto Sequence<T>::min_rotation() const{
	return seq::min_rotation(a);
}

template<class T>
auto Sequence<T>::lyndon_factorization() const{
	return seq::lyndon(a);
}

template<class T>
int Sequence<T>::min_period() const{
	return seq::min_period(a);
}
} // 命名空间 cp
