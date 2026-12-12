#pragma once
#include "basic.hpp"

namespace cp{
// 常见幺半群。例：MinInfo<int>{3}+MinInfo<int>{5} 得到 3；
// MaxInfo<int>{3}+MaxInfo<int>{5} 得到 5；GcdInfo<unsigned>{12}+GcdInfo<unsigned>{18} 得到 6。
// GcdInfo、LcmInfo 使用非负数；LcmInfo<unsigned>{4}+LcmInfo<unsigned>{6} 得到 12，结果须能由 T 表示。
// BitAndInfo<unsigned>{3}+BitAndInfo<unsigned>{5} 得到 1，BitOrInfo 对同一输入得到 7。
namespace algebra_detail{
template<class T>
struct Minimum{
	static T identity(){
		if constexpr(std::numeric_limits<T>::has_infinity)
			return std::numeric_limits<T>::infinity();
		else
			return std::numeric_limits<T>::max();
	}

	static T combine(T a,T b){return std::min(a,b);}
};

template<class T>
struct Maximum{
	static T identity(){
		if constexpr(std::numeric_limits<T>::has_infinity)
			return -std::numeric_limits<T>::infinity();
		else
			return std::numeric_limits<T>::lowest();
	}

	static T combine(T a,T b){return std::max(a,b);}
};

template<class T>
struct Gcd{
	static T identity(){return T(0);}

	static T combine(T a,T b){return std::gcd(a,b);}
};

template<class T>
struct Lcm{
	static T identity(){return T(1);}

	static T combine(T a,T b){return std::lcm(a,b);}
};

template<class T>
struct BitsAnd{
	static T identity(){return static_cast<T>(~T(0));}

	static T combine(T a,T b){return static_cast<T>(a&b);}
};

template<class T>
struct BitsOr{
	static T identity(){return T(0);}

	static T combine(T a,T b){return static_cast<T>(a|b);}
};
} // 命名空间 algebra_detail

template<class T,class Op>
struct MonoidValue{
	T value=Op::identity();

	friend MonoidValue operator+(const MonoidValue &a,const MonoidValue &b){return {Op::combine(a.value,b.value)};}
};
template<class T>
using MinInfo=MonoidValue<T,algebra_detail::Minimum<T>>;
template<class T>
using MaxInfo=MonoidValue<T,algebra_detail::Maximum<T>>;
template<class T>
using GcdInfo=MonoidValue<T,algebra_detail::Gcd<T>>;
template<class T>
using LcmInfo=MonoidValue<T,algebra_detail::Lcm<T>>;
template<class T>
using BitAndInfo=MonoidValue<T,algebra_detail::BitsAnd<T>>;
template<class T>
using BitOrInfo=MonoidValue<T,algebra_detail::BitsOr<T>>;

// 非空最大子段和。单位元是空区间，全负数组的答案是最大元素。
// MaxSubarrayInfo<int> a(-5),b(2); (a+b).best == 2。
template<class T>
struct MaxSubarrayInfo{
	bool empty=true;
	T sum{},prefix{},suffix{},best{};
	MaxSubarrayInfo()=default;

	explicit MaxSubarrayInfo(T v):empty(false),sum(v),prefix(v),suffix(v),best(v){}

	friend MaxSubarrayInfo operator+(const MaxSubarrayInfo &a,const MaxSubarrayInfo &b){
		if(a.empty) return b;
		if(b.empty) return a;
		MaxSubarrayInfo c;
		c.empty=false;
		c.sum=a.sum+b.sum;
		c.prefix=std::max(a.prefix,a.sum+b.prefix);
		c.suffix=std::max(b.suffix,a.suffix+b.sum);
		c.best=std::max({a.best,b.best,a.suffix+b.prefix});
		return c;
	}

	void reverse(){std::swap(prefix,suffix);}
};

// x <- mul*x+add。先应用已有标记，再应用传入标记，单位标记为 (1,0)。
// AffineTag<int> t{2,3}; t.apply({4,5}); 此时 t 为 (8,17)。
template<class T>
struct AffineTag{
	T mul=T(1),add=T(0);

	void apply(const AffineTag &t){
		add=t.mul*add+t.add;
		mul=t.mul*mul;
	}
};

// RangeSumInfo<int> leaf(0) 是一个值为零的点，默认构造则是长度为零的区间。
template<class T>
struct RangeSumInfo{
	T sum{};
	int length=0;
	RangeSumInfo()=default;

	explicit RangeSumInfo(T x):sum(x),length(1){}

	friend RangeSumInfo operator+(const RangeSumInfo &a,const RangeSumInfo &b){
		RangeSumInfo c;
		c.sum=a.sum+b.sum;
		c.length=a.length+b.length;
		return c;
	}

	void apply(const AffineTag<T> &t){sum=t.mul*sum+t.add*T(length);}

	void reverse(){}
};
} // 命名空间 cp
