#pragma once
#include "../sequence/basic.hpp"

// a[i] 是 x^i 的系数。保留末尾的零，方便指定形式幂级数项数。
// cp::Polynomial<long long> f{1,2,3}; auto d=f.derivative(); // f.eval(2)==17，d 的系数为 {2,6}
// 基础运算沿用系数类型 T。需要模卷积时包含 polynomial/ntt.hpp，使用 f.ntt_mul(g,mod)。
namespace cp{
template<class T>
struct Polynomial:Sequence<T>{
	using Sequence<T>::Sequence;
	using Sequence<T>::a;
	using Sequence<T>::size;

	template<class Input=std::istream>
	static Polynomial read(int n,Input &in=std::cin){
		return Polynomial(Sequence<T>::read(n,in).a);
	}

	// 零多项式的次数为 -1。越界的项一律视为零。
	int degree() const{
		int i=size()-1;
		while(i>=0&&a[i]==T{}) --i;
		return i;
	}

	void trim(){a.resize(degree()+1);}
	T coeff(int i) const{return i>=0&&i<size()?a[i]:T{};}

	// 保留前 n 项，缺项补零。
	Polynomial prefix(int n) const{
		if(n<0) throw std::invalid_argument("negative series length");
		Polynomial f(n);
		std::copy_n(a.begin(),std::min(n,size()),f.a.begin());
		return f;
	}

	T eval(const T &x) const{
		T v{};
		for(int i=size();i-->0;) v=v*x+a[i];
		return v;
	}

	Polynomial derivative() const{
		Polynomial d(std::max(0,size()-1));
		for(int i=1;i<size();++i) d.a[i-1]=a[i]*T(i);
		return d;
	}

	Polynomial &operator+=(const Polynomial &b){
		if(size()<b.size()) this->resize(b.size());
		for(int i=0;i<b.size();++i) a[i]=a[i]+b.a[i];
		return *this;
	}

	Polynomial &operator-=(const Polynomial &b){
		if(size()<b.size()) this->resize(b.size());
		for(int i=0;i<b.size();++i) a[i]=a[i]-b.a[i];
		return *this;
	}

	friend Polynomial operator+(Polynomial a,const Polynomial &b){
		a+=b;
		return a;
	}

	friend Polynomial operator-(Polynomial a,const Polynomial &b){
		a-=b;
		return a;
	}
};
} // 命名空间 cp
