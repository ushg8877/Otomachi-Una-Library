#pragma once
#include "transform-size.hpp"
#include "mod-coeff.hpp"

// cp::Polynomial<int> f{1,2},g{3,4}; auto h=f.ntt_mul(g,7); // {3,3,1}
namespace cp::seq{
namespace poly_detail{
inline int power(int a,int k,int p){
	long long x=a,r=1;
	for(;k;k>>=1,x=x*x%p)
		if(k&1) r=r*x%p;
	return int(r);
}

// 正变换按频率抽取，逆变换按时间抽取。两者之间保持相同的位逆序，省掉重排。
// roots[h+j] 是长度 2h 时第 j 个旋转因子。较短层的偶数幂直接复用。
template<unsigned P>
struct NTT{
	Poly roots;

	explicit NTT(int len):roots(len){
		if(len<=1) return;
		roots[1]=1;
		for(int h=2;h<len;h*=2){
			unsigned step=power(3,(P-1)/(2*h),P);
			for(int i=h/2;i<h;++i){
				roots[2*i]=roots[i];
				roots[2*i+1]=mul(roots[i],step);
			}
		}
	}

	static unsigned mul(unsigned a,unsigned b){return 1ULL*a*b%P;}

	static unsigned add(unsigned a,unsigned b){
		unsigned x=a+b;
		return x>=P?x-P:x;
	}

	Poly forward(const Poly &src) const{
		int n=int(roots.size());
		Poly a(n);
		for(std::size_t i=0;i<src.size();++i) a[i]=unsigned(src[i])%P;
		for(int h=n/2;h;h/=2)
			for(int i=0;i<n;i+=2*h)
				for(int j=0;j<h;++j){
					unsigned x=a[i+j],y=a[i+j+h];
					a[i+j]=add(x,y);
					a[i+j+h]=mul(x+P-y,roots[h+j]);
				}
		return a;
	}

	void inverse(Poly &a) const{
		int n=int(a.size());
		for(int h=1;h<n;h*=2)
			for(int i=0;i<n;i+=2*h)
				for(int j=0;j<h;++j){
					unsigned x=a[i+j],y=mul(a[i+j+h],roots[h+j]);
					a[i+j]=add(x,y);
					a[i+j+h]=add(x,P-y);
				}
		std::reverse(a.begin()+1,a.end());
		unsigned scale=P-(P-1)/n;
		for(int &x:a) x=mul(x,scale);
	}
};

template<unsigned P>
Poly prime_mul(const Poly &a,const Poly &b,int len){
	NTT<P> plan(len);
	auto f=plan.forward(a);
	if(&a==&b){
		for(int &x:f) x=plan.mul(x,x);
	} else{
		auto g=plan.forward(b);
		for(int i=0;i<len;++i) f[i]=plan.mul(f[i],g[i]);
	}
	plan.inverse(f);
	f.resize(a.size()+b.size()-1);
	return f;
}

inline Poly mul(const Poly &a,const Poly &b,int p){
	if(a.empty()||b.empty()) return {};
	if(std::min(a.size(),b.size())<=16){
		Poly c(a.size()+b.size()-1);
		for(std::size_t i=0;i<a.size();++i)
			for(std::size_t j=0;j<b.size();++j) c[i+j]=int((c[i+j]+1LL*a[i]*b[j])%p);
		return c;
	}
	auto n=padded(a.size()+b.size()-1);
	constexpr int A=167772161,B=469762049,C=1224736769;
	if((p-1)%n==0){
		if(p==998244353) return prime_mul<998244353>(a,b,int(n));
		if(p==A) return prime_mul<A>(a,b,int(n));
		if(p==B) return prime_mul<B>(a,b,int(n));
		if(p==C) return prime_mul<C>(a,b,int(n));
	}
	if(n>(1u<<24)) throw std::length_error("CRT-NTT length exceeds 2^24");
	// 系数非负且有上界。按实际需要选择一个、两个或三个 NTT 素数。
	int max_a=*std::max_element(a.begin(),a.end());
	int max_b=&a==&b?max_a:*std::max_element(b.begin(),b.end());
	const auto bound=__int128(std::min(a.size(),b.size()))*max_a*max_b;
	auto x=prime_mul<A>(a,b,int(n));
	if(bound<A){
		for(int &v:x) v%=p;
		return x;
	}
	auto y=prime_mul<B>(a,b,int(n));
	static const int ib=inv(A,B);
	auto low=[&](std::size_t i){
		long long k=(y[i]-x[i]+B)*1LL*ib%B;
		return x[i]+k*A;
	};
	if(bound<1LL*A*B){
		for(std::size_t i=0;i<x.size();++i) x[i]=int(low(i)%p);
		return x;
	}
	auto z=prime_mul<C>(a,b,int(n));
	static const int ic=inv(int(1LL*A*B%C),C);
	const long long scale=1LL*A*B%p;
	for(std::size_t i=0;i<x.size();++i){
		long long v=low(i);
		long long t=(z[i]-v%C+C)*ic%C;
		x[i]=int((v+scale*t)%p);
	}
	return x;
}

inline Poly trunc_mul(const Poly &a,const Poly &b,int n,int p){
	auto c=mul(a,b,p);
	c.resize(n);
	return c;
}
} // 命名空间 poly_detail

// 任意 2..INT_MAX 模数；常见 NTT 素数直接变换，其他模数按需做多模 CRT。
// 三模 CRT 支持补齐长度 <= 2^24，此范围内整数卷积系数小于三模乘积。
template<class S,class R>
auto ntt_mul(const S &a,const R &b,int mod=998244353){
	auto x=poly_detail::normalize(a,mod);
	if constexpr(std::is_same_v<S,R>)
		if(std::addressof(a)==std::addressof(b)) return poly_detail::mul(x,x,mod);
	return poly_detail::mul(x,poly_detail::normalize(b,mod),mod);
}
} // 命名空间 cp::seq

namespace cp{
template<class T>
auto Sequence<T>::ntt_mul(const Sequence &b,int mod) const{
	return seq::ntt_mul(a,b.a,mod);
}
} // 命名空间 cp
