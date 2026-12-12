#pragma once
#include "ntt.hpp"

// n 为保留项数。cp::Polynomial<int> f{1,-1}; auto g=f.poly_inv(4); // {1,1,1,1}
namespace cp::seq{
namespace poly_detail{
inline void trim(Poly &a){
	while(!a.empty()&&!a.back()) a.pop_back();
}

inline void check_n(int n){
	if(n<0) throw std::invalid_argument("negative series length");
}

inline Poly inverse(const Poly &a,int n,int p){
	check_n(n);
	if(n==0) return {};
	if(a.empty()) throw std::domain_error("zero series");
	Poly b{inv(a[0],p)};
	while(int(b.size())<n){
		int k=int(std::min<long long>(n,2LL*b.size()));
		Poly prefix(a.begin(),a.begin()+std::min<std::size_t>(a.size(),k));
		// 对 998244353，循环卷积的回卷只影响已知的低半段。两次乘法共用 b 的频谱。
		if(p==998244353&&b.size()>=32&&b.size()<(1u<<23)){
			int h=int(b.size());
			NTT<998244353> plan(2*h);
			auto u=plan.forward(prefix),v=plan.forward(b);
			for(int i=0;i<2*h;++i) u[i]=plan.mul(u[i],v[i]);
			plan.inverse(u);
			std::fill(u.begin(),u.begin()+h,0);
			u=plan.forward(u);
			for(int i=0;i<2*h;++i) u[i]=plan.mul(u[i],v[i]);
			plan.inverse(u);
			b.resize(k);
			for(int i=h;i<k;++i) b[i]=u[i]?p-u[i]:0;
			continue;
		}
		auto e=trunc_mul(prefix,b,k,p);
		for(auto &x:e)
			if(x) x=p-x;
		e[0]=int((2LL+e[0])%p);
		b=trunc_mul(b,e,k,p);
	}
	return b;
}

inline Poly logarithm(const Poly &a,int n,int p){
	check_n(n);
	if(!n) return {};
	if(a.empty()||a[0]!=1) throw std::domain_error("log requires constant 1");
	Poly dif(std::min<std::size_t>(n,a.size())-1);
	for(int i=0;i<int(dif.size());++i) dif[i]=int(1LL*(i+1)*a[i+1]%p);
	auto q=trunc_mul(dif,inverse(a,n-1,p),n-1,p);
	// 批量求逆只用一次扩展欧几里得；积是单位当且仅当各因子都是单位。
	Poly ans(n);
	ans[0]=1;
	for(int i=1;i<n;++i) ans[i]=int(1LL*ans[i-1]*i%p);
	long long scale=inv(ans.back(),p);
	for(int i=n-1;i>0;--i){
		ans[i]=int(scale*ans[i-1]%p*q[i-1]%p);
		scale=scale*i%p;
	}
	ans[0]=0;
	return ans;
}
} // 命名空间 poly_detail

template<class S>
auto poly_inv(const S &a,int n,int mod=998244353){
	return poly_detail::inverse(poly_detail::normalize(a,mod),n,mod);
}

template<class S>
auto poly_ln(const S &a,int n,int mod=998244353){
	return poly_detail::logarithm(poly_detail::normalize(a,mod),n,mod);
}

// Newton 倍增。exp 要求常数项 0，ln 要求常数项 1；两者都要求 1..n-1 在模数下可逆。
template<class S>
auto poly_exp(const S &a,int n,int mod=998244353){
	auto f=poly_detail::normalize(a,mod);
	poly_detail::check_n(n);
	if(!n) return std::vector<int>{};
	if(!f.empty()&&f[0]) throw std::domain_error("exp requires constant 0");
	std::vector<int> b{1};
	while(int(b.size())<n){
		int k=int(std::min<long long>(n,2LL*b.size()));
		auto e=poly_detail::logarithm(b,k,mod);
		for(int i=0;i<k;++i) e[i]=int(((i<int(f.size())?f[i]:0)-e[i]+(long long)mod)%mod);
		e[0]=1;
		b=poly_detail::trunc_mul(b,e,k,mod);
	}
	return b;
}

// 非负整数幂，含 0^0=1；O(M(n) log(k+1))。不要求模数为质数。
template<class S>
auto poly_pow(const S &a,std::uint64_t k,int n,int mod=998244353){
	auto f=poly_detail::normalize(a,mod);
	poly_detail::check_n(n);
	if(!n) return std::vector<int>{};
	if(int(f.size())>n) f.resize(n);
	poly_detail::trim(f);
	std::vector<int> ans{1};
	if(k&&f.empty()) return std::vector<int>(n);
	auto product=[&](const auto &x,const auto &y){
		auto z=poly_detail::mul(x,y,mod);
		if(int(z.size())>n) z.resize(n);
		poly_detail::trim(z);
		return z;
	};
	for(;k;k>>=1){
		if(k&1) ans=product(ans,f);
		if(k>1) f=product(f,f);
	}
	ans.resize(n);
	return ans;
}

// 返回 {商,余式}，零多项式表示为空；除式首项系数须为单位。
template<class S,class R>
auto poly_div_mod(const S &a,const R &b,int mod=998244353){
	using namespace poly_detail;
	auto f=normalize(a,mod),g=normalize(b,mod);
	trim(f);
	trim(g);
	if(g.empty()) throw std::domain_error("zero divisor");
	if(f.size()<g.size()) return std::make_pair(Poly{},f);
	int k=int(f.size()-g.size()+1);
	Poly rf(f.rbegin(),f.rbegin()+k),rg(g.rbegin(),g.rend());
	auto q=trunc_mul(rf,inverse(rg,k,mod),k,mod);
	std::reverse(q.begin(),q.end());
	auto sub=mul(q,g,mod);
	for(std::size_t i=0;i<f.size();++i) f[i]=int((f[i]-sub[i]+(long long)mod)%mod);
	trim(f);
	return std::make_pair(q,f);
}
} // 命名空间 cp::seq

namespace cp{
template<class T>
auto Sequence<T>::poly_inv(int n,int mod) const{
	return seq::poly_inv(a,n,mod);
}

template<class T>
auto Sequence<T>::poly_ln(int n,int mod) const{
	return seq::poly_ln(a,n,mod);
}

template<class T>
auto Sequence<T>::poly_exp(int n,int mod) const{
	return seq::poly_exp(a,n,mod);
}

template<class T>
auto Sequence<T>::poly_pow(unsigned long long k,int n,int mod) const{
	return seq::poly_pow(a,k,n,mod);
}

template<class T>
auto Sequence<T>::poly_div_mod(const Sequence &b,int mod) const{
	return seq::poly_div_mod(a,b.a,mod);
}
} // 命名空间 cp
