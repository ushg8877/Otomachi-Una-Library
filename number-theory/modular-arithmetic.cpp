////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/number-theory/modular-arithmetic.cpp
//
////////////////////////////////////////////////////////////////
#pragma once
#include "basic.hpp"

// 手动粘贴从这里开始，接在 NumberTheory 定义之后。
using ull=unsigned long long;

inline ull gcd(ull x,ull y){return NumberTheory::gcd(x,y);}

inline ull lcm(ull x,ull y){
	if(!x||!y) return 0;
	x/=gcd(x,y);
	assert(x<=ULLONG_MAX/y);
	return x*y;
}

// 返回 {gcd(x,M),y}，满足 x*y=gcd(x,M) (mod M)，0<=y<M/gcd(x,M)。
inline pair<ll,ll> inv_gcd(ll x,ll M){
	assert(M>0);
	if(x<0||x>=M){
		x%=M;
		if(x<0) x+=M;
	}
	ll a=M,b=x,y=0,z=1;
	while(b){
		ll q=a/b,c=a-q*b,w=y-q*z;
		a=b;
		b=c;
		y=z;
		z=w;
	}
	if(y<0) y+=M/a;
	return {a,y};
}

// 线性同余方程 a*x=b (mod m) 的解为 x=r (mod period)，无解返回 nullopt。
// 例：solve_congruence(6,9,15) 得到 {4,5}。
inline optional<pair<ll,ll>> solve_congruence(ll a,ll b,ll m){
	auto [g,inv_a]=inv_gcd(a,m);
	if(b%g) return nullopt;
	ll period=m/g;
	ll r=(__int128)inv_a*(b/g)%period;
	if(r<0) r+=period;
	return pair<ll,ll>{r,period};
}

inline ll inv(ll x,ll M){
	auto [g,y]=inv_gcd(x,M);
	assert(g==1);
	return y;
}

// 同余方程的构造、合并与判定。
struct COE{
	ll r,M;

	COE():r(0),M(1){}

	COE(ll _r,ll _M):r(_r),M(_M){
		assert(M>0);
		if(r<0||r>=M){
			r%=M;
			if(r<0) r+=M;
		}
	}

	inline bool empty() const{return M==-1;}

	inline bool accept(ll x) const{
		if(empty()) return false;
		if(0<=x&&x<M) return x==r;
		x%=M;
		return (x<0?x+M:x)==r;
	}

	inline COE &operator+=(const COE &x){
		if(empty()||x.empty()){
			M=-1;
			return *this;
		}
		ll r1=x.r,m1=x.M;
		if(M<m1){
			swap(r,r1);
			swap(M,m1);
		}
		if(M%m1==0){
			if(r%m1!=r1) M=-1;
			return *this;
		}
		auto [g,i]=inv_gcd(M,m1);
		if((r1-r)%g){
			M=-1;
			return *this;
		}
		ll u=m1/g;
		assert(M<=LLONG_MAX/u);
		ll k=(__int128)((r1-r)/g)*i%u;
		r+=k*M;
		M*=u;
		if(r<0) r+=M;
		return *this;
	}

	inline COE operator+(const COE &x) const{return COE(*this)+=x;}
};

inline ll NumberTheory::inv(ll a,ll m){return ::inv(a,m);}

inline optional<pair<ll,ll>> NumberTheory::solve_congruence(ll a,ll b,ll m){return ::solve_congruence(a,b,m);}
