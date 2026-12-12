#pragma once
#include "pollard-rho.cpp"

// 手动粘贴从这里开始，接在 pollard-rho.cpp 之后。全程支持无符号 64 位正模数。
namespace modular_roots_detail{
inline ull pow_mod(ull a,ull e,ull m){
	if(m&1){
		rho_detail::Arithmetic ring(m);
		return ring.decode(ring.power(a,e));
	}
	return NumberTheory::pow_mod(a,e,m);
}
} // 命名空间 modular_roots_detail

// 乘法阶，无逆元时返回 nullopt。例：multiplicative_order(2,7) 返回 3。
inline optional<ull> multiplicative_order(ull a,ull m){
	assert(m>=2);
	if(std::gcd(a,m)!=1) return nullopt;
	ull order=euler_phi(m);
	for(auto [p,e]:factorize(order)){
		while(order%p==0&&modular_roots_detail::pow_mod(a,order/p,m)==1) order/=p;
	}
	return order;
}

// 求模 m 的最小正原根。m>=2，原根存在当且仅当 m 为 2、4、奇素数幂或其两倍。
inline optional<ull> primitive_root(ull m){
	using namespace modular_roots_detail;
	assert(m>=2);
	if(m==2) return 1;
	if(m==4) return 3;
	if(m%4==0) return nullopt;
	ull q=(m%2==0?m/2:m);
	auto ps=factor(q);
	if(ps.front()!=ps.back()) return nullopt;
	ull phi=q/ps[0]*(ps[0]-1);
	auto divisors=factor(phi);
	divisors.erase(unique(divisors.begin(),divisors.end()),divisors.end());
	for(ull g=2;g<m;++g)
		if(std::gcd(g,m)==1){
			bool ok=true;
			for(ull p:divisors)
				if(pow_mod(g,phi/p,m)==1){
					ok=false;
					break;
				}
			if(ok) return g;
		}
	return nullopt;
}

// Cipolla 求 x^2=a (mod p) 的较小非负根，p 为质数，无解返回 nullopt。
// 两根为 r 与 (p-r)%p。期望 O(log p) 次模乘。
inline optional<ull> Cipolla(ull a,ull p){
	using namespace modular_roots_detail;
	assert(p>=2);
	a%=p;
	if(p==2||a==0) return a;
	const rho_detail::Arithmetic ring(p);
	ull target=ring.mul(a,ring.square_r);
	if(p%4==3){
		ull root=ring.power(a,p/4+1);
		if(ring.mul(root,root)!=target) return nullopt;
		root=ring.decode(root);
		return min(root,p-root);
	}
	if(ring.power(a,p/2)!=ring.one) return nullopt;
	static thread_local mt19937_64 rng(1145141919);
	ull b,d;
	do{
		b=uniform_int_distribution<ull>(0,p-1)(rng);
		ull sq=ring.mul(b,b);
		d=sq-target+(sq<target?p:0);
	} while(ring.power(ring.decode(d),p/2)!=p-ring.one);
	// b 均匀取遍 Montgomery 剩余系；在扩域中计算 (b + sqrt(d))^((p+1)/2)。
	auto add=[p](ull x,ull y){
		return x>=p-y?x-(p-y):x+y;
	};
	using Pair=pair<ull,ull>;
	auto product=[&](Pair x,Pair y) -> Pair{
		ull u=ring.mul(x.first,y.first),v=ring.mul(ring.mul(x.second,y.second),d);
		ull z=ring.mul(x.first,y.second),w=ring.mul(x.second,y.first);
		return {add(u,v),add(z,w)};
	};
	Pair r{ring.one,0},base{b,ring.one};
	for(ull e=p/2+1;e;e>>=1,base=product(base,base))
		if(e&1) r=product(r,base);
	r.first=ring.decode(r.first);
	return min(r.first,p-r.first);
}

inline optional<ull> NumberTheory::primitive_root(ull m){return ::primitive_root(m);}

inline optional<ull> NumberTheory::multiplicative_order(ull a,ull m){return ::multiplicative_order(a,m);}

inline optional<ull> NumberTheory::cipolla(ull a,ull p){return Cipolla(a,p);}
