#define LINEAR_SIEVE_NO_GLOBALS
#include "number-theory/linear-sieve.cpp"
#include "number-theory/modular-arithmetic.cpp"
#include "number-theory/congruences.cpp"
#include "number-theory/pollard-rho.cpp"
#include "number-theory/modular-roots.cpp"
#include "number-theory/segmented-sieve.cpp"
#include "number-theory/prime-count.cpp"
#include "number-theory/dujiao-sieve.cpp"
#include "number-theory/min25-sieve.cpp"
#include "math/composite-binomial.cpp"
#include "math/lucas.cpp"

namespace dyn{
#include "math/dynamic-mod-int.cpp"
}

using dyn::mint;
#include "math/matrix.cpp"
#include "math/linear-basis/xor.cpp"
#if __has_include("sequence/polynomial.hpp")
#include "sequence/polynomial.hpp"
#else
#include "generic/seq-poly.hpp"
#endif
using clk=chrono::steady_clock;

template<class F>
void bench(const char *name,F fn){
	auto t=clk::now();
	ull res=fn();
	cout<<name<<' '<<chrono::duration<double,milli>(clk::now()-t).count()<<' '<<res<<endl;
}

int main(){
	mt19937_64 rand64(301);
	bench("rho",[&](){
		ull sum=0;
		for(int i=0;i<200;++i){
			ull a=3900000001+(rand64()%100000000)*2,b=3900000001+(rand64()%100000000)*2;
			while(!is_prime(a)) a+=2;
			while(!is_prime(b)) b+=2;
			sum+=factor(a*b)[0];
		}
		return sum;
	});
	bench("rho60",[&](){
		ull sum=0;
		for(int i=0;i<280;++i){
			ull a=900000001+(rand64()%50000000)*2,b=900000001+(rand64()%50000000)*2;
			while(!is_prime(a)) a+=2;
			while(!is_prime(b)) b+=2;
			sum+=factor(a*b)[0];
		}
		return sum;
	});
	bench("primality",[&](){
		ull sum=0;
		for(int i=0;i<500000;++i) sum+=is_prime(rand64());
		return sum;
	});
	bench("roots",[&](){
		ull sum=0;
		for(int i=0;i<40000;++i) sum+=Cipolla(rand64(),998244353).value_or(0);
		return sum;
	});
	bench("bsgs",[&](){
		ull sum=0;
		for(int i=0;i<35;++i) sum+=BSGS(5,rand64()%1000000006+1,1000000007);
		return sum;
	});
	bench("sieve",[&](){
		LinearSieve s(4000000);
		return accumulate(s.phi.begin(),s.phi.end(),0ULL);
	});
	bench("segmented",[&](){
		SegmentedSieve s(1000000000000LL);
		ull sum=0;
		s.visit(999980000000LL,s.limit,[&](ll p){sum+=p;});
		return sum;
	});
	bench("pi",[&](){
		Prime_Count pc(100000000000LL);
		return pc.query(pc.n);
	});
	bench("dujiao",[&](){
		du_jiao d;
		d.init_phi(100000);
		return d.sum_phi(10000000000LL);
	});
	bench("min25",[&](){
		using Z=__int128;
		vector<Min25Term<Z>> terms={{1,[](ll p){return Z(p);},[](ll x){return Z(x)*(x+Z(1))/2;}},
		    {-1,[](ll){return Z(1);},[](ll x){return Z(x);}}};
		return min25_sum<Z>(1000000000LL,terms,[](ll p,int,ll q){return Z(q-q/p);});
	});
	bench("lucas",[&](){
		Lucas cb(97);
		ull sum=0;
		for(int i=0;i<2000000;i++)
			sum+=cb.C(97ULL*97*97*97*97*97*97*97*97-1,rand64()%760231058654565217ULL);
		return sum;
	});
	bench("composite",[&](){
		CompositeBinomial cb(1024*729);
		ull sum=0;
		for(int i=0;i<130000;i++) sum+=cb.C(rand64(),10+rand64()%2000);
		return sum;
	});
	bench("xor",[&](){
		Xor_Basis b;
		ull sum=0;
		for(int i=0;i<450000;i++) sum+=b.insert(rand64()),sum+=b.ask(rand64());
		return sum;
	});
	mint::setM(998244353);
	bench("mod",[&](){
		mint a=233,b=123;
		for(int i=0;i<18000000;i++){
			a*=b;
			b+=5;
		}
		return a.val();
	});
	Matrix<mint> a(360,vector<mint>(360));
	for(auto &v:a)
		for(auto &x:v) x=rand64();
	bench("mat",[&](){
		auto b=mat_mul(a,a);
		ull x=0;
		for(auto &v:b)
			for(auto &z:v) x+=z.val();
		return x;
	});
	Matrix<ll> d(175,vector<ll>(175));
	for(auto &v:d)
		for(auto &x:v) x=rand64()%1000000000;
	bench("det",[&](){return det_mod(d,1000000000);});
	vector<int> x(1<<17),y(x);
	for(int &i:x) i=rand64()%1000000000;
	for(int &i:y) i=rand64()%1000000000;
	for(int p:{998244353,1000000007})
		bench(p==998244353?"seqntt":"seqcrt",[&](){
			auto z=cp::seq::ntt_mul(x,y,p);
			return accumulate(z.begin(),z.end(),0ULL);
		});
	x.resize(65536);
	x[0]=1;
	bench("inv",[&](){
		auto z=cp::seq::poly_inv(x,65536);
		return accumulate(z.begin(),z.end(),0ULL);
	});
	bench("bm",[&](){
		x.resize(5500);
		auto z=cp::seq::berlekamp_massey(x);
		return accumulate(z.begin(),z.end(),0ULL);
	});
}
