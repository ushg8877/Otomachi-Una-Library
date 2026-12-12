#pragma once
#include "modular-arithmetic.cpp"

// 手动粘贴从这里开始，接在 modular-arithmetic.cpp 之后。CRT 和 exCRT 均返回 COE，
// 其中 .r 是最小非负解，.M 是周期；无解时 .empty() 为真。周期须能用 ll 表示。
inline tuple<__int128,__int128,__int128> exgcd(ll a,ll b){return NumberTheory::exgcd(a,b);}

namespace congruence_detail{
template<class Get>
COE merge_all(size_t n,Get get){
	COE ans;
	for(size_t i=0;i<n;++i){
		auto [r,m]=get(i);
		ans+=COE(r,m);
		if(ans.empty()) break;
	}
	return ans;
}
} // 命名空间 congruence_detail

inline COE exCRT(const vector<pair<ll,ll>> &equations){
	return congruence_detail::merge_all(equations.size(),[&](size_t i){return equations[i];});
}

// 每个式子为 {余数,模数}，CRT 要求模数两两互质，exCRT 也支持不互质。
inline COE CRT(const vector<pair<ll,ll>> &equations){return exCRT(equations);}

namespace discrete_log_detail{
inline ll norm(ll a,ll m){
	a%=m;
	return a<0?a+m:a;
}

inline ll mul(ll a,ll b,ll m){
	if(m<=UINT_MAX) return ll(ull(a)*b%m);
	return ll((__int128)a*b%m);
}
} // 命名空间 discrete_log_detail

// 返回满足 a^x=b (mod m) 的最小非负 x，无解返回 -1。约定 a^0=1。
// BSGS 要求 gcd(a,m)=1；exBSGS 适用于所有 m>=1。期望时间及空间 O(sqrt(m))。
inline ll BSGS(ll a,ll b,ll m){
	using namespace discrete_log_detail;
	assert(m>0);
	a=norm(a,m);
	b=norm(b,m);
	if(b==1%m) return 0;
	assert(std::gcd(a,m)==1);
	// 单位的任意次幂都是单位，先排掉无解情形，避免建立大表。
	if(std::gcd(b,m)!=1) return -1;
	ll step=ll(sqrtl(m));
	while((__int128)step*step<m) ++step;
	// 常用模数采用连续开地址表，零是空槽。a 可逆，故表内不含零。
	if(step<=(1<<22)){
		unsigned size=2;
		while(size<2*step) size<<=1;
		vector<pair<ll,int>> table(size);
		int shift=64-__builtin_ctz(size);
		auto locate=[&](ull x) -> pair<ll,int>&{
			unsigned i=(x*0x9e3779b97f4a7c15ULL)>>shift;
			while(table[i].first&&ull(table[i].first)!=x) i=(i+1)&(size-1);
			return table[i];
		};
		ll v=1;
		for(int j=0;j<step;++j){
			if(v==b) return j;
			auto &slot=locate(v);
			if(slot.first) return -1;
			slot={v,j};
			v=mul(v,a,m);
		}
		ll jump=inv(v,m);
		for(ll i=1;i<=step;++i){
			b=mul(b,jump,m);
			const auto &slot=locate(b);
			if(slot.first) return i*step+slot.second;
		}
		return -1;
	}
	unordered_map<ll,ll> small;
	small.reserve(min(step,65536LL));
	ll v=1;
	for(ll j=0;j<step;++j){
		auto inserted=small.emplace(v,j);
		if(v==b) return j;
		if(!inserted.second) return -1;
		v=mul(v,a,m);
	}
	ll shift=inv(v,m);
	for(ll i=1;i<=m/step+1;++i){
		b=mul(b,shift,m);
		auto it=small.find(b);
		if(it!=small.end()){
			__int128 x=(__int128)i*step+it->second;
			return x<=LLONG_MAX?ll(x):-1;
		}
	}
	return -1;
}

inline ll exBSGS(ll a,ll b,ll m){
	using namespace discrete_log_detail;
	assert(m>0);
	a=norm(a,m);
	b=norm(b,m);
	ll coeff=1%m,shift=0;
	for(ll d;(d=std::gcd(a,m))>1;++shift){
		if(b==coeff) return shift;
		if(b%d) return -1;
		b/=d;
		m/=d;
		coeff=mul(coeff,a/d%m,m);
	}
	ll tail=BSGS(a,mul(b,inv(coeff,m),m),m);
	return tail<0?-1:shift+tail;
}

// 两数组写法与成对写法等价。NumberTheory::excrt({2,5},{6,9}) 得到 14 (mod 18)。
inline COE NumberTheory::excrt(const vector<ll> &r,const vector<ll> &m){
	assert(r.size()==m.size());
	return congruence_detail::merge_all(r.size(),[&](size_t i){return pair{r[i],m[i]};});
}

inline COE NumberTheory::crt(const vector<ll> &r,const vector<ll> &m){return excrt(r,m);}

inline COE NumberTheory::excrt(const vector<pair<ll,ll>> &equations){return exCRT(equations);}

inline COE NumberTheory::crt(const vector<pair<ll,ll>> &equations){return CRT(equations);}

inline ll NumberTheory::bsgs(ll a,ll b,ll m){return BSGS(a,b,m);}

inline ll NumberTheory::exbsgs(ll a,ll b,ll m){return exBSGS(a,b,m);}
