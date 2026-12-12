#if __has_include("sequence/range.hpp")
#include "sequence/range.hpp"
#else
#include "generic/seq-range.hpp"
#endif
#include "generic/dynamic-tree.hpp"
#include "generic/dsu.hpp"
#include "data-structure/segment-tree/range-add-sum.cpp"
#include "data-structure/segment-tree/range-add-min.cpp"
#include "data-structure/offline-connectivity.cpp"
#include "data-structure/disjoint-set.cpp"
#include "data-structure/bitset.cpp"
#include "data-structure/dynamic-order-statistics.cpp"
#include "data-structure/ordered-disjoint-interval-tree.cpp"
#include "data-structure/fhq-treap.cpp"
#include "data-structure/li-chao-tree.cpp"
using I=cp::RangeSumInfo<ll>;
using T=cp::AffineTag<ll>;

int main(){
	constexpr int n=130003,m=250000;
	mt19937 gen(991516);
	vector<ll> a(n);
	vector<I> leaf;
	for(ll &x:a){
		x=1+gen()%n;
		leaf.emplace_back(x);
	}
	vector<array<int,3>> q(m);
	for(auto &[l,r,k]:q){
		l=gen()%n;
		r=gen()%n;
		if(l>r) swap(l,r);
		k=gen()%(r-l+1);
	}
	auto run=[&](string name,auto f){
		auto start=chrono::steady_clock::now();
		ull ans=f();
		double ms=chrono::duration<double,milli>(chrono::steady_clock::now()-start).count();
		cout<<name<<" "<<ms<<" "<<ans<<endl;
	};
	run("TreeQuery",[&](){
		cp::SegTree<ll> t(a);
		ull s=0;
		for(auto [l,r,k]:q) s+=t.query(l,r);
		return s;
	});
	run("TreeSearch",[&](){
		cp::SegTree<ll> t(a);
		ull s=0;
		for(auto [l,r,k]:q) s+=t.find_first(l,r,[&](ll x){return x>=ll(k)*60000;});
		return s;
	});
	run("Lazy",[&](){
		cp::LazySegTree<I,T> t(leaf);
		ull s=0;
		for(auto [l,r,k]:q){
			if(k%2)
				t.apply(l,r,{1,k});
			else
				s+=t.query(l,r).sum;
		}
		return s;
	});
	run("SegSum",[&](){
		AddSum_segt<ll> t;
		t.set(0,n-1,[&](int i){return a[i];});
		ull s=0;
		for(auto [l,r,k]:q){
			if(k%2)
				t.add(l,r,k);
			else
				s+=t.ask(l,r);
		}
		return s;
	});
	run("SegMin",[&](){
		MinAdd_segt<ll> t;
		t.set(0,n-1,LLONG_MAX,[&](int i){return a[i];});
		ull s=0;
		for(auto [l,r,k]:q){
			if(k%2)
				t.add(l,r,k);
			else
				s+=t.ask(l,r);
		}
		return s;
	});
	run("RangeFW",[&](){
		cp::RangeFenwick<ll> t(a);
		ull s=0;
		for(auto [l,r,k]:q){
			if(k%2)
				t.add(l,r,k);
			else
				s+=t.query(l,r);
		}
		return s;
	});
	run("FWFind",[&](){
		cp::Fenwick<ll> t(a);
		ull s=0;
		for(auto [l,r,k]:q) s+=t.find_first(l,r,[&](ll x){return x>=ll(k)*60000;});
		return s;
	});
	run("Wav",[&](){
		cp::seq::WaveletMatrix<ll> t(a);
		ull s=0;
		for(auto [l,r,k]:q) s+=t.kth(l,r,k);
		return s;
	});
	run("Pers",[&](){
		cp::seq::PersistentRanges<ll> t(a);
		ull s=0;
		for(auto [l,r,k]:q) s+=t.kth(l,r,k)+t.distinct(l,r);
		return s;
	});
	run("Mo",[&](){
		vector<pair<int,int>> v;
		for(auto [l,r,k]:q) v.emplace_back(l,r);
		vector<ll> out(m);
		ll cur=0;
		cp::seq::mo(a,v,[&](int,ll x){cur+=x;},[&](int,ll x){cur-=x;},[&](int i){out[i]=cur;});
		return accumulate(out.begin(),out.end(),0ULL);
	});
	run("DSU",[&](){
		DSU d;
		d.setN(n);
		ull s=0;
		for(auto [l,r,k]:q) s+=d.merge(l+1,r+1);
		for(auto [l,r,k]:q) s+=d.find(l+1)+d.find(r+1);
		return s;
	});
	run("Offline",[&](){
		cp::OfflineDynamicConnectivity t(n);
		for(int i=0;i<m;++i){
			auto [l,r,k]=q[i];
			if(i>=20000) t.remove(q[i-20000][0],q[i-20000][1]);
			t.add(l,r);
			t.query(k,r);
		}
		auto b=t.solve();
		return count(b.begin(),b.end(),true);
	});
	run("Order",[&](){
		OrderStatistics t;
		ull s=0;
		for(int i=0;i<m;++i){
			auto [l,r,k]=q[i];
			if(i>=20000) t.erase(q[i-20000][0]);
			t.insert(l);
			s+=t.dist_to_median();
		}
		return s;
	});
	run("Bitset",[&](){
		Bitset b(n);
		b.set(0);
		for(int i=0;i<20000;++i) b.or_shift_left(q[i][0]%2048);
		return b.count();
	});
	run("FhqSet",[&](){
		FHQ<int> h;
		h.seed(1234);
		h.setN(n);
		int rt=0;
		for(int i=1;i<=n;++i){
			h.key[i]=a[i-1];
			rt=h.merge_it(rt,i);
		}
		ull s=0;
		for(int i=0;i<10000;++i){
			int l,r;
			h.split_by_key(rt,q[i][1],l,r);
			s+=h.siz[l];
			rt=h.merge(l,r);
		}
		return s;
	});
	run("FhqSorted",[&](){
		FHQ<int> h;
		h.seed(1234);
		h.setN(n);
		int rt=0;
		for(int i=1;i<=n;++i){
			h.key[i]=i;
			rt=h.merge_it(rt,i);
		}
		ull s=0;
		for(int i=0;i<10000;++i){
			int l,r;
			h.split_by_key(rt,q[i][1],l,r);
			s+=h.siz[l];
			rt=h.merge(l,r);
		}
		return s;
	});
	run("ODT",[&](){
		ODT<int> h;
		h.add(1,n,0);
		ull s=0;
		for(auto [l,r,k]:q) s+=h.assign(l+1,r+1,k).size();
		return s;
	});
	run("LiChao",[&](){
		lichao<> t;
		t.setRange(0,n-1,LLONG_MAX);
		ll s=0;
		t.add({0,2000000000000LL});
		for(auto [l,r,k]:q){
			t.add({k-40000,l},l,r);
			s+=t.ask(k);
		}
		return s;
	});
	run("LCT",[&](){
		cp::LinkCutTree<I,T> t(leaf);
		for(int i=1;i<n;++i) t.link(i-1,i);
		ull s=0;
		for(int i=0;i<m/4;++i){
			auto [l,r,k]=q[i];
			s+=t.query_path(l,r).sum;
		}
		return s;
	});
	auto dyn=[&](auto &t){
		ull s=0;
		for(int i=0;i<m/4;++i){
			auto [l,r,k]=q[i];
			if(k%2)
				t.reverse(l,r);
			else
				s+=t.query(l,r).sum;
		}
		return s;
	};
	run("Splay",[&](){
		cp::Splay<I,T> t(leaf);
		return dyn(t);
	});
	run("Treap",[&](){
		cp::FHQTreap<I,T> t(leaf);
		return dyn(t);
	});
}
