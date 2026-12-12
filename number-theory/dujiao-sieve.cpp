#ifndef OTOMACHI_NUMBER_THEORY_DUJIAO_SIEVE_CPP
#define OTOMACHI_NUMBER_THEORY_DUJIAO_SIEVE_CPP

////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/number-theory/dujiao-sieve.cpp
//
////////////////////////////////////////////////////////////////
struct du_jiao{
	vector<int> mu;
	vector<ll> phi;
	unordered_map<ll,ll> mem_mu;
	unordered_map<ll,__int128> mem_phi;

	// 预处理到 B。通常取 B 约为 n^(2/3)，此时
	// 单次前缀查询耗时 O(B+n/sqrt(B))，占用 O(B+n/B) 空间。
	void init_mu(int m){
		assert(m>=1&&m<INT_MAX);
		vector<int> prime;
		vector<bool> vis(m+1,false);
		mu.assign(m+1,0);
		mem_mu.clear();
		mu[1]=1;
		for(int i=2;i<=m;i++){
			if(!vis[i]) prime.push_back(i),mu[i]=-1;
			for(int p:prime){
				ll x=1ll*i*p;
				if(x>m) break;
				vis[x]=true;
				if(i%p==0) break;
				mu[x]=-mu[i];
			}
		}
		for(int i=1;i<=m;i++) mu[i]+=mu[i-1];
	}

	void init_phi(int m){
		assert(m>=1&&m<INT_MAX);
		vector<int> prime;
		phi.assign(m+1,0);
		mem_phi.clear();
		phi[1]=1;
		for(int i=2;i<=m;i++){
			if(!phi[i]) prime.push_back(i),phi[i]=i-1;
			for(int p:prime){
				ll x=1ll*i*p;
				if(x>m) break;
				if(i%p==0){
					phi[x]=phi[i]*p;
					break;
				}
				phi[x]=phi[i]*(p-1);
			}
		}
		for(int i=1;i<=m;i++) phi[i]+=phi[i-1];
	}

private:
	// 两种前缀都满足 S(n)=H(n)-sum_{i=2..n} S(floor(n/i))。
	// 按商分块，递归时复用同一个缓存和 H；用 128 位累加避免中间乘积溢出。
	template<class Value,class Result,class Prefix>
	static Result summatory(ll n,const vector<Value> &table,unordered_map<ll,Result> &cache,const Prefix &prefix){
		assert(n>=0&&!table.empty());
		if(n<(ll)table.size()) return table[n];
		auto it=cache.find(n);
		if(it!=cache.end()) return it->second;
		__int128 ans=prefix(n);
		// i <= sqrt(n) 时逐项算，每个商只除一次；另一半改枚举商。
		ll split=ll(sqrtl(n));
		while(split>n/split) --split;
		while(split+1<=n/(split+1)) ++split;
		auto query=[&](ll q) -> Result{
			return q<(ll)table.size()?table[q]:summatory(q,table,cache,prefix);
		};
		for(ll i=2;i<=split;++i) ans-=query(n/i);
		ll last=n;
		for(ll q=1,upper=n/(split+1);q<=upper;++q){
			ll next=n/(q+1);
			ans-=(__int128)(last-next)*query(q);
			last=next;
		}
		return cache.emplace(n,Result(ans)).first->second;
	}

public:
	ll sum_mu(ll n){
		return summatory(n,mu,mem_mu,[](ll){return 1;});
	}

	__int128 sum_phi(ll n){
		return summatory(n,phi,mem_phi,[](ll x){return (__int128)x*(x+(__int128)1)/2;});
	}
};

// 调用前缀求和前，先执行对应的 init_mu 或 init_phi。

#endif
