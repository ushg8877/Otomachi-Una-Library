#ifndef OTOMACHI_GEN_BASIC_HPP
#define OTOMACHI_GEN_BASIC_HPP

// 只用随机数、抽样和洗牌时包含本文件。完整生成器见 gen.cpp。
using ll=long long;
using ull=unsigned long long;

struct Random{
	std::mt19937_64 rng;

	Random(ull seed=std::chrono::steady_clock::now().time_since_epoch().count()){set(seed);}

	void set(ull seed){rng.seed(seed);}

	// 生成完整 64 位随机数，或在闭区间 [l,r] 中均匀取整数。
	ull operator()(){return rng();}

	ll operator()(ll l,ll r){
		assert(l<=r);
		return std::uniform_int_distribution<ll>(l,r)(rng);
	}

	double real(double l=0,double r=1){
		assert(std::isfinite(l)&&std::isfinite(r)&&l<r&&std::isfinite(r-l));
		double x=std::uniform_real_distribution<double>(l,r)(rng);
		return std::min(x,std::nextafter(r,l));
	}

	template<typename T>
	void shuffle(T &a){
		std::shuffle(a.begin(),a.end(),rng);
	}

	// 从非空容器随机取一个值，也支持临时容器。
	template<class Range>
	auto choice(const Range &a){
		assert(!a.empty());
		return typename Range::value_type(a[(*this)(0,(ll)a.size()-1)]);
	}

	// 只对每个位置调用一次 make(i)。回调下标从 base 开始，返回长度为 n 的紧凑数组。
	template<class Make>
	auto array(int n,Make &&make,int base=0){
		assert(n>=0&&(base==0||base==1));
		using T=std::decay_t<decltype(make(0))>;
		std::vector<T> a;
		a.reserve(n);
		for(int i=0;i<n;++i) a.emplace_back(make(i+base));
		return a;
	}

	// 等概率无放回抽取有序样本，期望时间和空间均为 O(n)。
	std::vector<ull> sample(int n,ull m){
		assert(n>=0&&(ull)n<=m);
		std::vector<ull> a;
		a.reserve(n);
		auto draw=[&](auto mark){
			for(int k=0;k<n;++k){
				ull i=m-n+k;
				ull x=std::uniform_int_distribution<ull>(0,i)(rng);
				if(!mark(x)){
					mark(i);
					x=i;
				}
				a.push_back(x);
			}
		};
		ull words=m/64+(m%64!=0);
		if(words<=(ull)n){
			std::vector<ull> used(words);
			draw([&](ull x){
				ull &v=used[x>>6],bit=1ULL<<(x&63);
				bool fresh=!(v&bit);
				v|=bit;
				return fresh;
			});
		} else{
			// 稀疏抽样的键都小于 m，用 m 标记空槽。线性探测省去逐节点分配。
			size_t cap=1;
			while(cap<2ULL*n) cap*=2;
			std::vector<ull> used(cap,m);
			draw([&](ull x){
				size_t i=((x^(x>>32))*0x9e3779b97f4a7c15ULL)&(cap-1);
				while(used[i]!=m){
					if(used[i]==x) return false;
					i=(i+1)&(cap-1);
				}
				used[i]=x;
				return true;
			});
		}
		shuffle(a);
		return a;
	}

	// 区间中至多有 2^64-1 个整数。
	std::vector<ll> sample(int n,ll l,ll r){
		assert(l<=r);
		__int128 m=(__int128)r-l+1;
		assert(m<=ULLONG_MAX);
		auto a=sample(n,(ull)m);
		std::vector<ll> b;
		b.reserve(n);
		for(ull x:a) b.push_back((ll)((__int128)l+x));
		return b;
	}
};

inline Random rnd;

#endif
