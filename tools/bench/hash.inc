// 拼在比赛底稿和 data-structure/hash-map.cpp 后面，替换原 main。
// 参数为键数、计时轮数。各表按相同顺序处理同一批预生成的数据。
// 键数为 300000 或 1000000 时额外测试相同容量的定长表。
namespace hash_bench{
using Clock=chrono::steady_clock;
using ClockPoint=Clock::time_point;
using Std=std::unordered_map<ll,ll>;
using Fast=umap<ll,ll>;
constexpr ull seed=20261213;
constexpr const char *names[]={
    "reserve+fill","fill","hit","miss","increment","scan","modify","erase","grow","mixed"};
constexpr int cases=size(names);

void check(bool ok){
	if(!ok) throw runtime_error("哈希表校验失败");
}

// 异或移位和奇数乘法均可逆。随机键各不相同，未命中集与插入集不交。
ll key_of(ull x,bool random_keys){
	if(!random_keys) return ll(x);
	x+=seed;
	x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL;
	x=(x^(x>>27))*0x94d049bb133111ebULL;
	return ll(x^(x>>31));
}

struct Input{
	vector<ll> key,hit,miss;
	vector<pair<ll,ll>> ops;
	ull answer=0;
	int distinct=0;

	Input(int n,bool random_keys):key(n),miss(n){
		mt19937_64 rng(seed);
		for(int i=0;i<n;++i){
			key[i]=key_of(i,random_keys);
			miss[i]=key_of(i+n,random_keys);
		}
		hit=key;
		shuffle(hit.begin(),hit.end(),rng);
		shuffle(miss.begin(),miss.end(),rng);

		// 关联数组混合操作。均匀随机选键，写入正数或查询，未写过的键读作零。
		vector<ll> value(n);
		ops.reserve(2*n);
		for(int i=1;i<=2*n;++i){
			int j=rng()%n;
			ll v=(rng()&1)?i:0;
			ops.emplace_back(key[j],v);
			if(v){
				distinct+=!value[j];
				value[j]=v;
			} else
				answer+=value[j];
		}
	}
};

struct Samples{
	vector<double> ms[cases];
	size_t buckets=0;

	// 每种表的首轮仅预热。后续每轮记录一次，统计各项耗时的中位数。
	template<class Map,bool Fixed=false>
	void run(const Input &a,bool warmup){
		int n=a.key.size(),id=0;
		auto record=[&](ClockPoint l,ClockPoint r){
			if(!warmup) ms[id].push_back(chrono::duration<double,milli>(r-l).count());
			++id;
		};
		auto time=[&](auto f){
			auto t=Clock::now();
			f();
			record(t,Clock::now());
		};
		auto fill=[&](Map &mp){
			for(int i=0;i<n;++i) mp[a.key[i]]=i+1;
		};
		ull sum=0,expected=ull(n)*(n+1)/2;
		{
			// 起点设在构造前，把定长表预分配节点与桶的开销也算进去。
			auto t0=Clock::now();
			Map mp;
			mp.reserve(n);
			auto t1=Clock::now();
			fill(mp);
			auto t2=Clock::now();
			record(t0,t2);
			record(t1,t2);
			buckets=mp.bucket_count();
			check(mp.size()==size_t(n));
			time([&]{
				for(ll k:a.hit){
					auto it=mp.find(k);
					if(it!=mp.end()) sum+=it->second;
				}
			});
			check(sum==expected);
			time([&]{
				for(ll k:a.miss) sum+=mp.find(k)!=mp.end();
			});
			check(sum==expected);
			time([&]{
				for(ll k:a.hit) ++mp[k];
			});
			sum=0;
			time([&]{
				for(auto &o:mp) sum+=o.second;
			});
			check(sum==expected+n);
			time([&]{
				for(auto &o:mp) ++o.second;
			});
			// 在计时段外单独检查写回，避免把累加校验的开销算进修改。
			sum=0;
			for(auto &o:mp) sum+=o.second;
			check(sum==expected+2*n);
			time([&]{
				for(ll k:a.hit) mp.erase(k);
			});
			check(mp.empty());
		}
		if constexpr(Fixed)
			++id;
		else{
			auto t0=Clock::now();
			Map mp;
			fill(mp);
			record(t0,Clock::now());
			sum=0;
			for(auto &o:mp) sum+=o.second;
			check(mp.size()==size_t(n)&&sum==expected);
		}
		{
			sum=0;
			auto t0=Clock::now();
			Map mp;
			mp.reserve(n);
			for(auto [k,v]:a.ops){
				if(v)
					mp[k]=v;
				else{
					auto it=mp.find(k);
					if(it!=mp.end()) sum+=it->second;
				}
			}
			record(t0,Clock::now());
			check(mp.size()==size_t(a.distinct)&&sum==a.answer);
		}
		check(id==cases);
	}

	double median(int id){
		auto &v=ms[id];
		sort(v.begin(),v.end());
		return (v[v.size()/2]+v[(v.size()-1)/2])/2;
	}
};

template<int N>
void compare(const Input &a,int repeat){
	Samples stl,fast,fix;
	// 成对交替正反顺序。三表时再轮换首位，六轮遍历全部执行顺序。
	constexpr int cnt=N?3:2;
	for(int r=0;r<=repeat;++r)
		for(int i=0;i<cnt;++i){
			int j=N?(r/2+(r&1?cnt-1-i:i))%cnt:(r+i)%2;
			if(!j)
				stl.run<Std>(a,!r);
			else if(j==1)
				fast.run<Fast>(a,!r);
			else if constexpr(N)
				fix.run<FixedUMap<ll,ll,N>,true>(a,!r);
		}
	cout<<" buckets STL="<<stl.buckets<<" umap="<<fast.buckets;
	if constexpr(N) cout<<" fixed="<<fix.buckets;
	cout<<"\ntest             STL_ms    umap_ms   STL/umap";
	if constexpr(N) cout<<"   fixed_ms  STL/fixed";
	cout<<'\n';
	for(int i=0;i<cases;++i){
		double x=stl.median(i);
		cout<<left<<setw(14)<<names[i]<<right<<fixed<<setprecision(3)<<setw(9)<<x;
		auto show=[&](double y){
			cout<<setprecision(3)<<setw(11)<<y;
			if(y>0)
				cout<<setprecision(2)<<setw(10)<<x/y<<'x';
			else
				cout<<setw(11)<<'-';
		};
		show(fast.median(i));
		if(!fix.ms[i].empty()) show(fix.median(i));
		cout<<'\n';
	}
}
} // 命名空间 hash_bench

int main(int argc,char **argv){
	using namespace hash_bench;
	int n=argc>=2?stoi(argv[1]):300000,repeat=argc>=3?stoi(argv[2]):5;
	if(n<=0||n>INT_MAX/2||repeat<=0||repeat==INT_MAX) return 1;
	cout<<"n="<<n<<" repeats="<<repeat<<" seed="<<seed<<" mixed_ops="<<2*n<<'\n';
	for(bool random_keys:{true,false}){
		Input a(n,random_keys);
		cout<<(random_keys?"random":"sequential");
		if(n==300000)
			compare<300000>(a,repeat);
		else if(n==1000000)
			compare<1000000>(a,repeat);
		else
			compare<0>(a,repeat);
	}
}
