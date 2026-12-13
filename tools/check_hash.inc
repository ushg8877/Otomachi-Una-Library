// 接在比赛底稿和 hash-map.cpp 后，保留断言运行。
#ifdef NDEBUG
#error "检查哈希表时请保留断言"
#endif

struct ConstantHash{
	size_t operator()(ll) const{return 0;}
};

struct ExplicitKey{
	int x;
	explicit ExplicitKey(int x):x(x){}
	bool operator==(ExplicitKey k) const{return x==k.x;}
	struct Hash{
		size_t operator()(const ExplicitKey &k) const{return k.x;}
	};
};

template<class Map>
void check_map(const Map &a,const unordered_map<ll,int> &b){
	assert(a.size()==b.size()&&a.empty()==b.empty());
	auto rest=b;
	for(const auto &[k,v]:a){
		assert(rest.at(k)==v&&a.at(k)==v);
		rest.erase(k);
	}
	assert(rest.empty());
	rest=b;
	for(size_t i=0;i<a.bucket_count();++i){
		size_t cnt=0;
		for(auto it=a.cbegin(i);it!=a.cend(i);++it){
			assert(a.bucket(it->first)==i&&rest.at(it->first)==it->second);
			rest.erase(it->first);
			++cnt;
		}
		assert(cnt==a.bucket_size(i));
	}
	assert(rest.empty());
}

// 使用相同操作比较结果，不要求两张表的遍历顺序一致。
template<class Map>
void replay(int n,int steps){
	mt19937_64 rng(912547);
	vector<ll> keys{0,1,-1,LLONG_MIN,LLONG_MAX};
	while((int)keys.size()<n) keys.push_back((ll)rng());
	Map a;
	unordered_map<ll,int> b;
	check_map(a,b);
	a.max_load_factor(0.75f);
	for(int t=1;t<=steps;++t){
		ll k=keys[rng()%n];
		int x=int(rng()%1000);
		auto check=[&](auto r,auto s){
			assert(r.second==s.second&&*r.first==*s.first);
		};
		switch(rng()%9){
		case 0:
			a[k]+=x;
			b[k]+=x;
			break;
		case 1:check(a.insert({k,x}),b.insert({k,x}));break;
		case 2:check(a.emplace(k,x),b.emplace(k,x));break;
		case 3:check(a.try_emplace(k,x),b.try_emplace(k,x));break;
		case 4:check(a.insert_or_assign(k,x),b.insert_or_assign(k,x));break;
		case 5:assert(a.erase(k)==b.erase(k));break;
		case 6:
			if(auto it=a.find(k);it!=a.end()){
				auto after=next(it);
				assert(a.erase(it)==after);
				assert(b.erase(k));
			} else
				assert(!b.count(k));
			break;
		default:{
			auto [l,r]=as_const(a).equal_range(k);
			assert(a.count(k)==b.count(k)&&a.contains(k)==bool(b.count(k)));
			assert(l==a.find(k)&&r==(b.count(k)?next(l):a.end()));
		}
		}
		if(t%503==0){
			for(auto &o:a) ++o.second;
			for(auto &[key,v]:b) ++v;
			check_map(a,b);
		}
		if(t%2039==0) a.rehash(rng()%n);
		if(t%7213==0) a.reserve(2*n);
		if(t%12973==0) a.clear(),b.clear();
	}
	for(auto it=a.begin();it!=a.end();){
		if(it->second&1){
			b.erase(it->first);
			it=a.erase(it);
		} else
			++it;
	}
	check_map(a,b);
	a.erase(a.cbegin(),a.cend());
	assert(a.empty()&&a.begin()==a.end());
}

void check_refs(){
	using Map=umap<int,int>;
	static_assert(is_same_v<decltype(*declval<Map &>().begin()),pair<const int,int> &>);
	static_assert(is_same_v<decltype(*declval<const Map &>().begin()),const pair<const int,int> &>);
	Map a{{1,2},{2,3}},b;
	int *p=&a.at(1);
	for(int i=3;i<100000;++i) a[i]=i;
	for(int i=2;i<100000;++i) a.erase(i);
	a.rehash(0);
	a.reserve(200000);
	assert(p==&a.at(1)&&*p==2);
	auto it=a.begin();
	a.swap(b);
	assert(it==b.find(1)&&p==&it->second&&a.empty());
	++it;
	assert(it==b.end());
	a=b;
	a.insert({{2,3},{3,4}});
	a.emplace_hint(a.end(),4,5);
	a.try_emplace(a.end(),4,0);
	a.insert_or_assign(a.end(),5,6);
	a.insert(a.end(),{6,7});
	Map c(a.begin(),a.end()),d(c),e(move(c));
	assert(d==e&&e==a&&b!=a&&a.size()==6&&a.at(4)==5);
	d=move(e);
	assert(d==a);
	try{
		a.at(0);
		assert(false);
	} catch(const out_of_range &){}
}

// 检查失败插入仍保有节点，合并只转移不存在的键。
void check_nodes(){
	umap<string,unique_ptr<int>> a,b;
	a.try_emplace("a",make_unique<int>(42));
	auto v=make_unique<int>(7);
	a.try_emplace("a",move(v));
	assert(v&&*v==7);
	b.emplace("b",move(v));
	auto node=a.extract(a.cbegin());
	node.key()="b";
	auto r=b.insert(move(node));
	assert(!r.inserted&&*r.position->second==7&&*r.node.mapped()==42);
	r.node.key()="c";
	b.insert(b.end(),move(r.node));
	a["b"]=make_unique<int>(5);
	a.merge(b);
	assert(*a.at("b")==5&&*a.at("c")==42&&b.size()==1&&*b.at("b")==7);
}

struct Tracked{
	static inline int live=0;
	explicit Tracked(int){++live;}
	Tracked(const Tracked &)=delete;
	~Tracked(){--live;}
};

// 让所有键进入同一条探测链，反复填满、删除再复用。覆盖整块和最后一块不满的情况。
template<size_t N>
void check_fixed(){
	FixedUMap<ll,int,N,ConstantHash> a;
	unordered_map<ll,int> b;
	assert(a.max_size()==N);
	a.reserve(N);
	auto buckets=a.bucket_count();
	ll k=LLONG_MIN;
	for(int t=0;t<100;++t){
		while(b.size()<N){
			a[k]=b[k]=t;
			++k;
		}
		for(auto &[key,v]:b) a[key]=++v;
		try{
			a[k]=0;
			assert(false);
		} catch(const length_error &){}
		assert(a.bucket_count()==buckets);
		check_map(a,b);
		for(auto it=a.begin();it!=a.end();){
			if((it->first+t)%3){
				b.erase(it->first);
				it=a.erase(it);
			} else
				++it;
		}
		if(t%7==0) a.clear(),b.clear();
		check_map(a,b);
	}
}

struct StringHash{
	using is_transparent=void;
	size_t operator()(string_view s) const{return hash<string_view>{}(s);}
};

void check_more(){
	umap<string,int,StringHash,equal_to<>> s;
	s["test"]=3;
	string_view key="test";
	assert(s.find(key)->second==3&&s.contains(key)&&s.count(key)==1);
	auto [l,r]=as_const(s).equal_range(key);
	assert(l==s.begin()&&r==s.end());
	auto node=s.extract(key);
	assert(node.mapped()==3&&s.empty());
	s.insert(move(node));
	assert(s.erase(key)==1);
	using Map=umap<int,int>;
	Map::allocator_type alloc;
	Map a({{1,2},{2,4}},alloc);
	Map b(a.cbegin(),a.cend(),0,hash<int>{},alloc);
	assert(a==b);
	assert(erase_if(b,[](const auto &x){return x.first==1;})==1);
	assert(b.at(2)==4);
}

int main(){
	check_more();
	replay<umap<ll,int>>(5000,100000);
	replay<umap<ll,int,ConstantHash>>(257,20000);
	check_fixed<0>();
	check_fixed<64>();
	check_fixed<65>();
	FixedUMap<int,int,1> one{{1,1},{1,2}};
	assert(one.size()==1&&one.count(1));
	umap<ExplicitKey,int,ExplicitKey::Hash> keys;
	auto [it,ok]=keys.emplace(1,2);
	assert(ok&&it->first.x==1&&it->second==2);
	check_refs();
	check_nodes();
	{
		umap<int,Tracked> a;
		for(int i=0;i<4096;++i) a.try_emplace(i,1);
		for(int i=0;i<2048;++i) a.erase(i);
		assert(Tracked::live==2048);
		a.clear();
		assert(!Tracked::live);
		a.try_emplace(1,0);
	}
	assert(!Tracked::live);
	cout<<"OK\n";
}
