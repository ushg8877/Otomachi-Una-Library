// 接在比赛底稿和 data-structure/adj-list.cpp 后，替换底稿的 main。
template<int Base,bool Ordered,int Offset>
void check_lists(){
	mt19937 rnd(1259);
	for(int n=0;n<=100;++n){
		int m=n*n/2;
		AdjList<int,Base,Ordered> a(n,m);
		vector<vector<int>> ref(n);
		for(int r=0;r<2;++r){
			a.clear();
			for(auto &v:ref) v.clear();
			for(int j=0;j<m;++j){
				int i=rnd()%n;
				if(j&1)
					a[i+Base].push_back(j);
				else
					a[i+Base].emplace_back(0)=j;
				ref[i].push_back(j);
			}
		}
		if(n){
			bool caught=false;
			try{
				a[Base].push_back(0);
			} catch(const length_error &){
				caught=true;
			}
			assert(caught);
		}
		if constexpr(!Ordered)
			for(auto &v:ref) reverse(v.begin(),v.end());
		auto verify=[&](auto &b){
			assert(b.size()==n&&b.total()==m);
			const auto &c=b;
			for(int i=0;i<n;++i){
				auto &v=ref[i];
				assert(v.empty()==c[i+Base].empty());
				for(int &x:b[i+Base]) x+=3;
				for(int &x:v) x+=3;
				int k=0;
				for(auto &x:c[i+Base]){
					static_assert(is_same_v<decltype(x),const int &>);
					assert(k<int(v.size())&&x==v[k]);
					++k;
				}
				assert(k==int(v.size()));
			}
		};
		verify(a);
		auto b=move(a).template pack<Offset>();
		verify(b);
		const auto &c=b;
		for(int i=0;i<n;++i){
			auto v=b[i+Base];
			auto r=c[i+Base];
			auto &w=ref[i];
			static_assert(is_same_v<decltype(r[Offset]),const int &>);
			assert(v.size()==int(w.size())&&r.empty()==w.empty());
			assert(v.end()-v.begin()==v.size()&&v.data()==v.begin());
			if(r.empty()) continue;
			assert(r.front()==w.front()&&r.back()==w.back());
			for(int j=0;j<v.size();++j){
				assert(r[j+Offset]==w[j]);
				v[j+Offset]=w[j]=-w[j];
			}
			sort(v.begin(),v.end());
			sort(w.begin(),w.end());
			assert(equal(r.begin(),r.end(),w.begin()));
		}
	}
}

struct Item{
	inline static int live=0;
	int x;
	explicit Item(int v):x(v){++live;}
	Item(Item &&v):x(v.x){++live;}
	Item &operator=(Item &&)=default;
	~Item(){--live;}
};

int main(){
	check_lists<0,false,1>();
	check_lists<0,true,0>();
	check_lists<1,false,0>();
	check_lists<1,true,1>();
	AdjList<bool> a(1,1);
	a[1].push_back(false);
	for(bool &x:a[1]) x=true;
	assert(*a[1].begin());
	auto flags=move(a).pack();
	bool &flag=flags[1][0];
	flag=false;
	assert(!flags[1].front());
	AdjList<pair<int,int>> b(2,2);
	b[2].push_back({1,2});
	b[1].emplace_back(3,4);
	auto c=move(b).pack();
	for(auto &[x,y]:c[1]) assert(x==3&&y==4);
	AdjList<unique_ptr<int>> d(2,2);
	d[2].push_back(make_unique<int>(3));
	d[1].push_back(make_unique<int>(4));
	auto e=move(d).pack();
	for(auto &x:e[1]) assert(*x==4);
	{
		AdjList<Item> z(2,10);
		z[1].emplace_back(3);
		assert(Item::live==1);
		z.clear();
		assert(Item::live==0);
		z[2].emplace_back(4);
		z[1].emplace_back(5);
		auto v=move(z).pack<1>();
		assert(v[1][1].x==5&&v[2][1].x==4&&Item::live==2);
	}
	assert(Item::live==0);
}
