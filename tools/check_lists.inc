// 拼在比赛底稿和 data-structure/static-lists.cpp 后面，替换原 main。
namespace check_lists{
template<class Error,class F>
void fails(F f){
	try{
		f();
		assert(false);
	} catch(const Error &){}
}

template<int B,int J>
void test(){
	mt19937 rng(917);
	for(int n=0;n<=80;++n){
		int m=n&&n%5?rng()%1500:0;
		vector<vector<int>> ref(n);
		vector<int> len(n),ids(m);
		for(int &i:ids){
			i=rng()%n;
			++len[i];
		}
		StaticLists<int,B,J> a(n,m+7),b(len);
		for(int i:ids){
			int x=rng()%1000;
			ref[i].push_back(x);
			a[i+B].push_back(x);
			b[i+B].emplace_back(x);
		}
		a.build();
		b.build();
		for(auto p:{&a, &b}){
			p->build();
			assert(p->size()==n&&p->total()==m);
			for(int i=0;i<n;++i){
				auto row=(*p)[i+B];
				auto r=as_const(*p)[i+B];
				static_assert(is_same_v<decltype(r.begin()),const int *>);
				static_assert(is_same_v<decltype(row.begin()),int *>);
				assert(r.size()==len[i]&&r.empty()==ref[i].empty());
				assert(equal(r.begin(),r.end(),ref[i].begin()));
				if(i) assert(r.begin()==(*p)[i+B-1].end());
				for(auto &x:row) ++x;
				for(int j=0;j<len[i];++j) assert(r[j+J]==ref[i][j]+1);
				sort(row.begin(),row.end());
				assert(is_sorted(r.begin(),r.end()));
				if(len[i]) assert(r.front()==r[J]&&r.back()==r[J+len[i]-1]);
			}
		}
	}
}

// 非默认构造，禁用赋值。测试建表过程中复制抛异常时的析构与重试。
struct Item{
	static inline int live=0;
	static inline bool fail=false;
	int x;
	explicit Item(int x):x(x){++live;}
	Item(const Item &b):x(b.x){
		if(fail&&x==3) throw runtime_error("copy");
		++live;
	}
	Item &operator=(const Item &)=delete;
	~Item(){--live;}
};

void special(){
	StaticLists<Item> a(2,5);
	for(int i=1;i<=5;++i) a[1+i%2].emplace_back(i);
	fails<length_error>([&]{a[2].emplace_back(6);});
	Item::fail=true;
	fails<runtime_error>([&]{a.build();});
	assert(Item::live==5);
	Item::fail=false;
	a.build();
	assert(Item::live==5&&a[2][1].x==3&&a[1][1].x==4);
	fails<logic_error>([&]{a[1].emplace_back(0);});
	StaticLists<Item> b(vector<int>{1,0,2});
	b[3].emplace_back(9);
	fails<length_error>([&]{b[2].emplace_back(1);});
	fails<length_error>([&]{b.build();});
	auto c=move(a);
	assert(c[2].back().x==5);
	StaticLists<unique_ptr<int>> d(2,3);
	d[2].push_back(make_unique<int>(1));
	d.build();
	assert(*d[2][0]==1);
	StaticLists<bool> e(1,1);
	e[1].push_back(false);
	e.build();
	for(bool &x:e[1]) x=true;
	assert(e[1][0]);
}
} // 命名空间 check_lists

int main(){
	using namespace check_lists;
	test<0,0>();
	test<0,1>();
	test<1,0>();
	test<1,1>();
	special();
	assert(Item::live==0);
}
