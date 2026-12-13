// 拼在比赛底稿、adj-list.cpp 和 static-lists.cpp 后，替换原 main。
// 组数和元素总数各一百万，所有输入都在计时前生成。数组容量以字节计，不含分配器开销。
namespace bench_adj{
constexpr int n=1000000,m=1000000;
using Clock=chrono::steady_clock;
vector<int> group(m);
vector<pair<int,int>> query(m);

vector<int> degrees(){
	vector<int> cnt(n);
	for(int u:group) ++cnt[u];
	return cnt;
}

template<class A>
void fill_rows(A &a){
	for(int i=0;i<m;++i) a[group[i]].push_back(i);
}

struct Result{
	vector<double> build,scan,total,random;
	size_t bytes=0;

	template<bool Indexed=true,class A>
	void measure(A &a,Clock::time_point start,bool warm){
		auto ready=Clock::now();
		ll sum=0;
		for(int r=0;r<8;++r)
			for(int i=0;i<n;++i)
				for(auto &x:a[i]) sum+=x;
		auto end=Clock::now();
		if(sum!=4LL*m*(m-1)) throw logic_error("scan");
		if(!warm){
			build.push_back(chrono::duration<double,milli>(ready-start).count());
			scan.push_back(chrono::duration<double,milli>(end-ready).count()/8);
			total.push_back(chrono::duration<double,milli>(end-start).count());
		}
		if constexpr(Indexed){
			sum=0;
			auto t=Clock::now();
			for(auto [i,j]:query) sum+=a[i][j];
			auto done=Clock::now();
			if(sum!=1LL*m*(m-1)/2) throw logic_error("index");
			if(!warm) random.push_back(chrono::duration<double,milli>(done-t).count());
		}
	}

	void print(const char *name){
		cout<<left<<setw(17)<<name<<right;
		for(auto v:{build,scan,total,random}){
			sort(v.begin(),v.end());
			if(v.empty())
				cout<<setw(11)<<'-';
			else
				cout<<setw(11)<<fixed<<setprecision(3)<<v[3];
		}
		cout<<setw(13)<<bytes<<'\n';
	}
};

void run(){
	mt19937_64 rng(20261213);
	vector<int> pos(n);
	for(int p=0;p<m;++p){
		int u=group[p]=rng()%n;
		query[p]={u,pos[u]++};
	}
	shuffle(query.begin(),query.end(),rng);

	const char *names[]={"vector","vector+reserve","AdjList","AdjList+pack","StaticLists","StaticLists+deg"};
	Result rows[6];
	for(int r=0;r<=7;++r)
		for(int t=0;t<6;++t){
			int id=(r+(r%2?t:5-t))%6;
			auto &res=rows[id];
			bool warm=!r;
			auto start=Clock::now();
			if(id<2){
				vector<vector<int>> a(n);
				if(id==1){
					auto cnt=degrees();
					for(int i=0;i<n;++i) a[i].reserve(cnt[i]);
				}
				fill_rows(a);
				res.measure(a,start,warm);
				res.bytes=a.capacity()*sizeof(vector<int>);
				for(auto &v:a) res.bytes+=v.capacity()*sizeof(int);
			} else if(id<4){
				AdjList<int,0> a(n,m);
				fill_rows(a);
				if(id==2)
					res.measure<false>(a,start,warm);
				else{
					auto b=move(a).pack();
					res.measure(b,start,warm);
				}
				res.bytes=sizeof(int)*(n+1+(4-id)*m);
			} else{
				StaticLists<int,0> a=id==4?StaticLists<int,0>(n,m):StaticLists<int,0>(degrees());
				fill_rows(a);
				a.build();
				res.measure(a,start,warm);
				res.bytes=sizeof(int)*(n+1+m);
			}
		}
	cout<<"n="<<n<<" m="<<m<<" repeats=7 seed=20261213\n";
	cout<<"test                build_ms   scan_ms   build+8x   random_ms    bytes\n";
	for(int i=0;i<6;++i) rows[i].print(names[i]);
}
} // 命名空间 bench_adj

int main(){bench_adj::run();}
