// 已内嵌 gen/gen.h
#include<bits/stdc++.h>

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

#ifndef OTOMACHI_GEN_GEN_H
#define OTOMACHI_GEN_GEN_H

// 随机数和数据生成函数。独立运行的示例见 gen.cpp。
// 点号和排列值默认从 1 开始，最后传 base=0 可改为从 0 开始，结果向量都不补空位。
// 例如 gen_tree(n,0)、gen_graph(n,m,true,0)、gen_dag(n,m,false,0)。

inline std::vector<int> gen_permutation(int n,int base=1){
	assert(n>=0&&n<INT_MAX&&(base==0||base==1));
	std::vector<int> a(n);
	std::iota(a.begin(),a.end(),base);
	rnd.shuffle(a);
	return a;
}

// gen_perm(左端点,右端点) 保留原有闭区间语义。长度为 n 的零起点排列写 gen_perm<0>(n)。
template<int Base=1>
inline std::vector<int> gen_perm(int n){
	static_assert(Base==0||Base==1);
	return gen_permutation(n,Base);
}

inline std::vector<int> gen_perm(int l,int r){
	ll n=(ll)r-l+1;
	assert(1<=n&&n<=INT_MAX);
	std::vector<int> a((int)n);
	for(int i=0;i<n;i++) a[i]=(ll)l+i;
	rnd.shuffle(a);
	return a;
}

inline std::vector<ll> gen_array(int n,ll l,ll r){
	assert(n>=0&&l<=r);
	return rnd.array(n,[&](int){return rnd(l,r);});
}

inline std::vector<ll> gen_increasing(int n,ll l,ll r){
	auto a=rnd.sample(n,l,r);
	std::sort(a.begin(),a.end());
	return a;
}

inline std::vector<ll> gen_nondecreasing(int n,ll l,ll r){
	auto a=gen_array(n,l,r);
	std::sort(a.begin(),a.end());
	return a;
}

// 用隔板法均匀抽样，要求 lo>=0 且 m>=n*lo，时间 O(n log n)。
inline std::vector<ll> gen_sum(int n,ll m,ll lo=0){
	assert(n>=0&&lo>=0&&(__int128)n*lo<=m);
	if(!n){
		assert(!m);
		return {};
	}
	if(n==1) return {m};
	ull s=(ull)((__int128)m-(__int128)n*lo);
	auto cut=rnd.sample(n-1,s+n-1);
	std::sort(cut.begin(),cut.end());
	std::vector<ll> a(n);
	ull last=0;
	cut.push_back(s+n-1);
	for(int i=0;i<n;i++){
		a[i]=lo+(ll)(cut[i]-last);
		last=cut[i]+1;
	}
	return a;
}

// 逐步选择可行值，最后打乱，时间 O(n)。
inline std::vector<ll> gen_sum(int n,ll m,ll l,ll r){
	assert(n>=0&&l<=r&&(__int128)n*l<=m&&m<=(__int128)n*r);
	std::vector<ll> a(n);
	__int128 s=m;
	for(int i=0;i<n;i++){
		ll lo=std::max((__int128)l,s-(__int128)(n-i-1)*r);
		ll hi=std::min((__int128)r,s-(__int128)(n-i-1)*l);
		a[i]=rnd(lo,hi);
		s-=a[i];
	}
	rnd.shuffle(a);
	return a;
}

inline std::string gen_string(int n,const std::string &s="abcdefghijklmnopqrstuvwxyz"){
	assert(n>=0&&(!n||!s.empty()));
	std::string a(n,' ');
	for(char &c:a) c=s[rnd(0,(ll)s.size()-1)];
	return a;
}

inline std::string gen_brackets(int n){
	assert(n>=0&&n<=INT_MAX/2);
	std::string s(n,'(');
	s+=std::string(n,')');
	rnd.shuffle(s);
	int sum=0,mn=0,p=0;
	for(int i=0;i<2*n;i++){
		sum+=s[i]=='('?1:-1;
		if(sum<mn){
			mn=sum;
			p=i+1;
		}
	}
	std::rotate(s.begin(),s.begin()+p,s.end());
	return s;
}

inline std::vector<std::pair<ll,ll>> gen_intervals(int n,ll l,ll r){
	assert(n>=0&&l<=r);
	std::vector<std::pair<ll,ll>> a(n);
	for(auto &[x,y]:a){
		x=rnd(l,r);
		y=rnd(l,r);
		if(x>y) std::swap(x,y);
	}
	return a;
}

// 随机重排点号 [base,base+n) 和边的顺序，无向边还会随机交换端点。
inline std::vector<std::pair<int,int>> gen_relabel(
    std::vector<std::pair<int,int>> e,int n,bool directed=false,int base=1){
	assert(n>=0&&n<INT_MAX&&(base==0||base==1));
	std::vector<int> p(n+base);
	std::iota(p.begin(),p.end(),0);
	std::shuffle(p.begin()+base,p.end(),rnd.rng);
	for(auto &[u,v]:e){
		assert(base<=std::min(u,v)&&std::max(u,v)<n+base);
		u=p[u];
		v=p[v];
		if(!directed&&rnd(0,1)) std::swap(u,v);
	}
	rnd.shuffle(e);
	return e;
}

// 均匀生成 Prüfer 序列，再用 O(n) 时间解码。
inline std::vector<std::pair<int,int>> gen_tree(int n,int base=1){
	assert(1<=n&&n<INT_MAX&&(base==0||base==1));
	std::vector<std::pair<int,int>> e;
	e.reserve(n-1);
	if(n==1) return e;
	std::vector<int> a(n-2),deg(n+base,1);
	for(int &x:a){
		x=rnd(base,n+base-1);
		deg[x]++;
	}
	int p=base;
	while(deg[p]!=1) p++;
	int u=p;
	for(int v:a){
		e.push_back({u,v});
		deg[u]=0;
		if(--deg[v]==1&&v<p)
			u=v;
		else{
			do{
				++p;
			} while(deg[p]!=1);
			u=p;
		}
	}
	// 每次删去编号最小的叶子，最大编号点必在最后一条边上。
	e.push_back({u,n+base-1});
	for(auto &[x,y]:e)
		if(rnd(0,1)) std::swap(x,y);
	rnd.shuffle(e);
	return e;
}

// 用外部策略选择父亲，要求 base <= parent(v) < v。可选保留递增编号。
template<class Parent>
std::vector<std::pair<int,int>> gen_parent_tree(int n,Parent &&parent,bool relabel=true,int base=1){
	assert(1<=n&&n<INT_MAX&&(base==0||base==1));
	std::vector<std::pair<int,int>> edges;
	edges.reserve(n-1);
	for(int v=base+1;v<n+base;++v){
		int u=parent(v);
		assert(base<=u&&u<v);
		edges.emplace_back(u,v);
	}
	if(relabel) return gen_relabel(std::move(edges),n,false,base);
	return edges;
}

inline std::vector<std::pair<int,int>> gen_chain(int n,int base=1){
	return gen_parent_tree(n,[](int i){return i-1;},true,base);
}

inline std::vector<std::pair<int,int>> gen_star(int n,int base=1){
	return gen_parent_tree(n,[base](int){return base;},true,base);
}

// 生成毛毛虫树，未指定主链长度时均匀选取。
inline std::vector<std::pair<int,int>> gen_caterpillar(int n,int spine=0,int base=1){
	assert(base==0||base==1);
	assert(1<=n&&n<INT_MAX&&0<=spine&&spine<=n);
	if(!spine) spine=(int)rnd(1,n);
	std::vector<std::pair<int,int>> e;
	e.reserve(n-1);
	for(int v=base+1;v<spine+base;v++) e.push_back({v-1,v});
	for(int v=spine+base;v<n+base;v++) e.push_back({(int)rnd(base,spine+base-1),v});
	return gen_relabel(std::move(e),n,false,base);
}

inline std::vector<std::pair<int,int>> gen_binary_tree(int n,int base=1){
	assert(1<=n&&n<INT_MAX&&(base==0||base==1));
	std::vector<int> deg(n+base),a{base};
	std::vector<std::pair<int,int>> e;
	e.reserve(n-1);
	for(int u=base+1;u<n+base;u++){
		int i=rnd(0,(int)a.size()-1),p=a[i];
		e.push_back({p,u});
		if(++deg[p]==2){
			a[i]=a.back();
			a.pop_back();
		}
		a.push_back(u);
	}
	std::vector<int> p(n+base);
	std::iota(p.begin(),p.end(),0);
	std::shuffle(p.begin()+base+1,p.end(),rnd.rng);
	for(auto &[u,v]:e){
		u=p[u];
		v=p[v];
	}
	rnd.shuffle(e);
	return e;
}

inline std::vector<std::pair<int,int>> gen_forest(int n,int m,int base=1){
	assert(n>=1&&0<=m&&m<n);
	auto e=gen_tree(n,base);
	e.resize(m);
	return e;
}

// 按较大端点给无序点对编号。边的序号 x 始终从 0 开始，base 仅控制点号。
inline ull gen_edge_id(int u,int v,int base=1){
	assert((base==0||base==1)&&u>=base&&v>=base&&u!=v);
	if(u>v) std::swap(u,v);
	return (ull)(v-base)*(v-base-1)/2+u-base;
}

inline std::pair<int,int> gen_edge(ull x,int base=1){
	assert((base==0||base==1)&&x<(ull)INT_MAX*(INT_MAX-1)/2);
	ll v=std::sqrt(2.L*x)+2;
	while((ull)(v-1)*(v-2)/2>x) v--;
	while((ull)v*(v-1)/2<=x) v++;
	return {(int)(x-(ull)(v-1)*(v-2)/2)+base,int(v-1)+base};
}

// 先生成树再从补图中抽边，连通图的分布不均匀。
// 期望时间 O(n log n+m log m)，稠密图也无需反复试边。
inline std::vector<std::pair<int,int>> gen_graph(int n,int m,bool connected=true,int base=1){
	assert(base==0||base==1);
	assert(n>=1&&m>=0&&(ull)m<=(ull)n*(n-1)/2);
	assert(!connected||m>=n-1);
	std::vector<std::pair<int,int>> e;
	if(connected){
		e=gen_tree(n,base);
		if(m==n-1){
			rnd.shuffle(e);
			return e;
		}
	}
	std::vector<ull> ban;
	ban.reserve(e.size());
	for(auto [u,v]:e) ban.push_back(gen_edge_id(u,v,base));
	std::sort(ban.begin(),ban.end());
	auto a=rnd.sample(m-(int)e.size(),(ull)n*(n-1)/2-ban.size());
	std::sort(a.begin(),a.end());
	e.reserve(m);
	std::size_t p=0;
	for(ull x:a){
		x+=p;
		while(p<ban.size()&&ban[p]<=x){
			p++;
			x++;
		}
		auto [u,v]=gen_edge(x,base);
		if(rnd(0,1)) std::swap(u,v);
		e.push_back({u,v});
	}
	rnd.shuffle(e);
	return e;
}

inline std::vector<std::pair<int,int>> gen_digraph(int n,int m,int base=1){
	assert(base==0||base==1);
	assert(n>=1&&m>=0&&(ull)m<=(ull)n*(n-1));
	auto a=rnd.sample(m,(ull)n*(n-1));
	std::vector<std::pair<int,int>> e;
	e.reserve(m);
	for(ull x:a){
		int u=x/(n-1)+base,v=x%(n-1)+base;
		if(v>=u) v++;
		e.push_back({u,v});
	}
	return e;
}

inline std::vector<std::pair<int,int>> gen_dag(int n,int m,bool connected=false,int base=1){
	auto e=gen_graph(n,m,connected,base);
	for(auto &[u,v]:e)
		if(u>v) std::swap(u,v);
	return gen_relabel(std::move(e),n,true,base);
}

inline std::vector<std::pair<int,int>> gen_bipartite(int L,int R,int m,int base=1){
	assert(base==0||base==1);
	assert(L>=0&&R>=0&&m>=0&&(ull)m<=(ull)L*R);
	auto a=rnd.sample(m,(ull)L*R);
	std::vector<std::pair<int,int>> e;
	e.reserve(m);
	for(ull x:a) e.push_back({(int)(x/R)+base,(int)(x%R)+base});
	return e;
}

// 每次把一条桥或一个环接在已有的点上，每条边至多属于一个环。
// 时间 O(n+m)，各种仙人掌的生成概率不一定相同。
inline std::vector<std::pair<int,int>> gen_cactus(int n,int m,int base=1){
	assert((base==0||base==1)&&n<INT_MAX);
	assert(n>=1&&m>=n-1&&(ll)m<=n-1ll+(n-1)/2);
	int k=m-n+1;
	if(!k) return gen_tree(n,base);
	std::vector<int> a(k,2);
	int cnt=0;
	for(int i=0;i<n-1-2*k;i++){
		int j=rnd(0,k);
		if(j==k)
			cnt++;
		else
			a[j]++;
	}
	a.insert(a.end(),cnt,1);
	rnd.shuffle(a);
	std::vector<std::pair<int,int>> e;
	e.reserve(m);
	int tot=base;
	for(int len:a){
		int p=rnd(base,tot),u=p;
		for(int i=0;i<len;i++){
			e.push_back({u,++tot});
			u=tot;
		}
		if(len>1) e.push_back({u,p});
	}
	assert(tot==n+base-1&&(int)e.size()==m);
	return gen_relabel(std::move(e),n,false,base);
}

inline std::vector<std::tuple<int,int,ll>> gen_weight(const std::vector<std::pair<int,int>> &e,ll l,ll r){
	assert(l<=r);
	std::vector<std::tuple<int,int,ll>> a;
	a.reserve(e.size());
	for(auto [u,v]:e) a.push_back({u,v,rnd(l,r)});
	return a;
}

inline std::vector<std::pair<ll,ll>> gen_points(int n,int M=1000000000){
	assert(n>=0&&0<=M&&M<=1000000000);
	ull s=(ull)M+1;
	auto a=rnd.sample(n,s*s);
	std::vector<std::pair<ll,ll>> p;
	p.reserve(n);
	for(ull x:a) p.push_back({(ll)(x/s),(ll)(x%s)});
	return p;
}

// 取模 p 意义下的非退化抛物线。若三个整点共线，取模后仍然共线，
// 但横坐标互异的三个点不可能在这条抛物线上共线。
inline std::vector<std::pair<ll,ll>> gen_general_points(int n,int M=1000000000){
	assert(n>=0&&0<=M&&M<=1000000000);
	if(n<=1) return gen_points(n,M);
	assert(M>=1);
	int p=M+1;
	auto prime=[](int x){
		if(x<2||x%2==0) return x==2;
		for(int d=3;1ll*d*d<=x;d+=2)
			if(x%d==0) return false;
		return true;
	};
	if(p>2&&p%2==0) p--;
	while(!prime(p)) p-=2;
	assert(n<=p);
	ll a=rnd(1,p-1),b=rnd(0,p-1),c=rnd(0,p-1);
	ll dx=rnd(0,M-p+1),dy=rnd(0,M-p+1);
	int t=rnd(0,7);
	std::vector<std::pair<ll,ll>> v;
	v.reserve(n);
	for(ull i:rnd.sample(n,(ull)p)){
		ll x=i,y=(a*x%p*x+b*x+c)%p;
		x+=dx;
		y+=dy;
		if(t&1) std::swap(x,y);
		if(t&2) x=M-x;
		if(t&4) y=M-y;
		v.push_back({x,y});
	}
	return v;
}

// 选取互质的边方向及其反向，构成严格凸的 2n 边形。
// 保留其中 n 个点，缩放并平移到给定范围内。
// 时间 O(n log n)，空间 O(n)，生成的凸多边形不保证均匀分布。
inline std::vector<std::pair<ll,ll>> gen_convex(int n,int M=1000000000){
	assert(3<=n&&n<INT_MAX/4&&0<=M&&M<=1000000000);
	int B=std::sqrt(2.L*n)+1;
	assert(1ll*n*B<=M);
	std::vector<std::pair<ll,ll>> v{{1,0}};
	for(int y=1;y<=B;y++)
		for(int x=-B;x<=B;x++)
			if(std::gcd(std::abs(x),y)==1) v.push_back({x,y});
	assert((int)v.size()>=n);
	rnd.shuffle(v);
	v.resize(n);
	v.reserve(2*n);
	for(int i=0;i<n;i++) v.push_back({-v[i].first,-v[i].second});
	std::sort(v.begin(),v.end(),[](auto a,auto b){
		auto half=[](auto p){
			return p.second>0||(!p.second&&p.first>0);
		};
		if(half(a)!=half(b)) return half(a)>half(b);
		return a.first*b.second>a.second*b.first;
	});
	ll x=0,y=0;
	std::vector<std::pair<ll,ll>> a;
	a.reserve(2*n);
	for(auto [dx,dy]:v){
		a.push_back({x,y});
		x+=dx;
		y+=dy;
	}
	assert(!x&&!y);
	auto id=rnd.sample(n,(ull)2*n);
	std::sort(id.begin(),id.end());
	std::vector<std::pair<ll,ll>> p;
	p.reserve(n);
	for(ull i:id) p.push_back(a[i]);
	ll lx=p[0].first,rx=lx,ly=p[0].second,ry=ly;
	for(auto [x,y]:p){
		lx=std::min(lx,x);
		rx=std::max(rx,x);
		ly=std::min(ly,y);
		ry=std::max(ry,y);
	}
	ll w=rx-lx,h=ry-ly;
	assert(w>0&&h>0&&w<=M&&h<=M);
	ll sx=rnd(1,M/w),sy=rnd(1,M/h);
	ll dx=rnd(0,M-w*sx),dy=rnd(0,M-h*sy);
	for(auto &[x,y]:p){
		x=(x-lx)*sx+dx;
		y=(y-ly)*sy+dy;
	}
	if(rnd(0,1)){
		for(auto &[x,y]:p) std::swap(x,y);
		std::reverse(p.begin(),p.end());
	}
	std::rotate(p.begin(),p.begin()+rnd(0,n-1),p.end());
	return p;
}

// 生成函数的适用范围
/////////////////////////
// 二分图两侧各自从 base 编号。几何点的坐标范围与点号无关。
// n>=2 时，gen_general_points 要求 n 不超过 M+1 以内的最大质数。
// gen_convex 要求 M >= n*(floor(sqrt(2*n))+1)。

#endif

#ifndef OTOMACHI_GEN_GEN_CPP
#define OTOMACHI_GEN_GEN_CPP

////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/gen/gen.cpp
//
////////////////////////////////////////////////////////////////
// 编译：g++ -std=c++17 -O2 gen.cpp -o gen
// 运行：./generator 42 > sample.in （42 为可选的随机种子）。
// 按题目修改文件末尾的 generate()。在比赛底稿里只启用生成函数。

#if __INCLUDE_LEVEL__ == 0 && !defined(OTOMACHI_UNA_TEMPLATE_CPP)
// 示例：第一行是点数 n，接下来 n-1 行各有一条无向树边 u v w。
// u、v 的编号从 1 开始，边权在 [1,100] 内。同一可执行文件使用相同种子会输出同一组数据。
void generate(){
	const int n=static_cast<int>(rnd(2,10));
	std::cout<<n<<'\n';
	for(auto [u,v,w]:gen_weight(gen_tree(n),1,100)){
		std::cout<<u<<' '<<v<<' '<<w<<'\n';
	}
}

int main(int argc,char **argv){
	std::ios::sync_with_stdio(false);
	std::cin.tie(nullptr);
	if(argc>2){
		std::cerr<<"Usage: gen [seed]\n";
		return 1;
	}
	if(argc==2){
		std::string_view arg=argv[1];
		ull seed=0;
		const char *end=arg.data()+arg.size();
		auto result=std::from_chars(arg.data(),end,seed);
		if(result.ec!=std::errc{}||result.ptr!=end){
			std::cerr<<"Seed must be an unsigned 64-bit decimal integer.\n";
			return 1;
		}
		rnd.set(seed);
	}
	generate();
	return 0;
}
#endif

#endif
