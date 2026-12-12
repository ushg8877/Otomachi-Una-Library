// 已内嵌 generic/tree-path.hpp

#ifndef OTOMACHI_GENERIC_RANGE_HPP
#define OTOMACHI_GENERIC_RANGE_HPP

namespace cp{
// 模板末参 Base 可取 0 或 1。数组紧凑传入，建树回调和查询下标从 Base 起算，查找失败仍为 -1。
namespace range_detail{
// 内部统一用满二叉树；实际数组之外的叶子为单位元。
template<class Info,class Op=std::plus<Info>,int Base=0>
class RangeStorage{
	static_assert(Base==0||Base==1);

protected:
	int n;
	Op combine;
	Info identity;
	std::size_t base=1;
	std::vector<Info> a;

	explicit RangeStorage(int size,Op op=Op{},Info e=Info{})
	    :n(size),combine(std::move(op)),identity(std::move(e)){
		assert(size>=0);
		while(base<static_cast<std::size_t>(n)) base*=2;
		a.assign(2*base,identity);
	}

	explicit RangeStorage(const std::vector<Info> &data,Op op=Op{},Info e=Info{})
	    :RangeStorage(static_cast<int>(data.size()),std::move(op),std::move(e)){
		assert(data.size()<=INT_MAX);
		std::copy(data.begin(),data.end(),a.begin()+base);
		for(std::size_t i=base-1;i>0;--i) pull(i);
	}

	void pull(std::size_t i){a[i]=combine(a[2*i],a[2*i+1]);}

	template<class Leaf>
	void build(Leaf &&leaf){
		for(int i=0;i<n;++i) a[base+i]=leaf(i+Base);
		for(std::size_t i=base-1;i>0;--i) pull(i);
	}

	void assign_leaf(int pos,const Info &x){
		assert(0<=pos&&pos<n);
		std::size_t i=base+pos;
		a[i]=x;
		while(i>1){
			i/=2;
			pull(i);
		}
	}

	void check(int l,int r) const{
		assert(0<=l&&l<=n&&l-1<=r&&r<n);
		(void)l;
		(void)r;
	}

	Info fold(int l,int r) const{
		if(l>r) return identity;
		if(l==r) return a[base+l];
		if(l==0&&r==n-1) return a[1];
		Info left=identity,right=identity;
		// 两端按最大对齐块跳到分界点，不逐层判断是否取块。
		std::size_t i=base+l,j=base+r+1;
		int h=63-__builtin_clzll((i-1)^j);
		std::size_t mid=(j>>h)<<h;
		for(;i<mid;i+=i&-i) left=combine(left,a[i>>__builtin_ctzll(i)]);
		for(;j>mid;j&=j-1) right=combine(a[(j>>__builtin_ctzll(j))-1],right);
		return combine(left,right);
	}

	// 从指定端点起，跳过不会使谓词成立的最大完整块。只在首个命中的块中下探。
	template<bool FromRight,class Pred,class Push>
	int search(int l,int r,Pred &pred,Push push) const{
		check(l,r);
		if(l>r) return -1;
		Info acc=identity;
		auto test=[&](std::size_t i){
			Info next=FromRight?combine(a[i],acc):combine(acc,a[i]);
			if(pred(std::as_const(next))) return true;
			acc=std::move(next);
			return false;
		};
		std::size_t left=base+l,right=base+r+1;
		while(left<right){
			std::size_t p=FromRight?right:left;
			int h=std::min(__builtin_ctzll(p),63-__builtin_clzll(right-left));
			std::size_t i=(p>>h)-FromRight;
			if(test(i)){
				while(i<base){
					push(i);
					i=2*i+FromRight;
					if(!test(i)) i^=1;
				}
				return static_cast<int>(i-base)+Base;
			}
			if constexpr(FromRight)
				right-=std::size_t(1)<<h;
			else
				left+=std::size_t(1)<<h;
		}
		return -1;
	}
};
} // 命名空间 range_detail

// 闭区间 [l,r]，空区间 [l,l-1]。Info{} 为单位元，a+b 按从左到右合并。
// 建树 O(n)，单点赋值、区间查询、二分 O(log n)。例：
// cp::SegTree<long long> st(std::vector<long long>{2,1,4});
// st.set(1,3);                     // 当前序列 2,3,4
// int i=st.find_first(0,2,[](long long sum){return sum>=5;}); // 1
template<class Info,class Op=std::plus<Info>,int Base=0>
class SegTree:private range_detail::RangeStorage<Info,Op,Base>{
	using Storage=range_detail::RangeStorage<Info,Op,Base>;

public:
	explicit SegTree(int n=0):Storage(n){}

	template<class Leaf>
	SegTree(int n,Leaf &&leaf,Op op=Op{},Info e=Info{}):Storage(n,std::move(op),std::move(e)){
		this->build(leaf);
	}

	explicit SegTree(const std::vector<Info> &data):Storage(data){}

	SegTree(const std::vector<Info> &data,Op op,Info e):Storage(data,std::move(op),std::move(e)){}

	int size() const{return this->n;}

	Info all() const{return this->a[1];}

	Info get(int p) const{
		p-=Base;
		assert(0<=p&&p<size());
		return this->a[this->base+p];
	}

	void set(int p,const Info &x){this->assign_leaf(p-Base,x);}

	Info query(int l,int r) const{
		l-=Base;
		r-=Base;
		this->check(l,r);
		return this->fold(l,r);
	}

	// find_first 用前缀 [l,i]，find_last 用后缀 [i,r]。区间延长时 pred 只能由假变真。
	// 无解返回 -1。pred 可以对空聚合为真；查找目标仍是非空前缀或后缀。
	template<class Pred>
	int find_first(int l,int r,Pred &&pred) const{
		return this->template search<false>(l-Base,r-Base,pred,[](std::size_t){});
	}

	template<class Pred>
	int find_last(int l,int r,Pred &&pred) const{
		return this->template search<true>(l-Base,r-Base,pred,[](std::size_t){});
	}
};

// Tag{} 表示不操作。old.apply(t) 表示依次执行 old、t；info.apply(t) 作用于整个聚合值。
// 建树 O(n)，set/apply/query/find_* 均 O(log n)，全部使用迭代。
// 最小例（区间加、求和）：
// struct Add { long long d=0; void apply(const Add& t){ d+=t.d; } };
// struct Sum { long long s=0,len=0; Sum operator+(const Sum& b) const { return {s+b.s,len+b.len}; }
//              void apply(const Add& t){ s+=len*t.d; } };
// cp::LazySegTree<Sum,Add> st(std::vector<Sum>{{2,1},{3,1}});
// st.apply(0,1,Add{4}); auto sum=st.query(0,1).s; // 13
template<class Info,class Tag,int Base=0>
class LazySegTree:private range_detail::RangeStorage<Info,std::plus<Info>,Base>{
	using Storage=range_detail::RangeStorage<Info,std::plus<Info>,Base>;
	std::vector<Tag> lazy;
	std::vector<unsigned char> pending;

	void attach(std::size_t i,const Tag &t){
		this->a[i].apply(t);
		if(i<this->base){
			lazy[i].apply(t);
			pending[i]=1;
		}
	}

	void push(std::size_t i){
		if(pending[i]){
			attach(2*i,lazy[i]);
			attach(2*i+1,lazy[i]);
			lazy[i]=Tag{};
			pending[i]=0;
		}
	}

	int height=__builtin_ctzll(this->base);

	// 两条边界上，只有被部分覆盖的祖先需要下传和回收。
	void expose(std::size_t l,std::size_t r){
		int a=__builtin_ctzll(l),b=__builtin_ctzll(r);
		for(int h=height;h>std::min(a,b);--h){
			std::size_t x=l>>h,y=(r-1)>>h;
			if(h>a) push(x);
			if(h>b&&(x!=y||h<=a)) push(y);
		}
	}

	void expose(int p){
		std::size_t i=this->base+p;
		for(int h=height;h;--h) push(i>>h);
	}

	template<bool FromRight,class Pred>
	int find(int l,int r,Pred &pred){
		this->check(l,r);
		if(l>r) return -1;
		expose(this->base+l,this->base+r+1);
		return this->template search<FromRight>(l,r,pred,[this](std::size_t i){push(i);});
	}

public:
	// 只传 n 时每个叶子为 Info{}；需要长度的应用应传入 len=1 的实际叶子。
	explicit LazySegTree(int n=0):Storage(n),lazy(this->base),pending(this->base){}

	// 例：LazySegTree<Sum,Add> t(n,[](int){return Sum{0,1};});
	template<class Leaf>
	LazySegTree(int n,Leaf &&leaf):LazySegTree(n){
		this->build(leaf);
	}

	explicit LazySegTree(const std::vector<Info> &data):Storage(data),lazy(this->base),pending(this->base){}

	int size() const{return this->n;}

	Info all() const{return this->a[1];}

	Info get(int p){
		p-=Base;
		assert(0<=p&&p<size());
		expose(p);
		return this->a[this->base+p];
	}

	void set(int p,const Info &x){
		p-=Base;
		assert(0<=p&&p<size());
		expose(p);
		this->assign_leaf(p,x);
	}

	void apply(int l,int r,const Tag &t){
		l-=Base;
		r-=Base;
		this->check(l,r);
		if(l>r) return;
		std::size_t left=this->base+l,right=this->base+r+1;
		expose(left,right);
		for(std::size_t i=left,j=right;i<j;i/=2,j/=2){
			if(i&1) attach(i++,t);
			if(j&1) attach(--j,t);
		}
		int a=__builtin_ctzll(left),b=__builtin_ctzll(right);
		for(int h=std::min(a,b)+1;h<=height;++h){
			std::size_t x=left>>h,y=(right-1)>>h;
			if(h>a) this->pull(x);
			if(h>b&&(x!=y||h<=a)) this->pull(y);
		}
	}

	Info query(int l,int r){
		l-=Base;
		r-=Base;
		this->check(l,r);
		if(l>r) return Info{};
		if(l==0&&r==size()-1) return all();
		if(l==r) return get(l+Base);
		expose(this->base+l,this->base+r+1);
		return this->fold(l,r);
	}

	template<class Pred>
	int find_first(int l,int r,Pred &&pred){
		return find<false>(l-Base,r-Base,pred);
	}

	template<class Pred>
	int find_last(int l,int r,Pred &&pred){
		return find<true>(l-Base,r-Base,pred);
	}
};

// 分治 ST 表。每层预存左半的后缀和右半的前缀，支持任意含单位元的结合运算。
// O(n log n) 预处理和空间，O(1) 查询；支持单点和空区间。
// cp::SparseTable<int> st(std::vector<int>{2,3,5}); auto s=st.query(0,2); // 10
template<class Info,class Op=std::plus<Info>,int Base=0>
class SparseTable{
	static_assert(Base==0||Base==1);
	std::vector<Info> values;
	std::vector<std::vector<Info>> folds;
	Op combine;
	std::optional<Info> identity;

public:
	explicit SparseTable(std::vector<Info> data={}):SparseTable(std::move(data),Op{},Info{}){}

	// 未给单位元时，仅允许查询非空区间，op 只需结合。
	SparseTable(std::vector<Info> data,Op op,std::optional<Info> e=std::nullopt)
	    :values(std::move(data)),combine(std::move(op)),identity(std::move(e)){
		assert(values.size()<=INT_MAX);
		const std::size_t n=values.size();
		// 相邻叶子的查询直接读 values，不另存一份零层。
		for(std::size_t half=2;half<n;half*=2){
			auto &row=folds.emplace_back(values);
			for(std::size_t lo=0;lo+half<n;lo+=2*half){
				std::size_t mid=lo+half,hi=std::min(n,mid+half);
				for(std::size_t i=mid-1;i>lo;--i) row[i-1]=combine(values[i-1],row[i]);
				for(std::size_t i=mid+1;i<hi;++i) row[i]=combine(row[i-1],values[i]);
			}
		}
	}

	int size() const{return static_cast<int>(values.size());}

	Info query(int l,int r) const{
		l-=Base;
		r-=Base;
		assert(0<=l&&l<=size()&&l-1<=r&&r<size());
		if(l>r){
			if(!identity) throw std::invalid_argument("empty range requires an identity");
			return *identity;
		}
		if(l==r) return values[l];
		unsigned different=static_cast<unsigned>(l^r);
		int k=static_cast<int>(sizeof(unsigned)*CHAR_BIT)-1-__builtin_clz(different);
		const auto &row=k?folds[k-1]:values;
		return combine(row[l],row[r]);
	}
};
} // 命名空间 cp

#endif

#ifndef OTOMACHI_GENERIC_TREE_PATH_HPP
#define OTOMACHI_GENERIC_TREE_PATH_HPP

namespace cp{
// parent 和权值均紧凑传入 n 项。根的父亲为 -1。公开数组和 DFS 序从 Base 开始，空节点用 -1。
// TreeLayoutBase<1> t({-1,1,1}); cp::HLD<int,1> h(t,{2,3,5}); // h.query(2,3)==10
// 只依赖树的拓扑，迭代 O(n) 建重链与 DFS 序；不保留权值、邻接表。
template<int Base=0>
struct TreeLayoutBase{
	static_assert(Base==0||Base==1);
	int n=0,root=-1;
	std::vector<int> parent,depth,size,heavy,top,dfn,order,chain_end;

	explicit TreeLayoutBase(std::vector<int> p)
	    :n(static_cast<int>(p.size())),parent(std::move(p)),depth(n+Base),size(n+Base,1),heavy(n+Base,-1),
	      top(n+Base),dfn(n+Base),order(Base,-1),chain_end(n+Base){
		if constexpr(Base==1) parent.insert(parent.begin(),-1);
		if(!n) return;
		// 头插逆序扫描，保留按点号递增的儿子顺序，避免每个点单独分配 vector。
		std::vector<int> head(n+Base,-1),next(n+Base);
		for(int u=n+Base-1;u>=Base;--u){
			int v=parent[u];
			if(v==-1&&root==-1)
				root=u;
			else if(Base<=v&&v-Base<n){
				next[u]=head[v];
				head[v]=u;
			} else
				throw std::invalid_argument("expected a single rooted tree");
		}
		if(root==-1) throw std::invalid_argument("missing root");
		std::vector<int> bfs;
		bfs.reserve(n);
		bfs.push_back(root);
		for(std::size_t i=0;i<bfs.size();++i){
			int u=bfs[i];
			for(int v=head[u];v!=-1;v=next[v]){
				depth[v]=depth[u]+1;
				bfs.push_back(v);
			}
		}
		if(static_cast<int>(bfs.size())!=n) throw std::invalid_argument("disconnected or cyclic tree");
		for(int i=n-1;i>0;--i){
			int v=bfs[i],u=parent[v];
			size[u]+=size[v];
			if(heavy[u]==-1||size[v]>size[heavy[u]]) heavy[u]=v;
		}
		auto &heads=bfs;
		heads.clear();
		heads.push_back(root);
		order.reserve(n+Base);
		while(!heads.empty()){
			int h=heads.back();
			heads.pop_back();
			for(int u=h;u!=-1;u=heavy[u]){
				dfn[u]=static_cast<int>(order.size());
				order.push_back(u);
				top[u]=h;
				chain_end[h]=dfn[u];
				if(heavy[u]<0||size[u]==size[heavy[u]]+1) continue;
				for(int v=head[u];v!=-1;v=next[v])
					if(v!=heavy[u]) heads.push_back(v);
			}
		}
	}

	// 从流读取 n-1 条无向边；root 从 Base 编号，off 为读入边的起始点号。
	static TreeLayoutBase read_edges(int n,int root=Base,int off=1,std::istream &in=std::cin){
		if(n<1||root<Base||root-Base>=n) throw std::invalid_argument("invalid tree size or root");

		struct Arc{
			int to;
			std::size_t next;
		};

		std::vector<std::size_t> head(n);
		std::vector<Arc> adj(1);
		adj.reserve(2ULL*n-1);
		for(int i=1;i<n;++i){
			long long a,b;
			if(!(in>>a>>b)||a<off||a>=static_cast<long long>(off)+n||b<off||
			    b>=static_cast<long long>(off)+n)
				throw std::invalid_argument("invalid tree edge");
			int u=static_cast<int>(a-off),v=static_cast<int>(b-off);
			adj.push_back({v,head[u]});
			head[u]=adj.size()-1;
			adj.push_back({u,head[v]});
			head[v]=adj.size()-1;
		}
		root-=Base;
		std::vector<int> p(n,-2),q{root};
		p[root]=-1;
		q.reserve(n);
		for(std::size_t i=0;i<q.size();++i)
			for(std::size_t j=head[q[i]];j;j=adj[j].next){
				int v=adj[j].to;
				if(p[v]==-2){
					p[v]=q[i]+Base;
					q.push_back(v);
				}
			}
		return TreeLayoutBase(std::move(p));
	}
};

using TreeLayout=TreeLayoutBase<0>;

namespace tree_detail{
// 同时保存原向和反向的顶点序列积；单点的 Info 无需实现 reverse()。
template<class Info>
struct Both{
	Info forward{},backward{};

	friend Both operator+(const Both &a,const Both &b){return {a.forward+b.forward,b.backward+a.backward};}
};
} // 命名空间 tree_detail

// 点值按原点号传入；query(u,v) 严格按 u 到 v 的顺序，两端均计。
// cp::HLD<int> h(TreeLayout({-1,0,0}),{2,3,5}); h.set(0,7); // h.query(1,2)==15
template<class Info,int Base=0>
class HLD{
	using Both=tree_detail::Both<Info>;
	TreeLayoutBase<Base> t_;
	SegTree<Both,std::plus<Both>,Base> seg_;

public:
	HLD(TreeLayoutBase<Base> tree,const std::vector<Info> &values)
	    :t_(std::move(tree)),seg_(t_.n,[&](int i){
		      assert(static_cast<int>(values.size())==t_.n);
		      const Info &x=values[t_.order[i]-Base];
		      return Both{x,x};
	      }){}

	void set(int u,const Info &x){seg_.set(t_.dfn.at(u),Both{x,x});}

	Info subtree(int u) const{
		int l=t_.dfn.at(u);
		return seg_.query(l,l+t_.size[u]-1).forward;
	}

	// O(log^2 n) 次合并。edges=true 时，边值放在较深端，跳过 LCA。
	Info query(int u,int v,bool edges=false) const{
		assert(Base<=u&&u-Base<t_.n&&Base<=v&&v-Base<t_.n);
		Info left{},right{};
		while(t_.top[u]!=t_.top[v]){
			int a=t_.top[u],b=t_.top[v];
			if(t_.depth[a]>=t_.depth[b]){
				left=left+seg_.query(t_.dfn[a],t_.dfn[u]).backward;
				u=t_.parent[a];
			} else{
				right=seg_.query(t_.dfn[b],t_.dfn[v]).forward+right;
				v=t_.parent[b];
			}
		}
		if(u!=v||!edges){
			if(t_.depth[u]>=t_.depth[v])
				left=left+seg_.query(t_.dfn[v]+edges,t_.dfn[u]).backward;
			else
				left=left+seg_.query(t_.dfn[u]+edges,t_.dfn[v]).forward;
		}
		return left+right;
	}
};

// 静态树上倍增：预处理 O(n log n)，每次查询 O(log n)。同样支持非交换 Info。
// BinaryLift<int> b(TreeLayout({-1,0,0}),{2,3,5}); // b.query(1,2)==10，b.lca(1,2)==0
template<class Info,int Base=0>
class BinaryLift{
	using Both=tree_detail::Both<Info>;
	int n_;
	std::vector<int> depth_;
	std::vector<Info> value_;
	std::vector<std::vector<int>> up_;
	std::vector<std::vector<Both>> data_;

public:
	BinaryLift(const TreeLayoutBase<Base> &t,std::vector<Info> values)
	    :n_(t.n),depth_(t.depth.begin()+Base,t.depth.end()),value_(std::move(values)){
		assert(static_cast<int>(value_.size())==n_);
		// 浅树只建查询用得到的层，星形树只需一层。
		int height=n_?*std::max_element(depth_.begin(),depth_.end()):0;
		int levels=1;
		while((1LL<<levels)<=height) ++levels;
		up_.assign(levels,std::vector<int>(n_+1,n_));
		data_.resize(levels);
		for(auto &row:data_) row.resize(n_+1);
		for(int u=0;u<n_;++u){
			up_[0][u]=t.parent[u+Base]<0?n_:t.parent[u+Base]-Base;
			data_[0][u]={value_[u],value_[u]};
		}
		for(int k=1;k<levels;++k)
			for(int u=0;u<n_;++u){
				int p=up_[k-1][u];
				up_[k][u]=up_[k-1][p];
				data_[k][u]=data_[k-1][u]+data_[k-1][p];
			}
	}

	// k 是向上走的边数，越过根返回 -1。
	int kth_ancestor(int u,int k) const{
		u-=Base;
		if(k<0||k>depth_.at(u)) return -1;
		for(;k;k&=k-1) u=up_[__builtin_ctz(k)][u];
		return u+Base;
	}

	int lca(int u,int v) const{
		u-=Base;
		v-=Base;
		if(depth_.at(u)<depth_.at(v)) std::swap(u,v);
		u=kth_ancestor(u+Base,depth_[u]-depth_[v])-Base;
		if(u==v) return u+Base;
		for(int i=static_cast<int>(up_.size())-1;i>=0;--i)
			if(up_[i][u]!=up_[i][v]){
				u=up_[i][u];
				v=up_[i][v];
			}
		return up_[0][u]+Base;
	}

	Info query(int u,int v,bool edges=false) const{
		// 求 LCA 时直接累积两段有向信息，避免从端点再次上跳。
		u-=Base;
		v-=Base;
		int diff=depth_.at(u)-depth_.at(v);
		Info a{},b{};
		auto left=[&](int i){
			a=a+data_[i][u].forward;
			u=up_[i][u];
		};
		auto right=[&](int i){
			b=data_[i][v].backward+b;
			v=up_[i][v];
		};
		for(int k=std::abs(diff);k;k&=k-1){
			int i=__builtin_ctz(k);
			if(diff>0)
				left(i);
			else
				right(i);
		}
		if(u!=v){
			for(int i=static_cast<int>(up_.size())-1;i>=0;--i)
				if(up_[i][u]!=up_[i][v]){
					left(i);
					right(i);
				}
			left(0);
			right(0);
		}
		return edges?a+b:(a+value_[u])+b;
	}
};
} // 命名空间 cp

#endif

#ifndef OTOMACHI_GENERIC_TREE_DP_HPP
#define OTOMACHI_GENERIC_TREE_DP_HPP

namespace cp{
// 下标与 TreeLayoutBase<Base> 一致，local 紧凑传入 n 项，更新回调收到原点号。
// 动态树形 DP。每个点的转移为 M，沿重链自上向下的转移积写作 a+b。
// 常用 M=Transition<MaxPlus<long long>,2>，M{} 是单位矩阵。
// add_light(parent_matrix,parent,child,old,now) 更新一个轻儿子的贡献；
// 初建时 old==nullptr。若问题的轻儿子贡献不能直接求差，可在回调中维护 multiset。
// 构造时传入每点尚未合并轻儿子的矩阵。edit 修改含轻儿子贡献的本地矩阵。
// 例：generic/examples.cpp 的 tree_dp_example 是动态带权独立集，包含构造、改权与查询。
template<class M,class LightUpdate,int Base=0>
class TreeDP{
	TreeLayoutBase<Base> t_;
	std::vector<M> local_;
	LightUpdate light_;

	// 每条重链各建一棵满二叉树，所有链顺次存入同一数组。链根直接给出整链转移积。
	struct Chain{
		std::size_t start=0,base=1;
	};

	std::vector<Chain> chain_;
	std::vector<M> tree_;

	void pull(std::size_t start,std::size_t i){tree_[start+i]=tree_[start+2*i]+tree_[start+2*i+1];}

public:
	TreeDP(TreeLayoutBase<Base> t,std::vector<M> local,LightUpdate update)
	    :t_(std::move(t)),local_(std::move(local)),light_(std::move(update)),chain_(t_.n+Base){
		if(static_cast<int>(local_.size())!=t_.n) throw std::invalid_argument("one transition per vertex");
		std::size_t total=0;
		for(int i=Base;i<t_.n+Base;++i){
			int h=t_.order[i];
			if(h!=t_.top[h]) continue;
			auto &c=chain_[h];
			c.start=total;
			while(c.base<std::size_t(t_.chain_end[h]-t_.dfn[h]+1)) c.base*=2;
			total+=2*c.base;
		}
		tree_.resize(total);
		// 倒序建链，保证每个点的轻儿子贡献已并入本地转移。
		for(int i=t_.n+Base;i-->Base;){
			int u=t_.order[i],h=t_.top[u];
			auto [start,base]=chain_[h];
			tree_[start+base+(t_.dfn[u]-t_.dfn[h])]=local_[u-Base];
			if(h!=u) continue;
			for(auto i=base-1;i;--i) pull(start,i);
			int p=t_.parent[h];
			if(p!=-1){
				M value=tree_[start+1];
				light_(local_[p-Base],p,h,static_cast<const M *>(nullptr),value);
			}
		}
	}

	// 从 u 到本链末尾是一个后缀。从叶子上行，仅在经过左儿子时追加右兄弟。
	M query(int u) const{
		int h=t_.top.at(u);
		auto [start,base]=chain_[h];
		if(u==h) return tree_[start+1];
		auto i=base+(t_.dfn[u]-t_.dfn[h]);
		M ans=tree_[start+i];
		while(i>1){
			if(!(i&1)) ans=ans+tree_[start+i+1];
			i/=2;
		}
		return ans;
	}

	// 仅更新经过的重链。O(log² n) 次矩阵合并、O(log n) 次轻儿子贡献替换。
	template<class Edit>
	void modify(int u,Edit edit){
		edit(local_.at(u-Base));
		for(;;){
			int h=t_.top[u],p=t_.parent[h];
			auto [start,base]=chain_[h];
			M old=tree_[start+1];
			auto i=base+(t_.dfn[u]-t_.dfn[h]);
			tree_[start+i]=local_[u-Base];
			for(i/=2;i;i/=2) pull(start,i);
			if(p==-1) break;
			M now=tree_[start+1];
			light_(local_[p-Base],p,h, &old,now);
			u=p;
		}
	}
};
} // 命名空间 cp

#endif
