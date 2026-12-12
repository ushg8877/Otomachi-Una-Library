#ifndef OTOMACHI_GENERIC_DYNAMIC_TREE_HPP
#define OTOMACHI_GENERIC_DYNAMIC_TREE_HPP

// 动态序列与森林。Info() 是空序列，a+b 对应先走 a 再走 b。
// x.apply(t) 更新整段信息，old.apply(t) 在已有标记之后执行 t，Tag() 表示空操作。
// x.reverse() 翻转区间；须有 rev(a+b)=rev(b)+rev(a)，且翻转与每个标记的作用可交换。
// 单点的 Info 表示一个元素（如 len=1），空 Info 的长度为 0。模板不比较 Info 和 Tag。
namespace cp{
namespace dynamic_detail{
struct TreapFields{
	std::uint64_t priority=0;
};

struct SplayFields{
	int parent=0;
};

template<class Info,class Tag,class Fields>
struct Nodes{
	struct Node:Fields{
		int ch[2]{},size=0;
		bool reversed=false,tagged=false;
		Info value{},sum{};
		Tag tag{};
		Node()=default;

		explicit Node(const Info &item):size(1),value(item),sum(item){}
	};

	std::vector<Node> a=std::vector<Node>(1); // 0 是空子树
	std::vector<int> free;

	int make(const Info &item){
		if(free.empty()){
			assert(a.size()<std::size_t(std::numeric_limits<int>::max()));
			a.emplace_back(item);
			return int(a.size())-1;
		}
		int x=free.back();
		free.pop_back();
		a[x]=Node(item);
		return x;
	}

	void release(int x){
		a[x]=Node();
		free.push_back(x);
	}

	void pull(int x){
		auto &n=a[x];
		const auto &l=a[n.ch[0]];
		const auto &r=a[n.ch[1]];
		n.size=l.size+1+r.size;
		n.sum=l.sum+n.value+r.sum;
	}

	void apply_node(int x,const Tag &tag){
		if(!x) return;
		auto &n=a[x];
		n.value.apply(tag);
		n.sum.apply(tag);
		if(n.size>1){
			n.tag.apply(tag);
			n.tagged=true;
		}
	}

	void reverse_node(int x){
		if(!x) return;
		auto &n=a[x];
		std::swap(n.ch[0],n.ch[1]);
		n.value.reverse();
		n.sum.reverse();
		if(n.size>1) n.reversed=!n.reversed;
	}

	void push(int x){
		auto &n=a[x];
		if(n.reversed){
			reverse_node(n.ch[0]);
			reverse_node(n.ch[1]);
			n.reversed=false;
		}
		if(n.tagged){
			apply_node(n.ch[0],n.tag);
			apply_node(n.ch[1],n.tag);
			n.tag=Tag();
			n.tagged=false;
		}
	}
};

template<class Info,class Tag>
struct TreapEngine:Nodes<Info,Tag,TreapFields>{
	using Base=Nodes<Info,Tag,TreapFields>;
	using Base::a;
	using Base::pull;
	using Base::push;
	std::mt19937_64 rng{std::uint64_t(std::chrono::steady_clock::now().time_since_epoch().count())};
	std::vector<std::pair<int,int>> path;

	int leaf(const Info &value){
		int x=this->make(value);
		a[x].priority=rng();
		return x;
	}

	// 笛卡尔树单调栈，弹出时孩子已经确定，可直接 pull。
	int build(const std::vector<Info> &items){
		std::vector<int> st;
		a.reserve(items.size()+1);
		for(const auto &item:items){
			int x=leaf(item),left=0;
			while(!st.empty()&&a[st.back()].priority<a[x].priority){
				left=st.back();
				st.pop_back();
				pull(left);
			}
			a[x].ch[0]=left;
			if(!st.empty()) a[st.back()].ch[1]=x;
			st.push_back(x);
		}
		for(auto it=st.rbegin();it!=st.rend();++it) pull(*it);
		return st.empty()?0:st[0];
	}

	std::pair<int,int> split(int x,int k){
		path.clear();
		// 剩余子树落在切口的同一侧时，不必继续沿边界下探。
		while(k&&k!=a[x].size){
			push(x);
			int left=a[a[x].ch[0]].size;
			int dir=k>left;
			if(dir) k-=left+1;
			path.emplace_back(x,dir);
			x=a[x].ch[dir];
		}
		int l=k?x:0,r=k?0:x;
		for(auto it=path.rbegin();it!=path.rend();++it){
			auto [u,dir]=*it;
			if(dir){
				a[u].ch[1]=l;
				l=u;
			} else{
				a[u].ch[0]=r;
				r=u;
			}
			pull(u);
		}
		return {l,r};
	}

	// 从覆盖区间的第一个根出发，左子树取后缀，右子树取前缀。
	// 整个查询只下传标记，无需拆树再合并。
	Info query_range(int &root,int l,int r){
		int x=root;
		while(true){
			if(l==0&&r+1==a[x].size) return a[x].sum;
			push(x);
			int mid=a[a[x].ch[0]].size;
			if(r<mid)
				x=a[x].ch[0];
			else if(l>mid){
				l-=mid+1;
				r-=mid+1;
				x=a[x].ch[1];
			} else{
				Info left{},right{};
				int y=a[x].ch[0];
				while(y){
					if(!l){
						left=a[y].sum+left;
						break;
					}
					push(y);
					int count=a[a[y].ch[0]].size;
					if(l<=count){
						left=a[y].value+a[a[y].ch[1]].sum+left;
						y=a[y].ch[0];
					} else{
						l-=count+1;
						y=a[y].ch[1];
					}
				}
				y=a[x].ch[1];
				r-=mid;
				while(r){
					if(r==a[y].size){
						right=right+a[y].sum;
						break;
					}
					push(y);
					int count=a[a[y].ch[0]].size;
					if(r<=count)
						y=a[y].ch[0];
					else{
						right=right+a[a[y].ch[0]].sum+a[y].value;
						r-=count+1;
						y=a[y].ch[1];
					}
				}
				return left+a[x].value+right;
			}
		}
	}

	int join(int l,int r){
		path.clear();
		while(l&&r){
			if(a[l].priority>=a[r].priority){
				push(l);
				path.emplace_back(l,1);
				l=a[l].ch[1];
			} else{
				push(r);
				path.emplace_back(r,0);
				r=a[r].ch[0];
			}
		}
		int x=l?l:r;
		for(auto it=path.rbegin();it!=path.rend();++it){
			auto [u,dir]=*it;
			a[u].ch[dir]=x;
			pull(u);
			x=u;
		}
		return x;
	}
};

template<class Info,class Tag>
struct SplayEngine:Nodes<Info,Tag,SplayFields>{
	using Base=Nodes<Info,Tag,SplayFields>;
	using Base::a;
	using Base::pull;
	using Base::push;
	std::vector<int> path;

	bool aux_root(int x) const{
		int p=a[x].parent;
		return a[p].ch[0]!=x&&a[p].ch[1]!=x;
	}

	void rotate(int x){
		int p=a[x].parent,g=a[p].parent;
		int dir=a[p].ch[1]==x,middle=a[x].ch[dir^1];
		if(!aux_root(p)) a[g].ch[a[g].ch[1]==p]=x;
		a[x].parent=g;
		a[p].ch[dir]=middle;
		if(middle) a[middle].parent=p;
		a[x].ch[dir^1]=p;
		a[p].parent=x;
		// 旋转后只有下降的节点会被立即读取。新根等整轮伸展结束后再更新。
		pull(p);
	}

	void splay_clean(int x){
		if(aux_root(x)) return;
		do{
			int p=a[x].parent,g=a[p].parent;
			if(!aux_root(p)){
				bool same=(a[g].ch[1]==p)==(a[p].ch[1]==x);
				rotate(same?p:x);
			}
			rotate(x);
		} while(!aux_root(x));
		pull(x);
	}

	void splay(int x){
		if(aux_root(x)){
			push(x);
			return;
		}
		path.clear();
		for(int u=x;!aux_root(u);){
			u=a[u].parent;
			path.push_back(u);
		}
		for(auto it=path.rbegin();it!=path.rend();++it) push(*it);
		push(x);
		splay_clean(x);
	}

	int leaf(const Info &value){return this->make(value);}

	int build(const std::vector<Info> &items){
		a.reserve(items.size()+1);
		auto balanced=[&](auto &&self,int l,int r,int p) -> int{
			if(l==r) return 0;
			int m=l+(r-l)/2,x=leaf(items[m]);
			a[x].parent=p;
			a[x].ch[0]=self(self,l,m,x);
			a[x].ch[1]=self(self,m+1,r,x);
			pull(x);
			return x;
		};
		return balanced(balanced,0,int(items.size()),0);
	}

	int kth(int x,int k){
		while(true){
			push(x);
			int left=a[a[x].ch[0]].size;
			if(k==left){
				splay_clean(x);
				return x;
			}
			if(k<left)
				x=a[x].ch[0];
			else{
				k-=left+1;
				x=a[x].ch[1];
			}
		}
	}

	std::pair<int,int> split(int root,int k){
		if(!k) return {0,root};
		if(k==a[root].size) return {root,0};
		int r=kth(root,k),l=a[r].ch[0];
		a[r].ch[0]=0;
		a[l].parent=0;
		pull(r);
		return {l,r};
	}

	int join(int l,int r){
		if(!l||!r) return l?l:r;
		int x=kth(l,a[l].size-1);
		a[x].ch[1]=r;
		a[r].parent=x;
		pull(x);
		return x;
	}
};

template<class Info,class Tag,class Engine,int Base=0>
class Sequence:private Engine{
	static_assert(Base==0||Base==1);
	int root=0;

	static constexpr bool is_splay=std::is_same_v<Engine,SplayEngine<Info,Tag>>;

	struct Parts{
		int left,mid,right;
	};

	Parts isolate(int l,int r){
		l-=Base;
		r-=Base;
		assert(0<=l&&l<=r&&r<size());
		auto [prefix,right]=this->split(root,r+1);
		if constexpr(is_splay){
			if(l==0) return {0,prefix,right};
			int left=this->kth(prefix,l-1);
			int mid=this->a[left].ch[1];
			this->a[left].ch[1]=this->a[mid].parent=0;
			this->pull(left);
			return {left,mid,right};
		}
		auto [left,mid]=this->split(prefix,l);
		return {left,mid,right};
	}

	void restore(Parts p){
		if constexpr(is_splay){
			// 左右两棵树靠近切口的孩子均为空，直接接回中段。
			root=p.mid;
			if(p.left){
				this->a[p.left].ch[1]=root;
				this->a[root].parent=p.left;
				root=p.left;
				this->pull(root);
			}
			if(p.right){
				this->a[p.right].ch[0]=root;
				this->a[root].parent=p.right;
				root=p.right;
				this->pull(root);
			}
		} else
			root=this->join(this->join(p.left,p.mid),p.right);
	}

public:
	Sequence()=default;

	explicit Sequence(const std::vector<Info> &a){root=this->build(a);}

	int size() const{return this->a[root].size;}

	// 中序遍历一次得到整个序列，O(n)，保持树形和下标顺序。
	std::vector<Info> values(){
		std::vector<Info> result;
		result.reserve(size());
		std::vector<int> stack;
		int x=root;
		while(x||!stack.empty()){
			while(x){
				this->push(x);
				stack.push_back(x);
				x=this->a[x].ch[0];
			}
			x=stack.back();
			stack.pop_back();
			result.push_back(this->a[x].value);
			x=this->a[x].ch[1];
		}
		return result;
	}

	Info all() const{return this->a[root].sum;}

	// insert(pos,x) 在原下标 pos 之前插入，pos=Base+size() 表示追加。
	void insert(int pos,const Info &x){
		pos-=Base;
		assert(0<=pos&&pos<=size());
		int node=this->leaf(x);
		auto [l,r]=this->split(root,pos);
		root=this->join(this->join(l,node),r);
	}

	void erase(int pos){
		auto p=isolate(pos,pos);
		this->release(p.mid);
		root=this->join(p.left,p.right);
	}

	void set(int pos,const Info &x){
		assert(Base<=pos&&pos-Base<size());
		if constexpr(is_splay){
			root=this->kth(root,pos-Base);
			this->a[root].value=x;
			this->pull(root);
			return;
		}
		auto p=isolate(pos,pos);
		this->push(p.mid);
		this->a[p.mid].value=x;
		this->pull(p.mid);
		restore(p);
	}

	Info query(int l,int r){
		if(l>r) return Info();
		if(l==Base&&r-Base==size()-1) return all();
		assert(Base<=l&&r-Base<size());
		if constexpr(!is_splay) return this->query_range(root,l-Base,r-Base);
		auto p=isolate(l,r);
		Info result=this->a[p.mid].sum;
		restore(p);
		return result;
	}

	void apply(int l,int r,const Tag &tag){
		if(l>r) return;
		auto p=isolate(l,r);
		this->apply_node(p.mid,tag);
		restore(p);
	}

	void reverse(int l,int r){
		if(l>r) return;
		auto p=isolate(l,r);
		this->reverse_node(p.mid);
		restore(p);
	}
};
} // 命名空间 dynamic_detail

// 两种文艺平衡树的闭区间从 Base 编号。输入和 values() 都只含实际元素。
// 建树 O(n)，FHQ 每次操作期望 O(log n)，
// Splay 每次操作均摊 O(log n)。两者均迭代分裂与合并，回收删除的节点。
template<class Info,class Tag,int Base=0>
using FHQTreap=dynamic_detail::Sequence<Info,Tag,dynamic_detail::TreapEngine<Info,Tag>,Base>;
template<class Info,class Tag,int Base=0>
using Splay=dynamic_detail::Sequence<Info,Tag,dynamic_detail::SplayEngine<Info,Tag>,Base>;

// LCT 管理固定编号 Base..Base+n-1 的森林，每个点存一个 Info。初始无边；沿 u->v 方向查询。
// query_path/apply_path 要求已经连通。link 遇到环返回 false，cut 遇到非直接相连的点返回 false。
// makeroot 会翻转根路径。用于普通点权时，单个顶点的信息应在 reverse() 后保持相同。
// 所有树操作均摊 O(log n)，无递归。
template<class Info,class Tag,int Base=0>
class LinkCutTree:private dynamic_detail::SplayEngine<Info,Tag>{
	static_assert(Base==0||Base==1);
	using Engine=dynamic_detail::SplayEngine<Info,Tag>;
	using Engine::a;
	using Engine::pull;
	using Engine::push;
	using Engine::splay;

	int id(int v) const{
		assert(Base<=v&&v-Base<int(a.size())-1);
		return v-Base+1;
	}

	void access(int x){
		int last=0;
		for(int u=x;u;u=a[u].parent){
			splay(u);
			a[u].ch[1]=last;
			pull(u);
			last=u;
		}
		if(last!=x) splay(x);
	}

	void expose(int u,int v){
		makeroot(u);
		access(id(v));
	}

public:
	explicit LinkCutTree(const std::vector<Info> &values){
		a.reserve(values.size()+1);
		for(const auto &v:values) this->make(v);
	}

	explicit LinkCutTree(int n){
		assert(n>=0);
		a.reserve(std::size_t(n)+1);
		for(int i=0;i<n;++i) this->make(Info());
	}

	void makeroot(int u){
		int x=id(u);
		access(x);
		this->reverse_node(x);
	}

	int find_root(int u){
		int x=id(u);
		access(x);
		push(x);
		while(a[x].ch[0]){
			x=a[x].ch[0];
			push(x);
		}
		this->splay_clean(x);
		return x-1+Base;
	}

	bool connected(int u,int v){
		if(u==v) return true;
		int x=id(u);
		access(x);
		access(id(v));
		// 不连通时第二次访问不会影响 x。连通时只有 v 同时没有实父和虚父。
		return a[x].parent!=0;
	}

	bool link(int u,int v){
		if(connected(u,v)) return false;
		// connected 已经把 u 到根的路径暴露出来。
		this->reverse_node(id(u));
		a[id(u)].parent=id(v);
		return true;
	}

	bool cut(int u,int v){
		if(u==v) return false;
		int x=id(u),y=id(v);
		expose(u,v);
		if(a[y].ch[0]!=x||a[x].ch[1]) return false;
		a[y].ch[0]=0;
		a[x].parent=0;
		pull(y);
		return true;
	}

	void set(int u,const Info &value){
		int x=id(u);
		access(x);
		a[x].value=value;
		pull(x);
	}

	Info get(int u){
		int x=id(u);
		access(x);
		return a[x].value;
	}

	Info query_path(int u,int v){
		expose(u,v);
		return a[id(v)].sum;
	}

	// 路径按 u 到 v 排列，k 从 Base 数。两点须连通。
	int kth_on_path(int u,int v,int k){
		expose(u,v);
		k-=Base;
		assert(0<=k&&k<a[id(v)].size);
		return this->kth(id(v),k)-1+Base;
	}

	void apply_path(int u,int v,const Tag &tag){
		expose(u,v);
		this->apply_node(id(v),tag);
	}
};
} // 命名空间 cp

/* 三种结构的最小用例：区间加与区间和。
struct Add {
    long long d = 0;
    void apply(const Add& t) { d += t.d; }
};
struct Sum {
    long long sum = 0; int len = 0;
    friend Sum operator+(const Sum& a,const Sum& b) { return {a.sum+b.sum,a.len+b.len}; }
    void apply(const Add& t) { sum += t.d*len; }
    void reverse() {} // 翻转不影响区间和
};
void example() {
    std::vector<Sum> a{{2,1},{5,1}};
    cp::FHQTreap<Sum,Add> seq(a); seq.reverse(0,1); assert(seq.query(0,0).sum == 5);
    cp::Splay<Sum,Add> s(a); s.apply(0,1,{3}); assert(s.query(0,1).sum == 13);
    cp::LinkCutTree<Sum,Add> f(a); f.link(0,1); assert(f.query_path(1,0).sum == 7);
}
*/

#endif
