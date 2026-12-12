// 已内嵌 generic/algebra.hpp generic/dsu.hpp generic/divide-fold.hpp generic/dynamic-tree.hpp generic/fold-queue.hpp generic/group-range.hpp generic/tree-dp.hpp generic/semiring.hpp generic/shortest-path.hpp sequence/all.hpp
#include<bits/stdc++.h>

#ifndef OTOMACHI_GENERIC_BASIC_HPP
#define OTOMACHI_GENERIC_BASIC_HPP

namespace cp{
namespace algebra_detail{
template<class G,class=void>
struct has_plus:std::false_type{};

template<class G>
struct has_plus<G,std::void_t<decltype(std::declval<const G &>()+std::declval<const G &>())>>:std::true_type{};

template<class G,class=void>
struct has_plus_assign:std::false_type{};

template<class G>
struct has_plus_assign<G,std::void_t<decltype(std::declval<G &>()+=std::declval<const G &>())>>:std::true_type{};

template<class G,class=void>
struct has_minus:std::false_type{};

template<class G>
struct has_minus<G,std::void_t<decltype(std::declval<const G &>()-std::declval<const G &>())>>:std::true_type{};

template<class G,class=void>
struct has_minus_assign:std::false_type{};

template<class G>
struct has_minus_assign<G,std::void_t<decltype(std::declval<G &>()-=std::declval<const G &>())>>:std::true_type{};
} // 命名空间 algebra_detail

// 外部 Group 用 + 或 += 实现合并，用二元 -、-= 或一元 - 实现群差。
template<class G>
G group_add(const G &a,const G &b){
	if constexpr(algebra_detail::has_plus<G>::value)
		return a+b;
	else{
		G out=a;
		out+=b;
		return out;
	}
}

template<class G>
void group_accumulate(G &a,const G &b){
	if constexpr(algebra_detail::has_plus_assign<G>::value)
		a+=b;
	else
		a=a+b;
}

template<class G>
G group_sub(const G &a,const G &b){
	if constexpr(algebra_detail::has_minus<G>::value)
		return a-b;
	else if constexpr(algebra_detail::has_minus_assign<G>::value){
		G out=a;
		out-=b;
		return out;
	} else
		return group_add(a,-b);
}

// 下列群统一用 + 表示群运算，用 - 表示右乘逆元；默认构造得到单位元。
// 例：AddGroup<long long> a{3}, b{5}; (a+b).value == 8。
template<class T>
struct AddGroup{
	T value{};

	AddGroup &operator+=(const AddGroup &b){return *this=*this+b;}

	AddGroup &operator-=(const AddGroup &b){return *this=*this-b;}

	friend AddGroup operator+(const AddGroup &a,const AddGroup &b){return {a.value+b.value};}

	friend AddGroup operator-(const AddGroup &a,const AddGroup &b){return {a.value-b.value};}

	friend bool operator==(const AddGroup &a,const AddGroup &b){return a.value==b.value;}
};

// XorGroup<unsigned>{5} + XorGroup<unsigned>{3} 得到 6；每个元素都是自己的逆元。
template<class T>
struct XorGroup{
	T value{};

	XorGroup &operator+=(XorGroup b){return *this=*this+b;}

	XorGroup &operator-=(XorGroup b){return *this=*this-b;}

	friend XorGroup operator+(XorGroup a,XorGroup b){return {static_cast<T>(a.value^b.value)};}

	friend XorGroup operator-(XorGroup a,XorGroup b){return a+b;}

	friend bool operator==(XorGroup a,XorGroup b){return a.value==b.value;}
};

// 模群、直积群与置换群见 groups.hpp，区间信息见 monoid.hpp。
} // 命名空间 cp

#endif

#ifndef OTOMACHI_GENERIC_GROUPS_HPP
#define OTOMACHI_GENERIC_GROUPS_HPP

namespace cp{
namespace algebra_detail{
template<int Mod>
int norm(long long x){
	static_assert(Mod>=2,"modulus must be at least 2");
	x%=Mod;
	return static_cast<int>(x<0?x+Mod:x);
}

// x 与 Mod 互质，Mod 为正 int。欧几里得的中间系数积用 long long。
template<int Mod>
int inverse(int x){
	long long a=Mod,b=x,u=0,v=1;
	while(b){
		long long q=a/b;
		long long rem=a%b,next=u-q*v;
		a=b;
		b=rem;
		u=v;
		v=next;
	}
	return static_cast<int>(u<0?u+Mod:u);
}
} // 命名空间 algebra_detail

// ModAddGroup<7>{-1} + ModAddGroup<7>{3} 得到 2。
template<int Mod>
class ModAddGroup{
	static_assert(Mod>=2,"modulus must be at least 2");
	int x_=0;

public:
	ModAddGroup()=default;

	explicit ModAddGroup(long long x):x_(algebra_detail::norm<Mod>(x)){}

	int value() const{return x_;}

	ModAddGroup &operator+=(ModAddGroup b){
		unsigned s=unsigned(x_)+unsigned(b.x_);
		x_=int(s>=Mod?s-Mod:s);
		return *this;
	}

	ModAddGroup &operator-=(ModAddGroup b){
		x_-=b.x_;
		if(x_<0) x_+=Mod;
		return *this;
	}

	friend ModAddGroup operator+(ModAddGroup a,ModAddGroup b){return a+=b;}

	friend ModAddGroup operator-(ModAddGroup a,ModAddGroup b){return a-=b;}

	friend bool operator==(ModAddGroup a,ModAddGroup b){return a.x_==b.x_;}
};

// 模乘群 (Z/mZ)^*，m 可以是合数。ModMulGroup<10>{3} + ModMulGroup<10>{7} 得到 1。
template<int Mod>
class ModMulGroup{
	static_assert(Mod>=2,"modulus must be at least 2");
	int x_=1;

	static ModMulGroup unit(int x){
		ModMulGroup g;
		g.x_=x;
		return g;
	}

public:
	ModMulGroup()=default;

	explicit ModMulGroup(long long x):x_(algebra_detail::norm<Mod>(x)){
		if(std::gcd(x_,Mod)!=1) throw std::invalid_argument("residue is not a unit");
	}

	int value() const{return x_;}

	ModMulGroup &operator+=(ModMulGroup b){return *this=*this+b;}

	ModMulGroup &operator-=(ModMulGroup b){return *this=*this-b;}

	friend ModMulGroup operator+(ModMulGroup a,ModMulGroup b){return unit(1LL*a.x_*b.x_%Mod);}

	friend ModMulGroup operator-(ModMulGroup a,ModMulGroup b){return a+unit(algebra_detail::inverse<Mod>(b.x_));}

	friend bool operator==(ModMulGroup a,ModMulGroup b){return a.x_==b.x_;}
};

// 直积：ProductGroup<AddGroup<int>,XorGroup<unsigned>> x{{3},{7}}。
template<class A,class B>
struct ProductGroup{
	A first{};
	B second{};

	ProductGroup &operator+=(const ProductGroup &b){
		group_accumulate(first,b.first);
		group_accumulate(second,b.second);
		return *this;
	}

	ProductGroup &operator-=(const ProductGroup &b){return *this=*this-b;}

	friend ProductGroup operator+(const ProductGroup &a,const ProductGroup &b){
		return {group_add(a.first,b.first),group_add(a.second,b.second)};
	}

	friend ProductGroup operator-(const ProductGroup &a,const ProductGroup &b){
		return {group_sub(a.first,b.first),group_sub(a.second,b.second)};
	}

	friend bool operator==(const ProductGroup &a,const ProductGroup &b){
		return a.first==b.first&&a.second==b.second;
	}
};

// 置换群 S_N：p+q 表示先做 p 再做 q，O(N)。可用于有序路径、线段树。
// image 紧凑存 N 项，p[i] 的下标和取值均从 Base 开始。N>=3 时群非交换。
// PermutationGroup<3> p({1,2,0}); PermutationGroup<3,1> q({2,3,1}); // p[0]==1，q[1]==2
template<std::size_t N,int Base=0>
struct PermutationGroup{
	static_assert((Base==0||Base==1)&&N<=INT_MAX);
	std::array<int,N> image;

private:
	// 复合与求逆会完整写入映射，省去先构造单位排列的遍历。
	struct Uninitialized{};
	explicit PermutationGroup(Uninitialized){}

public:
	PermutationGroup(){std::iota(image.begin(),image.end(),unsigned(Base));}

	explicit PermutationGroup(std::array<int,N> p):image(p){
		std::array<bool,N> seen{};
		for(int x:p){
			if(x<Base||static_cast<std::size_t>(x-Base)>=N||seen[x-Base])
				throw std::invalid_argument("invalid permutation");
			seen[x-Base]=true;
		}
	}

	int operator[](int i) const{
		assert(i>=Base&&static_cast<std::size_t>(i-Base)<N);
		return image[i-Base];
	}

	friend PermutationGroup operator+(const PermutationGroup &p,const PermutationGroup &q){
		PermutationGroup r(Uninitialized{});
		for(std::size_t i=0;i<N;++i) r.image[i]=q.image[p.image[i]-Base];
		return r;
	}

	PermutationGroup inverse() const{
		PermutationGroup r(Uninitialized{});
		for(std::size_t i=0;i<N;++i) r.image[image[i]-Base]=static_cast<int>(i)+Base;
		return r;
	}

	PermutationGroup &operator+=(const PermutationGroup &q){return *this=*this+q;}

	PermutationGroup &operator-=(const PermutationGroup &q){return *this=*this-q;}

	friend PermutationGroup operator-(const PermutationGroup &p,const PermutationGroup &q){return p+q.inverse();}

	friend bool operator==(const PermutationGroup &p,const PermutationGroup &q){return p.image==q.image;}
};
} // 命名空间 cp

#endif

#ifndef OTOMACHI_GENERIC_MONOID_HPP
#define OTOMACHI_GENERIC_MONOID_HPP

namespace cp{
// 常见幺半群。例：MinInfo<int>{3}+MinInfo<int>{5} 得到 3；
// MaxInfo<int>{3}+MaxInfo<int>{5} 得到 5；GcdInfo<unsigned>{12}+GcdInfo<unsigned>{18} 得到 6。
// GcdInfo、LcmInfo 使用非负数；LcmInfo<unsigned>{4}+LcmInfo<unsigned>{6} 得到 12，结果须能由 T 表示。
// BitAndInfo<unsigned>{3}+BitAndInfo<unsigned>{5} 得到 1，BitOrInfo 对同一输入得到 7。
namespace algebra_detail{
template<class T>
struct Minimum{
	static T identity(){
		if constexpr(std::numeric_limits<T>::has_infinity)
			return std::numeric_limits<T>::infinity();
		else
			return std::numeric_limits<T>::max();
	}

	static T combine(T a,T b){return std::min(a,b);}
};

template<class T>
struct Maximum{
	static T identity(){
		if constexpr(std::numeric_limits<T>::has_infinity)
			return -std::numeric_limits<T>::infinity();
		else
			return std::numeric_limits<T>::lowest();
	}

	static T combine(T a,T b){return std::max(a,b);}
};

template<class T>
struct Gcd{
	static T identity(){return T(0);}

	static T combine(T a,T b){return std::gcd(a,b);}
};

template<class T>
struct Lcm{
	static T identity(){return T(1);}

	static T combine(T a,T b){return std::lcm(a,b);}
};

template<class T>
struct BitsAnd{
	static T identity(){return static_cast<T>(~T(0));}

	static T combine(T a,T b){return static_cast<T>(a&b);}
};

template<class T>
struct BitsOr{
	static T identity(){return T(0);}

	static T combine(T a,T b){return static_cast<T>(a|b);}
};
} // 命名空间 algebra_detail

template<class T,class Op>
struct MonoidValue{
	T value=Op::identity();

	friend MonoidValue operator+(const MonoidValue &a,const MonoidValue &b){return {Op::combine(a.value,b.value)};}
};
template<class T>
using MinInfo=MonoidValue<T,algebra_detail::Minimum<T>>;
template<class T>
using MaxInfo=MonoidValue<T,algebra_detail::Maximum<T>>;
template<class T>
using GcdInfo=MonoidValue<T,algebra_detail::Gcd<T>>;
template<class T>
using LcmInfo=MonoidValue<T,algebra_detail::Lcm<T>>;
template<class T>
using BitAndInfo=MonoidValue<T,algebra_detail::BitsAnd<T>>;
template<class T>
using BitOrInfo=MonoidValue<T,algebra_detail::BitsOr<T>>;

// 非空最大子段和。单位元是空区间，全负数组的答案是最大元素。
// MaxSubarrayInfo<int> a(-5),b(2); (a+b).best == 2。
template<class T>
struct MaxSubarrayInfo{
	bool empty=true;
	T sum{},prefix{},suffix{},best{};
	MaxSubarrayInfo()=default;

	explicit MaxSubarrayInfo(T v):empty(false),sum(v),prefix(v),suffix(v),best(v){}

	friend MaxSubarrayInfo operator+(const MaxSubarrayInfo &a,const MaxSubarrayInfo &b){
		if(a.empty) return b;
		if(b.empty) return a;
		MaxSubarrayInfo c;
		c.empty=false;
		c.sum=a.sum+b.sum;
		c.prefix=std::max(a.prefix,a.sum+b.prefix);
		c.suffix=std::max(b.suffix,a.suffix+b.sum);
		c.best=std::max({a.best,b.best,a.suffix+b.prefix});
		return c;
	}

	void reverse(){std::swap(prefix,suffix);}
};

// x <- mul*x+add。先应用已有标记，再应用传入标记，单位标记为 (1,0)。
// AffineTag<int> t{2,3}; t.apply({4,5}); 此时 t 为 (8,17)。
template<class T>
struct AffineTag{
	T mul=T(1),add=T(0);

	void apply(const AffineTag &t){
		add=t.mul*add+t.add;
		mul=t.mul*mul;
	}
};

// RangeSumInfo<int> leaf(0) 是一个值为零的点，默认构造则是长度为零的区间。
template<class T>
struct RangeSumInfo{
	T sum{};
	int length=0;
	RangeSumInfo()=default;

	explicit RangeSumInfo(T x):sum(x),length(1){}

	friend RangeSumInfo operator+(const RangeSumInfo &a,const RangeSumInfo &b){
		RangeSumInfo c;
		c.sum=a.sum+b.sum;
		c.length=a.length+b.length;
		return c;
	}

	void apply(const AffineTag<T> &t){sum=t.mul*sum+t.add*T(length);}

	void reverse(){}
};
} // 命名空间 cp

#endif

#ifndef OTOMACHI_GENERIC_ALGEBRA_HPP
#define OTOMACHI_GENERIC_ALGEBRA_HPP

#endif

#ifndef OTOMACHI_GENERIC_DSU_HPP
#define OTOMACHI_GENERIC_DSU_HPP

namespace cp{
// 模板末参 Base 为 0 或 1。初值为紧凑数组，find 返回的代表元沿用外部点号。
// merge(other) 把 other 吸收进当前 Info，并由用户更新 size。other 此后不再被查询。
// struct Bag { int size=1; long long sum=0;
//     void merge(Bag& b) { size+=b.size; sum+=b.sum; } };
// MergeDSU<Bag> d(std::vector<Bag>{{1,3},{1,8}}); d.merge(0,1); // d.info(1).sum == 11
template<class Info,int Base=0>
class MergeDSU{
	static_assert(Base==0||Base==1);
	std::vector<int> parent_;
	std::vector<Info> data_;
	int components_;

public:
	explicit MergeDSU(std::vector<Info> items)
	    :parent_(items.size()),data_(std::move(items)),components_(int(data_.size())){
		std::iota(parent_.begin(),parent_.end(),0);
	}

	explicit MergeDSU(int n):MergeDSU(std::vector<Info>(n)){}

	int find(int x){
		x-=Base;
		assert(0<=x&&x<int(parent_.size()));
		int p=parent_[x];
		while(p!=parent_[p]){
			x=parent_[x]=parent_[p];
			p=parent_[x];
		}
		return p+Base;
	}

	bool merge(int u,int v){
		u=find(u)-Base;
		v=find(v)-Base;
		if(u==v) return false;
		if(data_[u].size<data_[v].size) std::swap(u,v);
		data_[u].merge(data_[v]);
		parent_[v]=u;
		--components_;
		return true;
	}

	const Info &info(int u){return data_[find(u)-Base];}

	bool same(int u,int v){return find(u)==find(v);}

	int components() const{return components_;}
};

// 维护约束 value[v]-value[u]=w。diff(u,v) 返回该差值，尚未连通时为 nullopt。
// PotentialDSU<long long> d(3); d.merge(0,1,5); d.merge(1,2,-2); // *d.diff(0,2)==3
// merge 区分新增、冗余、一致性冲突。只有检查已有约束需要比较群元素，可传自定义 Eq。
enum class ConstraintResult{joined,consistent,conflict};

template<class Group,class Eq=std::equal_to<Group>,int Base=0>
class PotentialDSU{
	static_assert(Base==0||Base==1);
	std::vector<int> parent_;  // 根存负的集合大小
	std::vector<Group> delta_; // value[u]-value[parent[u]]
	Eq eq_;

	void join_roots(int a,int b,Group delta){
		if(parent_[a]>parent_[b]){
			std::swap(a,b);
			delta=group_sub(Group{},delta);
		}
		parent_[a]+=parent_[b];
		parent_[b]=a;
		delta_[b]=std::move(delta);
	}

	// 按大小合并保证旧路径深度至多 O(log n)，压缩后均摊 O(alpha(n)) 次群运算。
	int root_of(int u){
		assert(0<=u&&u<int(parent_.size()));
		int p=parent_[u];
		if(p<0) return u;
		if(parent_[p]<0) return p;
		int root=root_of(p);
		group_accumulate(delta_[u],delta_[p]);
		parent_[u]=root;
		return root;
	}

public:
	explicit PotentialDSU(int n,Eq eq={}):parent_(n,-1),delta_(n),eq_(std::move(eq)){}

	int find(int u){return root_of(u-Base)+Base;}
	int size(int u){return -parent_[root_of(u-Base)];}

	bool same(int u,int v){return find(u)==find(v);}

	std::optional<Group> diff(int u,int v){
		u-=Base;
		v-=Base;
		int a=root_of(u),b=root_of(v);
		if(a!=b) return std::nullopt;
		return group_sub(delta_[v],delta_[u]);
	}

	// 只连接不同的分量；已经连通返回 false。这个入口不需要 Group 支持 ==。
	bool link(int u,int v,const Group &w){
		u-=Base;
		v-=Base;
		int a=root_of(u),b=root_of(v);
		if(a==b) return false;
		join_roots(a,b,group_sub(group_add(delta_[u],w),delta_[v]));
		return true;
	}

	ConstraintResult merge(int u,int v,const Group &w){
		u-=Base;
		v-=Base;
		int a=root_of(u),b=root_of(v);
		if(a==b)
			return eq_(group_sub(delta_[v],delta_[u]),w)?ConstraintResult::consistent:ConstraintResult::conflict;
		join_roots(a,b,group_sub(group_add(delta_[u],w),delta_[v]));
		return ConstraintResult::joined;
	}
};

// 树上小并大。parent 用 -1 表示根；允许森林。数组各给 n 项，点号和回调从 base 开始。初始每个点一个 Info。
// 回调时 info 是 u 的整棵子树；需要保存的答案请在回调中取出。工作袋允许只移动。
// subtree_merge(std::vector<int>{-1,0},std::vector<Bag>{{1,3},{1,8}},
//               [&](int u,const Bag& bag){ ans[u]=bag.sum; });
template<class Info,class Visit>
void subtree_merge(const std::vector<int> &parent,std::vector<Info> bags,Visit visit,int base=0){
	assert(base==0||base==1);
	int n=static_cast<int>(parent.size());
	assert(static_cast<int>(bags.size())==n);
	std::vector<int> pending(n),ready;
	ready.reserve(n);
	for(int p:parent)
		if(p!=-1){
			assert(p>=base&&p-base<n);
			++pending[p-base];
		}
	for(int u=0;u<n;++u)
		if(!pending[u]) ready.push_back(u);
	for(std::size_t i=0;i<ready.size();++i){
		int u=ready[i],p=parent[u];
		visit(u+base,std::as_const(bags[u]));
		if(p==-1) continue;
		p-=base;
		if(bags[p].size<bags[u].size) std::swap(bags[p],bags[u]);
		bags[p].merge(bags[u]);
		if(!--pending[p]) ready.push_back(p);
	}
	if(static_cast<int>(ready.size())!=n) throw std::invalid_argument("subtree_merge: cyclic parents");
}
} // 命名空间 cp

#endif

#ifndef OTOMACHI_GENERIC_DIVIDE_FOLD_HPP
#define OTOMACHI_GENERIC_DIVIDE_FOLD_HPP

namespace cp{
// 左闭右闭 [l,r]，空区间返回 Info{}。每个叶子执行一次 leaf(i)，始终按左 + 右合并。
// auto sum=divide_fold(0,3,[](int i){ return i*i; }); // 0+1+4+9=14
// 栈深 O(log n)，分治时可用 lambda 捕获题目数据。
// 可指定结合运算和单位元，例如 divide_fold(0,3,leaf,std::multiplies<int>{},1)。
template<class Leaf,class Op=std::plus<>,class Info=std::decay_t<std::invoke_result_t<Leaf &,int &>>>
Info divide_fold(int l,int r,Leaf &&leaf,Op op={},Info identity={}){
	if(l>r) return identity;
	auto rec=[&](auto &&self,int lo,int hi) -> Info{
		if(lo==hi) return leaf(lo);
		if(lo+1==hi){
			Info left=leaf(lo);
			return op(std::move(left),Info(leaf(hi)));
		}
		int mid=int(lo+(static_cast<long long>(hi)-lo)/2);
		Info left=self(self,lo,mid);
		return op(std::move(left),self(self,mid+1,hi));
	};
	return rec(rec,l,r);
}
} // 命名空间 cp

#endif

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

#ifndef OTOMACHI_GENERIC_FOLD_QUEUE_HPP
#define OTOMACHI_GENERIC_FOLD_QUEUE_HPP

namespace cp{
// 双栈维护队列从前到后的聚合。Info{} 是单位元，+ 只需满足结合律。
// FoldQueue<std::string> q; q.push("ab"); q.push("c"); q.pop(); assert(q.fold()=="c");
// push、pop 均摊 O(1) 次合并，fold 最多合并一次，另计 Info 自身运算与存储成本。
template<class Info>
class FoldQueue{
	// 入队栈直到整体倒出前都不会弹栈，只需保留一份总聚合。
	std::vector<Info> incoming;
	std::optional<Info> prefix;
	std::vector<Info> outgoing;

public:
	int size() const{return int(incoming.size()+outgoing.size());}

	bool empty() const{return incoming.empty()&&outgoing.empty();}

	void push(Info value){
		Info next=incoming.empty()?value:*prefix+value;
		incoming.push_back(std::move(value));
		prefix.emplace(std::move(next));
	}

	void pop(){
		assert(!empty());
		if(!outgoing.empty()){
			outgoing.pop_back();
			return;
		}
		// 首元素本次即删除。其余元素倒序转移，保留每个后缀的有序聚合。
		outgoing.reserve(incoming.size()-1);
		while(incoming.size()>1){
			if(outgoing.empty())
				outgoing.push_back(std::move(incoming.back()));
			else
				outgoing.push_back(incoming.back()+outgoing.back());
			incoming.pop_back();
		}
		incoming.pop_back();
		prefix.reset();
	}

	Info fold() const{
		if(outgoing.empty()) return incoming.empty()?Info{}:*prefix;
		if(incoming.empty()) return outgoing.back();
		return outgoing.back()+*prefix;
	}
};
} // 命名空间 cp

#endif

#ifndef OTOMACHI_GENERIC_GROUP_RANGE_HPP
#define OTOMACHI_GENERIC_GROUP_RANGE_HPP

namespace cp{
// 模板末参 Base 可取 0 或 1。输入数组不补占位，单点、区间、回调与查找结果按 Base 编号。
// 阿贝尔群的静态前缀和。Group{} 为单位元；prefix(Base-1) 和空区间均返回单位元。
// cp::PrefixSum<int> ps(std::vector<int>{4,-1,3}); int s=ps.query(1,2); // 2
template<class Group,int Base=0>
class PrefixSum{
	static_assert(Base==0||Base==1);
	std::vector<Group> sums;

public:
	explicit PrefixSum(const std::vector<Group> &data={}):sums(data.size()+1){
		assert(data.size()<=INT_MAX);
		for(std::size_t i=0;i<data.size();++i) sums[i+1]=group_add(sums[i],data[i]);
	}

	int size() const{return static_cast<int>(sums.size()-1);}

	Group prefix(int r) const{
		r-=Base;
		assert(-1<=r&&r<size());
		return sums[r+1];
	}

	Group query(int l,int r) const{
		l-=Base;
		r-=Base;
		assert(0<=l&&l<=size()&&l-1<=r&&r<size());
		return group_sub(sums[r+1],sums[l]);
	}
};

// 阿贝尔群的树状数组。O(n) 建树；单点加、闭区间查询及区间内谓词二分均 O(log n)。
// cp::Fenwick<int> fw(std::vector<int>{2,1,3}); fw.add(1,2);
// int i=fw.find_last(0,2,[](int suffix){return suffix>=5;}); // 1，后缀和为 6
template<class Group,int Base=0>
class Fenwick{
	static_assert(Base==0||Base==1);
	std::vector<Group> tree;

	static std::size_t lowbit(std::size_t i){return i&-i;}

	Group prefix_count(std::size_t k) const{
		Group s{};
		for(;k;k-=lowbit(k)) group_accumulate(s,tree[k]);
		return s;
	}

	// 返回最大的合格前缀长度。调用方保证 accept 在 [1,limit] 上先真后假。
	template<class Accept>
	int lift(int limit,Accept accept) const{
		if(!limit) return 0;
		unsigned hi=limit,k=0;
		unsigned step=1u<<(31-__builtin_clz(hi));
		Group prefix{};
		for(;step;step/=2){
			unsigned j=k+step;
			if(j>hi) continue;
			Group next=group_add(prefix,tree[j]);
			bool ok=accept(static_cast<int>(j),next);
			if constexpr(std::is_arithmetic_v<Group>){
				k=ok?j:k;
				prefix=ok?next:prefix;
			} else if(ok){
				k=j;
				prefix=std::move(next);
			}
		}
		return static_cast<int>(k);
	}

	void check(int l,int r) const{
		assert(0<=l&&l<=size()&&l-1<=r&&r<size());
		(void)l;
		(void)r;
	}

public:
	explicit Fenwick(int n=0){
		assert(n>=0);
		tree.resize(static_cast<std::size_t>(n)+1);
	}

	template<class Leaf>
	Fenwick(int n,Leaf &&leaf):Fenwick(n){
		for(std::size_t i=1;i<tree.size();++i){
			const Group &value=leaf(int(i-1)+Base);
			group_accumulate(tree[i],value);
			std::size_t parent=i+lowbit(i);
			if(parent<tree.size()) group_accumulate(tree[parent],tree[i]);
		}
	}

	explicit Fenwick(const std::vector<Group> &data)
	    :Fenwick(int(data.size()),[&](int i) -> decltype(auto){return data[i-Base];}){}

	int size() const{return static_cast<int>(tree.size()-1);}

	void add(int p,const Group &delta){
		p-=Base;
		assert(0<=p&&p<size());
		for(std::size_t i=static_cast<std::size_t>(p)+1;i<tree.size();i+=lowbit(i))
			group_accumulate(tree[i],delta);
	}

	Group prefix(int r) const{
		r-=Base;
		assert(-1<=r&&r<size());
		return prefix_count(r+1);
	}

	Group query(int l,int r) const{
		l-=Base;
		r-=Base;
		check(l,r);
		// 两个前缀在树上的公共祖先全部抵消，短区间可以提前停下。
		std::size_t left_end=l,right_end=r+1;
		Group left{},right{};
		while(right_end>left_end){
			group_accumulate(right,tree[right_end]);
			right_end-=lowbit(right_end);
		}
		while(left_end>right_end){
			group_accumulate(left,tree[left_end]);
			left_end-=lowbit(left_end);
		}
		return group_sub(right,left);
	}

	// 与 SegTree 相同，pred 沿查询方向扩展时只能由假变真，搜索失败返回 -1。
	template<class Pred>
	int find_first(int l,int r,Pred &&pred) const{
		l-=Base;
		r-=Base;
		check(l,r);
		if(l>r) return -1;
		Group before=prefix_count(l);
		int skipped=lift(r+1,[&](int k,const Group &s){return k<=l||!pred(group_sub(s,before));});
		return skipped<=r?skipped+Base:-1;
	}

	template<class Pred>
	int find_last(int l,int r,Pred &&pred) const{
		l-=Base;
		r-=Base;
		check(l,r);
		if(l>r) return -1;
		Group end=prefix_count(r+1);
		if(!pred(group_sub(end,prefix_count(l)))) return -1;
		return Base+lift(r,[&](int k,const Group &s){return k<=l||pred(group_sub(end,s));});
	}
};

// 闭区间加、区间和。Scale(x,k) 表示 k 个 x 相加，默认使用 x*k。
// cp::RangeFenwick<long long> f(5); f.add(1,3,2); f.query(2,4)==4。
// 差分 d 与一阶矩 i*d[i] 一起存放，每次只遍历一条路径。建表 O(n)。
template<class Group,class Scale=std::multiplies<>,int Base=0>
class RangeFenwick{
	static_assert(Base==0||Base==1);
	Scale scale;

	struct Moment{
		Group delta{},weighted{};

		Moment &operator+=(const Moment &b){
			group_accumulate(delta,b.delta);
			group_accumulate(weighted,b.weighted);
			return *this;
		}
	};

	Fenwick<Moment> tree;

	void change(int i,const Group &x){tree.add(i,{x,scale(x,i)});}

public:
	explicit RangeFenwick(int n=0,Scale op={}):scale(std::move(op)),tree(n){}

	explicit RangeFenwick(const std::vector<Group> &a,Scale op={})
	    :scale(std::move(op)),tree(int(a.size()),[&](int i){
		      if(!i) return Moment{a[0],Group{}};
		      Group x=group_sub(a[i],a[i-1]);
		      return Moment{x,scale(x,i)};
	      }){}

	int size() const{return tree.size();}

	void add(int l,int r,const Group &x){
		l-=Base;
		r-=Base;
		assert(0<=l&&l<=size()&&l-1<=r&&r<size());
		if(l>r) return;
		change(l,x);
		if(r+1<size()) change(r+1,group_sub(Group{},x));
	}

	Group get(int i) const{
		i-=Base;
		assert(0<=i&&i<size());
		return tree.prefix(i).delta;
	}

	Group prefix(int r) const{
		r-=Base;
		// d[i] 贡献给 a[i..r] 的每一项，故贡献次数为 (r+1)-i。
		Moment m=tree.prefix(r);
		return group_sub(scale(m.delta,r+1),m.weighted);
	}

	Group query(int l,int r) const{
		assert(Base<=l&&l-Base<=size()&&l-1<=r&&r-Base<size());
		return group_sub(prefix(r),prefix(l-1));
	}
};
} // 命名空间 cp

#endif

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

#ifndef OTOMACHI_GENERIC_SEMIRING_HPP
#define OTOMACHI_GENERIC_SEMIRING_HPP

namespace cp{

// 半环元素 S{} 为加法单位元。S::one() 为乘法单位元。S 只需提供 + 和 *。
// 普通整数、浮点、ModInt 可直接作元素，此时用 S(1) 作乘法单位元。
namespace semiring_detail{
template<class S>
auto one(int) -> decltype(S::one()){
	return S::one();
}

template<class S>
S one(long){
	return S(1);
}
} // 命名空间 semiring_detail

// 四种预设示例：
// ArithmeticSemiring<int> a(2), b(3);          // (a*b+a).value == 8
// MinPlus<int> u(7), v(3);                     // (u+v).value == 3, (u*v).value == 10
// MaxPlus<int> p(-5), q(2);                    // (p+q).value == 2, (p*q).value == -3
// BooleanSemiring x(true), y(false);           // (x+y).value == true, (x*y).value == false
template<class T>
struct ArithmeticSemiring{
	T value{};
	ArithmeticSemiring()=default;

	explicit ArithmeticSemiring(T x):value(std::move(x)){}

	static ArithmeticSemiring one(){return ArithmeticSemiring(T(1));}

	friend ArithmeticSemiring operator+(const ArithmeticSemiring &a,const ArithmeticSemiring &b){
		return ArithmeticSemiring(a.value+b.value);
	}

	friend ArithmeticSemiring operator*(const ArithmeticSemiring &a,const ArithmeticSemiring &b){
		return ArithmeticSemiring(a.value*b.value);
	}
};

// MinPlus 以 max() 代表 +inf；MaxPlus 以 lowest() 代表 -inf。
// 有限数值和有限路径的中间权和都须可表示，且不与保留值相等。
template<class T,bool Minimize>
struct TropicalSemiring{
	static constexpr T unreachable(){
		return Minimize?std::numeric_limits<T>::max():std::numeric_limits<T>::lowest();
	}

	T value=unreachable();
	TropicalSemiring()=default;

	explicit TropicalSemiring(T x):value(x){}

	static TropicalSemiring one(){return TropicalSemiring(T(0));}

	friend TropicalSemiring operator+(TropicalSemiring a,TropicalSemiring b){
		return (Minimize?b.value<a.value:a.value<b.value)?b:a;
	}

	friend TropicalSemiring operator*(TropicalSemiring a,TropicalSemiring b){
		if(a.value==unreachable()||b.value==unreachable()) return {};
		return TropicalSemiring(a.value+b.value);
	}
};
template<class T>
using MinPlus=TropicalSemiring<T,true>;
template<class T>
using MaxPlus=TropicalSemiring<T,false>;

struct BooleanSemiring{
	bool value=false;
	BooleanSemiring()=default;

	explicit BooleanSemiring(bool x):value(x){}

	static BooleanSemiring one(){return BooleanSemiring(true);}

	friend BooleanSemiring operator+(BooleanSemiring a,BooleanSemiring b){
		return BooleanSemiring(a.value||b.value);
	}

	friend BooleanSemiring operator*(BooleanSemiring a,BooleanSemiring b){
		return BooleanSemiring(a.value&&b.value);
	}
};

// 行列编号从 Base 起算，apply 输入和返回的向量均为紧凑的 N 项。
// N 个状态，a[i][j] 表示 i 到 j 的转移；先走 A 再走 B 为 A*B。
// 默认构造为单位矩阵。zero() 构造全零矩阵，适合由允许的转移填写。
// 作为线段树 Info 时，A+B 表示先 A 后 B 的转移复合，与 A*B 相同。
// 每次乘法 O(N^3)，定长数组无堆分配；pow(e) 返回恰好复合 e 次的结果。
// 例：using M=cp::Transition<cp::MinPlus<int>,2>; auto step=M::zero();
// step[0][1]=cp::MinPlus<int>(3); step[1][0]=cp::MinPlus<int>(2);
// auto round_trip=step.pow(2)[0][0].value; // 5
// 动态 DP（加上 range.hpp）：cp::SegTree<M> st(std::vector<M>{step,step});
// st.set(1,M{}); auto cost=st.query(0,1)[0][1].value; // 3
template<class S,std::size_t N,int Base=0>
class Transition{
	static_assert(Base==0||Base==1);
	using Row=std::array<S,N>;
	std::array<Row,N> data_{};

	// 从 1 编号时只对外暴露行视图；内部乘法仍直接访问紧凑数组。
	template<class T>
	struct RowView{
		T *ptr;
		T &operator[](std::size_t j) const{
			assert(Base<=j&&j-Base<N);
			return ptr[j-Base];
		}
	};

	struct Zero{};

	explicit Transition(Zero){}

public:
	Transition(){
		for(std::size_t i=0;i<N;++i) data_[i][i]=semiring_detail::one<S>(0);
	}

	static Transition zero(){return Transition(Zero{});}

	decltype(auto) operator[](std::size_t i){
		if constexpr(Base==0)
			return (data_[i]);
		else{
			assert(Base<=i&&i-Base<N);
			return RowView<S>{data_[i-Base].data()};
		}
	}

	decltype(auto) operator[](std::size_t i) const{
		if constexpr(Base==0)
			return (data_[i]);
		else{
			assert(Base<=i&&i-Base<N);
			return RowView<const S>{data_[i-Base].data()};
		}
	}

	friend Transition operator*(const Transition &a,const Transition &b){
		Transition c=zero();
		for(std::size_t i=0;i<N;++i)
			for(std::size_t k=0;k<N;++k){
				// 不可达状态对整行没有贡献。小矩阵交给编译器展开。
				if constexpr(N>=8&&std::is_same_v<S,BooleanSemiring>)
					if(!a.data_[i][k].value) continue;
				for(std::size_t j=0;j<N;++j) c.data_[i][j]=c.data_[i][j]+a.data_[i][k]*b.data_[k][j];
			}
		return c;
	}

	friend Transition operator+(const Transition &a,const Transition &b){return a*b;}

	// 右乘列向量，O(N²)。例：auto next=step.apply({S(0), S(1)});
	Row apply(const Row &v) const{
		Row ans{};
		for(std::size_t i=0;i<N;++i)
			for(std::size_t j=0;j<N;++j) ans[i]=ans[i]+data_[i][j]*v[j];
		return ans;
	}

	// 直接计算 A^e v，避免为累积结果额外维护一个 N×N 矩阵。
	Row apply_pow(unsigned long long e,Row v) const{
		Transition base=*this;
		while(e){
			if(e&1) v=base.apply(v);
			e>>=1;
			if(e) base=base*base;
		}
		return v;
	}

	Transition pow(unsigned long long e) const{
		if(!e) return {};
		Transition base=*this;
		while(!(e&1)){
			base=base*base;
			e>>=1;
		}
		Transition ans=base;
		while(e>>=1){
			base=base*base;
			if(e&1) ans=ans*base;
		}
		return ans;
	}
};

} // 命名空间 cp

#endif

#ifndef OTOMACHI_GENERIC_SHORTEST_PATH_HPP
#define OTOMACHI_GENERIC_SHORTEST_PATH_HPP

namespace cp{

// adj[u] 可遍历，边 e 至少有 int to。传 g 时指定 g.base，传底层 g.adj 时统一用 0 起点。
// 邻接表和返回的逐点数组均长 n+base，默认 base=0。base=1 时下标 0 留空。
// Dist::zero() 是起点，Dist::inf() 严格大于全部有限标号。仅用 < 比较。
// extend(d,e) 须保序，等价的标号经同一条边后仍等价。默认调用 d.extend(e)。
// 以上条件保证每点只保留一个最佳标号即可。多个不可比的 Pareto 状态须拆点。
template<class W>
struct PathEdge{
	int to;
	W w;
};

// 常规加权距离。max() 留给不可达，所有参与松弛的有限路径权和须能用 T 表示。
template<class T>
struct AdditiveDist{
	T value;

	static AdditiveDist zero(){return {T(0)};}

	static AdditiveDist inf(){return {std::numeric_limits<T>::max()};}

	bool operator<(const AdditiveDist &o) const{return value<o.value;}

	template<class Edge>
	AdditiveDist extend(const Edge &e) const{
		return {T(value+e.w)};
	}
};

struct ExtendDistance{
	template<class D,class E>
	auto operator()(const D &d,const E &e) const{
		return d.extend(e);
	}
};

template<class Dist>
struct PathLabels{
	std::vector<Dist> dist;
	std::vector<int> parent;
	int source,base;

	PathLabels(int n,int s,int first=0)
	    :dist(n+first,Dist::inf()),parent(n+first,-1),source(s),base(first){
		assert((base==0||base==1)&&base<=s&&s<n+base);
		dist[s]=Dist::zero();
	}

	// 一条最优路径（含起终点）。不可达返回空序列。
	std::vector<int> path_to(int t) const{
		assert(base<=t&&t<(int)dist.size());
		if(!(dist[t]<Dist::inf())) return {};
		std::vector<int> path;
		for(int v=t;;v=parent[v]){
			path.push_back(v);
			if(v==source) break;
		}
		std::reverse(path.begin(),path.end());
		return path;
	}
};

// Dijkstra 要求 extend(d,e) 不优于 d。O((n+m)log(n+1))，只保存严格改善产生的前驱。
// 示例（下方函数也可沿用 g 和 D）：
// using D=cp::AdditiveDist<long long>;
// std::vector<std::vector<cp::PathEdge<int>>> g{{{1,0},{2,1}},{{2,1}},{}};
// auto d=cp::dijkstra<D>(g,0); // d.dist[2].value == 1
template<class Dist,class Adj,class Extend=ExtendDistance>
PathLabels<Dist> dijkstra(const Adj &adj,int s,Extend extend={},int base=0){
	int n=(int)adj.size();
	PathLabels<Dist> result(n-base,s,base);

	// 四叉堆只保存点号。原位降低键值，堆长至多为 n，大型 Dist 无需随堆交换。
	std::vector<int> heap,pos(n,-1);
	heap.reserve(n);
	auto put=[&](int i,int u){
		heap[i]=u;
		pos[u]=i;
	};
	auto decrease=[&](int v){
		int i=pos[v];
		if(i<0){
			i=int(heap.size());
			heap.push_back(v);
		}
		while(i){
			int p=(i-1)/4;
			if(!(result.dist[v]<result.dist[heap[p]])) break;
			put(i,heap[p]);
			i=p;
		}
		put(i,v);
	};
	decrease(s);
	while(!heap.empty()){
		int u=heap.front(),last=heap.back();
		heap.pop_back();
		if(!heap.empty()){
			int i=0;
			while(4ULL*i+1<heap.size()){
				int child=4*i+1;
				int end=int(std::min(heap.size(),std::size_t(child)+4));
				for(int j=child+1;j<end;++j)
					if(result.dist[heap[j]]<result.dist[heap[child]]) child=j;
				if(!(result.dist[heap[child]]<result.dist[last])) break;
				put(i,heap[child]);
				i=child;
			}
			put(i,last);
		}
		pos[u]=-1;
		for(const auto &e:adj[u]){
			int v=e.to;
			Dist cand=extend(result.dist[u],e);
			if(cand<result.dist[v]){
				assert(!(cand<result.dist[u]));
				result.dist[v]=std::move(cand);
				result.parent[v]=u;
				decrease(v);
			}
		}
	}
	return result;
}

// 使用默认转移时可直接传起点编号方式，如 dijkstra<D>(g,1,1)。
// 自定义转移时将 base 放在最后，如 dijkstra<D>(g,1,extend,1)。
template<class Dist,class Adj>
PathLabels<Dist> dijkstra(const Adj &adj,int s,int base){
	return dijkstra<Dist>(adj,s,ExtendDistance{},base);
}

// 0-1 BFS 按层从 deque 两端扩展，O(n+m)。cost01(e) 须返回 0 或 1。
// Dist 的次序须等同于累计 1 边数的次序（同层等价）。有次级优化目标时用 dijkstra。
// 例：auto d=cp::zero_one_bfs<D>(g,0,[](auto e){return e.w;}); // d.dist[2].value == 1
template<class Dist,class Adj,class Cost01,class Extend=ExtendDistance>
PathLabels<Dist> zero_one_bfs(const Adj &adj,int s,Cost01 cost01,Extend extend={},int base=0){
	int n=(int)adj.size();
	PathLabels<Dist> result(n-base,s,base);
	std::deque<int> q{s};
	std::vector<char> done(n);
	while(!q.empty()){
		int u=q.front();
		q.pop_front();
		if(done[u]) continue;
		done[u]=true;
		for(const auto &e:adj[u]){
			int v=e.to,cost=cost01(e);
			assert(cost==0||cost==1);
			Dist cand=extend(result.dist[u],e);
			if(cand<result.dist[v]){
				result.dist[v]=std::move(cand);
				result.parent[v]=u;
				if(cost)
					q.push_back(v);
				else
					q.push_front(v);
			}
		}
	}
	return result;
}

template<class Dist,class Adj,class Cost01>
PathLabels<Dist> zero_one_bfs(const Adj &adj,int s,Cost01 cost01,int base){
	return zero_one_bfs<Dist>(adj,s,std::move(cost01),ExtendDistance{},base);
}

// SPFA 可处理负权。只检查起点可达部分。候选严格改善且见证游走达到 n 条边时返回 nullopt。
// 在普通加法距离下这等价于存在可达负环。对自定义 Dist，此信号表示出现严格改善的环；
// 使用者应保证这种环使问题无有限最优解（需要有限次绕环的模型应先将次数计入状态）。
// 例：auto d=cp::spfa<D>(g,0); if(d) { auto p=d->path_to(2); }
template<class Dist,class Adj,class Extend=ExtendDistance>
std::optional<PathLabels<Dist>> spfa(const Adj &adj,int s,Extend extend={},int base=0){
	int n=(int)adj.size();
	PathLabels<Dist> result(n-base,s,base);
	std::vector<int> length(n);
	std::vector<char> queued(n);
	std::deque<int> q{s};
	queued[s]=true;
	while(!q.empty()){
		int u=q.front();
		q.pop_front();
		queued[u]=false;
		for(const auto &e:adj[u]){
			int v=e.to;
			Dist cand=extend(result.dist[u],e);
			if(cand<result.dist[v]){
				if(length[u]+1>=n-base) return std::nullopt;
				length[v]=length[u]+1;
				result.dist[v]=std::move(cand);
				result.parent[v]=u;
				if(!queued[v]){
					queued[v]=true;
					// 新标号小于队首时优先处理，减少大标号过早传播。
					if(!q.empty()&&result.dist[v]<result.dist[q.front()])
						q.push_front(v);
					else
						q.push_back(v);
				}
			}
		}
	}
	return result;
}

template<class Dist,class Adj>
std::optional<PathLabels<Dist>> spfa(const Adj &adj,int s,int base){
	return spfa<Dist>(adj,s,ExtendDistance{},base);
}

template<class Count>
struct WalkCounts{
	std::vector<Count> ways;    // 不可达为 0；infinite[v] 为真时忽略本项
	std::vector<char> infinite; // 可经过最优边环再走到 v，有无穷多条最优游走
};

// 在已经求出的最优标号上计数。每条紧边都能从最优前缀转移到最优后缀端点标号。
// 按不同边序列计数，重边分别计，包含 s 到自身的空路。紧边环及其后继标为 infinite。
// 当每条边的 extend 严格保序（如加法、字典序加法）时，所有最优游走都只用紧边。
// 对 max 型瓶颈距离，非最优前缀也可能得到最优终值，此函数只统计前缀均最优的游走。
// Count(0)、Count(1)、a+b 必须可用；方案数较大时可用 ModInt。额外 O(n+m) 时间、O(n) 空间，extend 须可重复调用。
// 例：auto w=cp::count_optimal_walks<int>(g,d); // 在上例中 w.ways[2]==2
template<class Count,class Adj,class Dist,class Extend=ExtendDistance>
WalkCounts<Count> count_optimal_walks(const Adj &adj,const PathLabels<Dist> &d,Extend extend={}){
	int n=(int)adj.size();
	assert(n==(int)d.dist.size());
	const Dist infinity=Dist::inf();
	// 两趟扫描共享一个判定。避免再复制整张紧边图，重边仍逐条计数。
	std::vector<int> indegree(n),q;
	q.reserve(n);
	auto for_tight=[&](int u,auto visit){
		if(!(d.dist[u]<infinity)) return;
		for(const auto &e:adj[u]){
			int v=e.to;
			if(!(d.dist[v]<infinity)) continue;
			Dist cand=extend(d.dist[u],e);
			if(!(cand<d.dist[v])&&!(d.dist[v]<cand)) visit(v);
		}
	};
	for(int u=d.base;u<n;++u) for_tight(u,[&](int v){++indegree[v];});
	WalkCounts<Count> res{std::vector<Count>(n,Count(0)),std::vector<char>(n)};
	res.ways[d.source]=Count(1);
	for(int u=d.base;u<n;++u)
		if(!indegree[u]) q.push_back(u);
	for(std::size_t i=0;i<q.size();++i){
		int u=q[i];
		for_tight(u,[&](int v){
			res.ways[v]=res.ways[v]+res.ways[u];
			if(!--indegree[v]) q.push_back(v);
		});
	}
	for(int u=d.base;u<n;++u)
		if(indegree[u]) res.infinite[u]=true;
	return res;
}

} // 命名空间 cp

#endif

#ifndef OTOMACHI_SEQUENCE_BASIC_HPP
#define OTOMACHI_SEQUENCE_BASIC_HPP

// GNU C++17。粘贴在 basic/template.cpp 的 main 前，标准库头文件由底稿提供。
// 统计和滑窗可用 sequence/stats-window.hpp，所有扩展见 sequence/all.hpp。
// cp::Sequence<int> a{3,1,2}; auto pref=a.prefix_sum(); a.sort(); a.print();
// cp::Sequence<int> zeros(3);         // 三个 0
// cp::Sequence<int> single{3};        // 一个 3
// auto seq=cp::Sequence<long long>::read(n);

namespace cp::seq{
// 32 位整数提升为 long long；64 位整数提升为 __int128。也可以显式指定累加类型。
template<class T>
using Accum=std::conditional_t<std::is_integral_v<T>,std::conditional_t<(sizeof(T)<=4),long long,__int128>,T>;

// Compare 只要求严格弱序，判重和分配秩都使用该顺序定义的等价类。
namespace sort_detail{
// 大整数数组按字节稳定排序。最高字节翻转符号位，负数排在非负数前。
template<class T,class Compare>
constexpr bool radix_key=std::is_integral_v<T>&&!std::is_same_v<T,bool>&&sizeof(T)<=8 &&
                           (std::is_same_v<Compare,std::less<>>||std::is_same_v<Compare,std::less<T>>);

template<class T,class Item,class Key>
void radix(std::vector<Item> &a,Key key){
	using U=std::make_unsigned_t<T>;
	constexpr int bytes=sizeof(T);
	auto digit=[&](const Item &x,int i){
		unsigned d=(U(key(x))>>(8*i))&255;
		return std::is_signed_v<T>&&i==bytes-1?d^128:d;
	};
	// 一次统计所有桶。整列相同的字节不搬运，常见的小值域只需一两轮。
	int count[bytes][256]{};
	for(const auto &x:a)
		for(int i=0;i<bytes;++i) ++count[i][digit(x,i)];
	std::vector<Item> tmp(a.size());
	Item *src=a.data(), *dst=tmp.data();
	for(int i=0;i<bytes;++i){
		if(count[i][digit(src[0],i)]==int(a.size())) continue;
		int pos=0;
		for(auto &c:count[i]){
			int len=c;
			c=pos;
			pos+=len;
		}
		for(std::size_t j=0;j<a.size();++j) dst[count[i][digit(src[j],i)]++]=src[j];
		std::swap(src,dst);
	}
	// 保留原数组的容量和已有引用。
	if(src!=a.data()) std::copy_n(src,a.size(),a.data());
}

template<class T,class Compare>
void sort_values(std::vector<T> &a,Compare comp){
	if(std::is_sorted(a.begin(),a.end(),comp)) return;
	if constexpr(radix_key<T,Compare>){
		if(a.size()>=1024&&a.size()<=INT_MAX) return radix<T>(a,[](T x){return x;});
	}
	std::sort(a.begin(),a.end(),comp);
}
} // 命名空间 sort_detail

template<class T,class Compare=std::less<>>
std::vector<T> unique_sorted(std::vector<T> a,Compare comp={}){
	sort_detail::sort_values(a,comp);
	auto same=[&](const auto &x,const auto &y){
		return !comp(x,y)&&!comp(y,x);
	};
	a.erase(std::unique(a.begin(),a.end(),same),a.end());
	return a;
}

template<class T,class Compare=std::less<>>
std::vector<int> arg_sort(const std::vector<T> &a,Compare comp={}){
	std::vector<int> p(a.size());
	std::iota(p.begin(),p.end(),0);
	auto before=[&](int i,int j){
		return comp(a[i],a[j]);
	};
	if(std::is_sorted(p.begin(),p.end(),before)) return p;
	if constexpr(sort_detail::radix_key<T,Compare>){
		if(a.size()>=1024){
			sort_detail::radix<T>(p,[&](int i){return a[i];});
			return p;
		}
	}
	std::stable_sort(p.begin(),p.end(),before);
	return p;
}

// 对下标只排序一次，顺扫回填秩。字典保留每组的第一个原值。
template<class T,class Compare=std::less<>>
auto compress(const std::vector<T> &a,Compare comp={}){
	auto order=arg_sort(a,comp);
	std::vector<T> dict;
	std::vector<int> ranks(a.size());
	for(int i:order){
		if(dict.empty()||comp(dict.back(),a[i])) dict.push_back(a[i]);
		ranks[i]=int(dict.size())-1;
	}
	return std::make_pair(std::move(ranks),std::move(dict));
}

template<class T>
auto run_length_encode(const std::vector<T> &a){
	std::vector<std::pair<T,int>> runs;
	for(const auto &x:a){
		if(!runs.empty()&&runs.back().first==x)
			++runs.back().second;
		else
			runs.emplace_back(x,1);
	}
	return runs;
}

// 将值域 off..off+n-1 的排列转为内部 0..n-1；出现重复或越界值返回空 optional。
template<class T>
std::optional<std::vector<int>> normalize_perm(const std::vector<T> &a,int off){
	static_assert(std::is_integral_v<T>,"permutation labels must be integral");
	if(!a.empty()&&static_cast<__int128>(off)+a.size()-1>std::numeric_limits<int>::max())
		throw std::out_of_range("permutation labels must fit int");
	std::vector<int> p;
	p.reserve(a.size());
	std::vector<char> seen(a.size());
	for(auto v:a){
		__int128 x=static_cast<__int128>(v)-off;
		if(x<0||x>=static_cast<__int128>(a.size())||seen[static_cast<int>(x)]) return std::nullopt;
		int i=static_cast<int>(x);
		seen[i]=true;
		p.push_back(i);
	}
	return p;
}
} // 命名空间 cp::seq

namespace cp{
// cp::Sequence<int,1> a{3,1,2}; a[1] 是 3。原数组和返回的向量均紧凑存放。
// 位置、置换标签、离散化的秩从 Base 开始。长度、前缀项数和幂次仍从 0 计算。
template<class T,int Base=0>
struct Sequence{
	static_assert(Base==0||Base==1);
	static constexpr int base=Base;

private:
	static void shift_positions(std::vector<int> &pos){
		if constexpr(Base)
			for(int &i:pos)
				if(i>=0) ++i;
	}

	static std::size_t checked_size(int n){
		if(n<0) throw std::invalid_argument("negative sequence size");
		return static_cast<std::size_t>(n);
	}

public:
	// 始终按 0..size()-1 存放；所有查询均读取当前内容。
	using value_type=T;
	using iterator=typename std::vector<T>::iterator;
	using const_iterator=typename std::vector<T>::const_iterator;
	std::vector<T> a;
	Sequence()=default;
	explicit Sequence(int n):a(checked_size(n)){}
	Sequence(int n,const T &value):a(checked_size(n),value){}
	explicit Sequence(std::vector<T> values):a(std::move(values)){}
	Sequence(std::initializer_list<T> values):a(values){}

	template<class U=T,std::enable_if_t<std::is_same_v<U,char>,int> = 0>
	explicit Sequence(std::string_view s):a(s.begin(),s.end()){}

	int size() const{return static_cast<int>(a.size());}
	bool empty() const{return a.empty();}
	auto begin(){return a.begin();}
	auto end(){return a.end();}
	auto begin() const{return a.begin();}
	auto end() const{return a.end();}
	decltype(auto) operator[](int i){return a.at(i-Base);}
	decltype(auto) operator[](int i) const{return a.at(i-Base);}
	void resize(int n){a.resize(checked_size(n));}
	void resize(int n,const T &value){a.resize(checked_size(n),value);}
	void reserve(int n){a.reserve(checked_size(n));}

	template<class... Args>
	decltype(auto) emplace_back(Args &&...args){
		return a.emplace_back(std::forward<Args>(args)...);
	}

	decltype(auto) front(){return a.front();}
	decltype(auto) front() const{return a.front();}
	decltype(auto) back(){return a.back();}
	decltype(auto) back() const{return a.back();}
	void clear(){a.clear();}
	void push_back(const T &value){a.push_back(value);}
	void push_back(T &&value){a.push_back(std::move(value));}
	void pop_back(){
		assert(!a.empty());
		a.pop_back();
	}

	// 如 a.filter([](int x){return x>0;}).map([](int x){return 1LL*x*x;})。
	template<class F>
	auto map(F &&f) const{
		using U=std::decay_t<decltype(std::invoke(f,a[0]))>;
		Sequence<U,Base> result;
		result.reserve(size());
		for(const auto &x:a) result.emplace_back(std::invoke(f,x));
		return result;
	}

	template<class Pred>
	Sequence filter(Pred &&keep) const{
		Sequence result;
		for(const auto &x:a)
			if(keep(x)) result.push_back(x);
		return result;
	}

	// 只取闭区间 [l,r]。l=r+1 表示空段。
	Sequence slice(int l,int r) const{
		l-=Base;
		r-=Base;
		if(l<0||r<l-1||r>=size()) throw std::out_of_range("invalid slice");
		return Sequence(std::vector<T>(a.begin()+l,a.begin()+(r+1)));
	}

	template<class Info,class Op=std::plus<>>
	Info fold(Info init,Op op={}) const{
		for(const auto &x:a) init=op(std::move(init),x);
		return init;
	}

	// sort 与 reverse 直接修改本对象；升序为默认顺序。
	template<class Compare=std::less<>>
	void sort(Compare comp={}){
		seq::sort_detail::sort_values(a,std::move(comp));
	}

	void reverse(){std::reverse(a.begin(),a.end());}

	template<class S=seq::Accum<T>>
	S sum() const{
		S total{};
		for(const auto &value:a) total=total+S(value);
		return total;
	}

	std::optional<T> min() const{
		if(a.empty()) return std::nullopt;
		return static_cast<T>(*std::min_element(a.begin(),a.end()));
	}

	std::optional<T> max() const{
		if(a.empty()) return std::nullopt;
		return static_cast<T>(*std::max_element(a.begin(),a.end()));
	}

private:
	template<class Input>
	static std::vector<T> read_values(int n,int off,Input &in){
		std::vector<T> v;
		v.reserve(checked_size(n)+off);
		if(off) v.emplace_back();
		for(int i=0;i<n;++i){
			T x{};
			if(!(in>>x)) throw std::runtime_error("incomplete sequence");
			v.push_back(std::move(x));
		}
		return v;
	}

public:
	// auto a=Sequence<int>::read(n); read_1based 返回 b[1..n]，b[0] 空置。
	template<class Input=std::istream>
	static Sequence read(int n,Input &in=std::cin){
		return Sequence(read_values(n,0,in));
	}

	template<class Input=std::istream>
	static std::vector<T> read_1based(int n,Input &in=std::cin){
		return read_values(n,1,in);
	}

	template<class Output=std::ostream>
	void print(std::string_view sep=" ",Output &out=std::cout) const{
		for(int i=0;i<size();++i){
			if(i) out<<sep;
			out<<a[i];
		}
		out<<'\n';
	}

	template<class S=seq::Accum<T>>
	std::vector<S> prefix_sum() const{
		std::vector<S> p(a.size()+1);
		for(int i=0;i<size();++i) p[i+1]=p[i]+S(a[i]);
		return p;
	}

	template<class S=seq::Accum<T>>
	std::vector<S> suffix_sum() const{
		std::vector<S> s(a.size()+1);
		for(int i=size();i-->0;) s[i]=S(a[i])+s[i+1];
		return s;
	}

	template<class S=seq::Accum<T>>
	std::vector<S> diff() const{
		std::vector<S> d;
		d.reserve(a.size());
		for(int i=0;i<size();++i) d.push_back(i?S(a[i])-S(a[i-1]):S(a[i]));
		return d;
	}

	template<class Compare=std::less<>>
	auto compress(Compare comp={}) const{
		auto result=seq::compress(a,comp);
		shift_positions(result.first);
		return result;
	}

	template<class Compare=std::less<>>
	auto unique_sorted(Compare comp={}) const{
		return seq::unique_sorted(a,comp);
	}

	template<class Compare=std::less<>>
	auto arg_sort(Compare comp={}) const{
		auto p=seq::arg_sort(a,comp);
		shift_positions(p);
		return p;
	}

	auto run_length_encode() const{return seq::run_length_encode(a);}

	// 原地循环移位；负 k 表示反向，包含 LLONG_MIN。
	void rotate_left(long long k){
		if(a.empty()) return;
		auto shift=k%size();
		if(shift<0) shift+=size();
		std::rotate(a.begin(),a.begin()+shift,a.end());
	}

	void rotate_right(long long k){
		if(!a.empty()) rotate_left(-(k%size()));
	}

	bool is_sorted() const{return std::is_sorted(a.begin(),a.end());}
	bool is_strictly_increasing() const{
		return std::adjacent_find(a.begin(),a.end(),[](const auto &x,const auto &y){return !(x<y);})==a.end();
	}
	bool is_palindrome() const{return std::equal(a.begin(),a.begin()+size()/2,a.rbegin());}
	bool is_permutation(int off=Base) const{return seq::normalize_perm(a,off).has_value();}

	// 扩展 sequence/stats.hpp
	template<class Compare=std::less<>>
	auto inversions(Compare comp={}) const;
	int mex() const;
	auto mode() const;
	auto majority_element() const;
	auto freq_map() const;
	int count_distinct() const;

	// 扩展 sequence/window.hpp
	auto prev_smaller(bool strict=true) const;
	auto next_smaller(bool strict=true) const;
	auto prev_greater(bool strict=true) const;
	auto next_greater(bool strict=true) const;
	auto sliding_min(int k) const;
	auto sliding_max(int k) const;
	auto max_subarray_sum() const;
	auto largest_rectangle() const;

	// 扩展 sequence/dp.hpp
	auto lis(bool strict=true) const;
	auto lds(bool strict=true) const;
	auto lcs(const Sequence &b) const;
	auto edit_distance(const Sequence &b) const;
	int edit_distance(const Sequence &b,int limit) const;
	auto cartesian_tree(bool is_min=true) const;
	auto build_cdq_pairs() const;

	// 扩展 sequence/range.hpp
	template<class Op>
	auto build_st(Op op) const;
	auto build_fenwick() const;
	auto build_range_fenwick() const;
	template<class Op>
	auto build_segtree(Op op,T identity) const;
	template<class Tag>
	auto build_lazy_segtree() const;
	template<class Info,class Tag>
	auto build_lazy_segtree() const;
	auto build_persistent_segtree() const;
	auto build_wavelet_matrix() const;
	template<class Add,class Remove,class Report>
	void mo_query(const std::vector<std::pair<int,int>> &qs,Add add,Remove remove,Report report) const;
	template<class Add,class Remove,class Report>
	void mo_query(const std::vector<std::pair<int,T>> &updates,const std::vector<std::array<int,3>> &qs,Add add,
	    Remove remove,Report report) const;

	// 扩展 sequence/permutation.hpp
	auto inv_perm(int off=Base) const;
	auto compose(const Sequence &b,int off=Base) const;
	auto perm_cycles(int off=Base) const;
	auto perm_pow(long long k,int off=Base) const;
	auto perm_sign(int off=Base) const;
	auto cantor_rank(int off=Base) const;
	static auto cantor_unrank(int n,unsigned long long k,int off=Base);
	static auto cantor_unrank_largest(int n,unsigned long long k,int off=Base);

	// 扩展 sequence/string.hpp
	int min_period() const;
	auto kmp_pi() const;
	auto kmp_find(const Sequence &pattern) const;
	auto z_func() const;
	auto manacher() const;
	auto rolling_hash() const;
	template<class Encode>
	auto rolling_hash(Encode encode) const;
	auto suffix_array() const;
	auto build_sam() const;
	auto build_pam() const;
	static auto build_ac_automaton(const std::vector<std::vector<T>> &patterns);
	auto min_rotation() const;
	auto lyndon_factorization() const;

	// 扩展 polynomial/fft.hpp
	auto fft_mul(const Sequence &b) const;

	// 扩展 polynomial/ntt.hpp
	auto ntt_mul(const Sequence &b,int mod=998244353) const;

	// 扩展 polynomial/fwt.hpp
	auto fwt_or(const Sequence &b) const;
	auto fwt_and(const Sequence &b) const;
	auto fwt_xor(const Sequence &b) const;

	// 扩展 polynomial/fps.hpp
	auto poly_inv(int n,int mod=998244353) const;
	auto poly_ln(int n,int mod=998244353) const;
	auto poly_exp(int n,int mod=998244353) const;
	auto poly_pow(unsigned long long k,int n,int mod=998244353) const;
	auto poly_div_mod(const Sequence &b,int mod=998244353) const;

	// 扩展 polynomial/bm.hpp
	auto berlekamp_massey(int mod=998244353) const;

	// 扩展 polynomial/recurrence.hpp
	auto linear_recurrence_kth(unsigned long long k,int mod=998244353) const;
	auto linear_recurrence_kth(const Sequence &coeff,unsigned long long k,int mod=998244353) const;

	// 扩展 sequence/bit.hpp
	auto xor_basis() const;
	auto max_xor_pair() const;
	auto sos_dp() const;
	auto inverse_sos() const;
	auto subset_convolution(const Sequence &b) const;
	// 扩展结束
};
} // 命名空间 cp

#endif

#ifndef OTOMACHI_SEQUENCE_STATS_HPP
#define OTOMACHI_SEQUENCE_STATS_HPP

// 统计当前序列。众数并列时取较小值，主元素须严格超过一半。
// cp::Sequence<int> a{3,1,2,1}; auto cnt=a.inversions(); auto x=a.mode(); // 4 和 1
namespace cp::seq{
// 归并下标而非元素，支持不可复制的对象。已有序时 O(n)，最坏 O(n log n)。
template<class T,class Compare=std::less<>>
long long inversions(const std::vector<T> &a,Compare comp={}){
	if(std::is_sorted(a.begin(),a.end(),comp)) return 0;
	std::vector<int> id(a.size()),left(a.size()/2);
	std::iota(id.begin(),id.end(),0);
	auto solve=[&](auto &&self,int l,int r) -> long long{
		// 短段用插入排序，一次向右移动恰好消去一个逆序对。
		if(r-l<=16){
			long long pairs=0;
			for(int i=l+1;i<r;++i){
				int x=id[i],j=i;
				while(j>l&&comp(a[x],a[id[j-1]])){
					id[j]=id[j-1];
					--j;
				}
				id[j]=x;
				pairs+=i-j;
			}
			return pairs;
		}
		int m=l+(r-l)/2;
		long long ans=self(self,l,m)+self(self,m,r);
		if(!comp(a[id[m]],a[id[m-1]])) return ans;
		std::copy(id.begin()+l,id.begin()+m,left.begin());
		int i=0,j=m,k=l;
		while(i<m-l&&j<r){
			if(comp(a[id[j]],a[left[i]])){
				id[k++]=id[j++];
				ans+=m-l-i;
			} else
				id[k++]=left[i++];
		}
		std::copy(left.begin()+i,left.begin()+(m-l),id.begin()+k);
		return ans;
	};
	return solve(solve,0,int(a.size()));
}

template<class T>
int mex(const std::vector<T> &a){
	static_assert(std::is_integral_v<T>,"mex needs integers");
	std::vector<char> seen(a.size()+1);
	for(auto x:a)
		if(static_cast<__int128>(x)>=0&&static_cast<__int128>(x)<static_cast<__int128>(seen.size()))
			seen[static_cast<std::size_t>(x)]=true;
	return static_cast<int>(std::find(seen.begin(),seen.end(),false)-seen.begin());
}

template<class T>
std::map<T,int> freq_map(const std::vector<T> &a){
	std::map<T,int> f;
	for(const auto &x:a) ++f[x];
	return f;
}

template<class T>
std::optional<T> mode(const std::vector<T> &a){
	if constexpr(sort_detail::radix_key<T,std::less<>>){
		if(a.empty()) return std::nullopt;
		auto sorted=a;
		sort_detail::sort_values(sorted,std::less<>{});
		T best=sorted.front();
		int longest=1,length=1;
		for(std::size_t i=1;i<sorted.size();++i){
			length=sorted[i]==sorted[i-1]?length+1:1;
			if(length>longest){
				longest=length;
				best=sorted[i];
			}
		}
		return best;
	}
	std::optional<T> best;
	int count=0;
	for(auto &[x,c]:freq_map(a))
		if(c>count){
			best=x;
			count=c;
		}
	return best; // 并列取较小值
}

template<class T>
std::optional<T> majority_element(const std::vector<T> &a){
	if(a.empty()) return std::nullopt;
	std::size_t candidate=0;
	int balance=0;
	for(std::size_t i=0;i<a.size();++i){
		if(!balance) candidate=i;
		balance+=(a[candidate]==a[i]?1:-1);
	}
	if(std::count(a.begin(),a.end(),a[candidate])<=static_cast<std::ptrdiff_t>(a.size()/2)) return std::nullopt;
	return static_cast<T>(a[candidate]);
}
} // 命名空间 cp::seq

namespace cp{
template<class T,int Base>
template<class Compare>
auto Sequence<T,Base>::inversions(Compare comp) const{
	return seq::inversions(a,comp);
}

template<class T,int Base>
int Sequence<T,Base>::mex() const{
	return seq::mex(a);
}

template<class T,int Base>
auto Sequence<T,Base>::mode() const{
	return seq::mode(a);
}

template<class T,int Base>
auto Sequence<T,Base>::majority_element() const{
	return seq::majority_element(a);
}

template<class T,int Base>
auto Sequence<T,Base>::freq_map() const{
	return seq::freq_map(a);
}

template<class T,int Base>
int Sequence<T,Base>::count_distinct() const{
	if constexpr(seq::sort_detail::radix_key<T,std::less<>>) return int(seq::unique_sorted(a).size());
	return int(freq_map().size());
}
} // 命名空间 cp

#endif

#ifndef OTOMACHI_SEQUENCE_WINDOW_HPP
#define OTOMACHI_SEQUENCE_WINDOW_HPP

// 单调栈、滑动窗口、最大子段和与直方图最大矩形。
// cp::Sequence<int> a{3,1,2}; auto pos=a.prev_smaller(); auto mn=a.sliding_min(2); // {-1,-1,1} 和 {1,1}
namespace cp::seq{
template<class T>
struct Subarray{
	Accum<T> sum;
	int l,r;
};

// 用同一个单调栈找四种最近邻。无解为 -1；strict=false 时等值也可作答案。
template<class T,class Better>
std::vector<int> nearest(const std::vector<T> &a,bool from_right,bool strict,Better better){
	int n=static_cast<int>(a.size());
	// 每个答案同时指向栈中下一项，省掉单独的栈。
	std::vector<int> ans(n,-1);
	int top=-1;
	for(int k=0;k<n;++k){
		int i=from_right?n-1-k:k;
		while(top!=-1&&(strict?!better(a[top],a[i]):better(a[i],a[top]))) top=ans[top];
		ans[i]=top;
		top=i;
	}
	return ans;
}

template<class T,class Better>
std::vector<T> sliding(const std::vector<T> &a,int k,Better better){
	if(k<=0) throw std::invalid_argument("window length must be positive");
	if(std::size_t(k)>a.size()) return {};
	std::vector<T> ans;
	ans.reserve(a.size()-k+1);
	std::vector<int> q(k);
	int head=0,tail=0,count=0;
	for(int i=0;i<static_cast<int>(a.size());++i){
		if(count&&q[head]<=i-k){
			if(++head==k) head=0;
			--count;
		}
		while(count){
			int last=tail?tail-1:k-1;
			if(better(a[q[last]],a[i])) break;
			tail=last;
			--count;
		}
		q[tail]=i;
		if(++tail==k) tail=0;
		++count;
		if(i>=k-1) ans.push_back(a[q[head]]);
	}
	return ans;
}

template<class T>
std::optional<Subarray<T>> max_subarray_sum(const std::vector<T> &a){
	if(a.empty()) return std::nullopt;
	using S=Accum<T>;
	S ending=a[0];
	int l=0;
	Subarray<T> best{ending,0,0};
	for(int i=1;i<static_cast<int>(a.size());++i){
		if(ending<S{}){
			ending=S(a[i]);
			l=i;
		} else
			ending=ending+S(a[i]);
		if(best.sum<ending) best={ending,l,i};
	}
	return best;
}

template<class T>
Accum<T> largest_rectangle(const std::vector<T> &a){
	using S=Accum<T>;
	S best{};
	std::vector<int> stack;
	int n=static_cast<int>(a.size());
	for(int i=0;i<=n;++i){
		if(i<n&&a[i]<T{}) throw std::invalid_argument("negative histogram height");
		while(!stack.empty()&&(i==n||!(a[stack.back()]<a[i]))){
			int p=stack.back();
			stack.pop_back();
			int left=stack.empty()?0:stack.back()+1;
			best=std::max(best,S(a[p])*S(i-left));
		}
		if(i<n) stack.push_back(i);
	}
	return best;
}
} // 命名空间 cp::seq

namespace cp{
template<class T,int Base>
auto Sequence<T,Base>::prev_smaller(bool strict) const{
	auto pos=seq::nearest(a,false,strict,std::less<>{});
	shift_positions(pos);
	return pos;
}

template<class T,int Base>
auto Sequence<T,Base>::next_smaller(bool strict) const{
	auto pos=seq::nearest(a,true,strict,std::less<>{});
	shift_positions(pos);
	return pos;
}

template<class T,int Base>
auto Sequence<T,Base>::prev_greater(bool strict) const{
	auto pos=seq::nearest(a,false,strict,std::greater<>{});
	shift_positions(pos);
	return pos;
}

template<class T,int Base>
auto Sequence<T,Base>::next_greater(bool strict) const{
	auto pos=seq::nearest(a,true,strict,std::greater<>{});
	shift_positions(pos);
	return pos;
}

template<class T,int Base>
auto Sequence<T,Base>::sliding_min(int k) const{
	return seq::sliding(a,k,std::less<>{});
}

template<class T,int Base>
auto Sequence<T,Base>::sliding_max(int k) const{
	return seq::sliding(a,k,std::greater<>{});
}

template<class T,int Base>
auto Sequence<T,Base>::max_subarray_sum() const{
	auto best=seq::max_subarray_sum(a);
	if(best){
		best->l+=Base;
		best->r+=Base;
	}
	return best;
}

template<class T,int Base>
auto Sequence<T,Base>::largest_rectangle() const{
	return seq::largest_rectangle(a);
}
} // 命名空间 cp

#endif

#ifndef OTOMACHI_SEQUENCE_STATS_WINDOW_HPP
#define OTOMACHI_SEQUENCE_STATS_WINDOW_HPP

// 兼容原有基础接口。只需某一组时，可直接包含对应的扩展。

#endif

#ifndef OTOMACHI_SEQUENCE_PERMUTATION_HPP
#define OTOMACHI_SEQUENCE_PERMUTATION_HPP

namespace cp::seq{
// 置换的输入与输出值域均为 [off,off+n)，缺省 off=0。环按走向列点号，不重复起点。
// compose(a,b) 表示先执行 a，再执行 b。perm_pow 允许负指数（含 LLONG_MIN）。
template<class T>
std::vector<int> checked_perm(const std::vector<T> &a,int off){
	auto p=normalize_perm(a,off);
	if(!p) throw std::invalid_argument("expected a permutation");
	return std::move(*p);
}

template<class T>
std::vector<int> inv_perm(const std::vector<T> &a,int off=0){
	auto p=checked_perm(a,off);
	std::vector<int> q(p.size());
	for(int i=0;i<(int)p.size();++i) q[p[i]]=i+off;
	return q;
}

template<class T>
std::vector<int> compose(const std::vector<T> &a,const std::vector<T> &b,int off=0){
	if(a.size()!=b.size()) throw std::invalid_argument("permutation size mismatch");
	auto p=checked_perm(a,off),q=checked_perm(b,off);
	for(int &x:p) x=q[x]+off;
	return p;
}

// 就地把访问过的后继置为 -1，平凡环也复用同一块缓冲区。
template<class T,class Visit>
void for_each_cycle(const std::vector<T> &a,int off,Visit &&visit){
	auto p=checked_perm(a,off);
	std::vector<int> cycle;
	for(int i=0;i<(int)p.size();++i)
		if(p[i]!=-1){
			cycle.clear();
			int u=i;
			while(p[u]!=-1){
				cycle.push_back(u+off);
				u=std::exchange(p[u],-1);
			}
			visit(std::as_const(cycle));
		}
}

template<class T>
std::vector<std::vector<int>> perm_cycles(const std::vector<T> &a,int off=0){
	std::vector<std::vector<int>> out;
	for_each_cycle(a,off,[&](const auto &c){out.push_back(c);});
	return out;
}

template<class T>
std::vector<int> perm_pow(const std::vector<T> &a,long long k,int off=0){
	std::vector<int> res(a.size());
	for_each_cycle(a,off,[&](const auto &c){
		int n=int(c.size()),j=int(k%n);
		if(j<0) j+=n;
		for(int x:c){
			res[x-off]=c[j];
			if(++j==n) j=0;
		}
	});
	return res;
}

template<class T>
int perm_sign(const std::vector<T> &a,int off=0){
	// 每条长度为 k 的环贡献 (-1)^(k-1)，只需标记已访问点。
	auto p=checked_perm(a,off);
	int sign=1;
	for(int i=0;i<int(p.size());++i){
		if(p[i]<0) continue;
		int u=p[i];
		p[i]=-1;
		while(u!=i){
			sign=-sign;
			u=std::exchange(p[u],-1);
		}
	}
	return sign;
}

// 康托排名：升序 0-based。64 位能完整表示 0!..20! 的所有排名。
inline std::vector<unsigned long long> factorials(int n){
	if(n<0||n>20) throw std::out_of_range("64-bit Cantor rank requires 0 <= n <= 20");
	std::vector<unsigned long long> f(n+1,1);
	for(int i=1;i<=n;++i) f[i]=f[i-1]*i;
	return f;
}

template<class T>
unsigned long long cantor_rank(const std::vector<T> &a,int off=0){
	int n=static_cast<int>(a.size());
	auto f=factorials(n);
	auto p=checked_perm(a,off);
	unsigned long long rank=0,used=0;
	for(int i=0;i<n;++i){
		auto bit=1ULL<<p[i];
		rank+=f[n-1-i]*(p[i]-__builtin_popcountll(used&(bit-1)));
		used|=bit;
	}
	return rank;
}

inline std::vector<int> cantor_unrank(int n,unsigned long long k,int off=0){
	auto f=factorials(n);
	if(k>=f[n]) throw std::out_of_range("invalid permutation rank");
	if(static_cast<long long>(off)+n-1>std::numeric_limits<int>::max())
		throw std::out_of_range("permutation labels must fit int");
	std::vector<int> left(n),p;
	std::iota(left.begin(),left.end(),0);
	for(int i=n;i>0;--i){
		int j=static_cast<int>(k/f[i-1]);
		k%=f[i-1];
		p.push_back(off+left[j]);
		left.erase(left.begin()+j);
	}
	return p;
}

// 按通常的“第 k 大”口径，k 从 1 开始，k=1 得到字典序最大的排列。
inline std::vector<int> cantor_unrank_largest(int n,unsigned long long k,int off=0){
	auto f=factorials(n);
	if(!k||k>f[n]) throw std::out_of_range("invalid descending permutation rank");
	return cantor_unrank(n,f[n]-k,off);
}
} // 命名空间 cp::seq

namespace cp{
template<class T,int Base>
auto Sequence<T,Base>::inv_perm(int off) const{
	return seq::inv_perm(a,off);
}

template<class T,int Base>
auto Sequence<T,Base>::compose(const Sequence &b,int off) const{
	return seq::compose(a,b.a,off);
}

template<class T,int Base>
auto Sequence<T,Base>::perm_cycles(int off) const{
	return seq::perm_cycles(a,off);
}

template<class T,int Base>
auto Sequence<T,Base>::perm_pow(long long k,int off) const{
	return seq::perm_pow(a,k,off);
}

template<class T,int Base>
auto Sequence<T,Base>::perm_sign(int off) const{
	return seq::perm_sign(a,off);
}

template<class T,int Base>
auto Sequence<T,Base>::cantor_rank(int off) const{
	return seq::cantor_rank(a,off);
}

template<class T,int Base>
auto Sequence<T,Base>::cantor_unrank(int n,unsigned long long k,int off){
	return seq::cantor_unrank(n,k,off);
}

template<class T,int Base>
auto Sequence<T,Base>::cantor_unrank_largest(int n,unsigned long long k,int off){
	return seq::cantor_unrank_largest(n,k,off);
}
} // 命名空间 cp

#endif

#ifndef OTOMACHI_SEQUENCE_DP_HPP
#define OTOMACHI_SEQUENCE_DP_HPP

namespace cp::seq{

template<class T>
struct Subsequence{
	int length;
	std::vector<int> indices;
	std::vector<T> values;
};

namespace dp_detail{
template<class A,class Before>
auto monotone(const A &a,bool strict,Before before){
	using T=typename A::value_type;
	std::vector<int> tails,prev(a.size(),-1);
	for(int i=0;i<(int)a.size();++i){
		// 已单调的输入每次只与末尾比较一次。
		if(tails.empty()||(strict?before(a[tails.back()],a[i]):!before(a[i],a[tails.back()]))){
			if(!tails.empty()) prev[i]=tails.back();
			tails.push_back(i);
			continue;
		}
		int lo=0,hi=(int)tails.size()-1;
		while(lo<hi){
			int mid=lo+(hi-lo)/2;
			bool can_append=strict?before(a[tails[mid]],a[i]):!before(a[i],a[tails[mid]]);
			if(can_append)
				lo=mid+1;
			else
				hi=mid;
		}
		if(lo) prev[i]=tails[lo-1];
		tails[lo]=i;
	}
	Subsequence<T> result{(int)tails.size(),{},{}};
	result.indices.reserve(tails.size());
	result.values.reserve(tails.size());
	for(int i=tails.empty()?-1:tails.back();i>=0;i=prev[i]) result.indices.push_back(i);
	std::reverse(result.indices.begin(),result.indices.end());
	for(int i:result.indices) result.values.push_back(a[i]);
	return result;
}
} // 命名空间 dp_detail

// O(n log n) 时间，O(n) 空间。strict=false 允许相邻项相等。返回下标和值均可直接使用。
// auto s=cp::seq::lis(std::vector<int>{2,1,1,3},false); // values={1,1,3}
template<class A>
auto lis(const A &a,bool strict=true){
	return dp_detail::monotone(a,strict,std::less<>{});
}

// auto s=cp::seq::lds(std::vector<int>{3,3,1},true); // length=2
template<class A>
auto lds(const A &a,bool strict=true){
	return dp_detail::monotone(a,strict,[](const auto &x,const auto &y){return y<x;});
}

template<class T>
struct CommonSubsequence{
	int length=0;
	std::vector<int> left,right;
	std::vector<T> values;
};

namespace dp_detail{
// Hirschberg：每层从长度 DP 求切分点，左右子问题顺次恢复各自的见证。
using Word=std::uint64_t;

// 只为实际出现的字节分配掩码。反向遍历时，第 0 位对应右端点。
struct MatchMasks{
	std::array<std::vector<Word>,256> bits;
	int words;

	template<class B>
	MatchMasks(const B &b,int l,int r,bool rev):words((r-l+63LL)/64){
		for(int j=0;j<r-l;++j){
			auto &mask=bits[static_cast<unsigned char>(b[rev?r-1-j:l+j])];
			if(mask.empty()) mask.resize(words);
			mask[j/64]|=Word(1)<<(j%64);
		}
	}
};

template<class S>
using Element=std::decay_t<decltype(std::declval<const S &>()[0])>;

template<class A,class B>
constexpr bool byte_pair=
    std::is_same_v<Element<A>,Element<B>>&&std::is_integral_v<Element<A>>&&sizeof(Element<A>)==1;

// Myers 位并行编辑距离。正、负相邻差各占一个位集，三个进位依次传到高位字。
template<class A,class B>
int byte_distance(const A &a,int start,int n,const B &b,int m){
	MatchMasks masks(b,start,m,false);
	int score=m-start;
	Word last=Word(1)<<((score-1)%64);
	std::vector<Word> pos(masks.words,~Word(0)),neg(masks.words);
	for(int i=start;i<n;++i){
		const auto &eq=masks.bits[static_cast<unsigned char>(a[i])];
		Word carry=0,up=1,down=0;
		for(int j=0;j<masks.words;++j){
			Word p=pos[j],q=neg[j],hit=eq.empty()?0:eq[j];
			__uint128_t sum=__uint128_t(hit&p)+p+carry;
			carry=Word(sum>>64);
			Word match=(Word(sum)^p)|hit;
			Word plus=q|~(match|p),minus=p&match;
			if(j+1==masks.words) score+=int(bool(plus&last))-int(bool(minus&last));
			Word ph=(plus<<1)|up,mh=(minus<<1)|down;
			up=plus>>63;
			down=minus>>63;
			pos[j]=mh|~(hit|q|ph);
			neg[j]=ph&(hit|q);
		}
	}
	return score;
}

template<class A,class B>
std::vector<int> lcs_row(const A &a,int al,int ar,const B &b,int bl,int br,bool rev){
	int m=br-bl;
	std::vector<int> row(m+1);
	if constexpr(byte_pair<A,B>){
		if(m>=64&&ar-al>=16){
			MatchMasks masks(b,bl,br,rev);
			std::vector<Word> diff(masks.words);
			for(int i=0;i<ar-al;++i){
				const auto &hit=masks.bits[static_cast<unsigned char>(a[rev?ar-1-i:al+i])];
				if(hit.empty()) continue;
				Word carry=1,borrow=0;
				for(int j=0;j<masks.words;++j){
					Word old=diff[j],x=old|hit[j],y=(old<<1)|carry;
					__uint128_t delta=__uint128_t(x)-y-borrow;
					diff[j]=x&~Word(delta);
					carry=old>>63;
					borrow=Word(delta>>127);
				}
			}
			// 把位差还原为整行，分治回溯仍沿用原来的最左切分规则。
			for(int j=0;j<m;++j) row[j+1]=row[j]+((diff[j/64]>>(j%64))&1);
			return row;
		}
	}
	for(int i=0;i<ar-al;++i){
		int diag=0,ai=rev?ar-1-i:al+i;
		for(int j=1;j<=m;++j){
			int old=row[j],bj=rev?br-j:bl+j-1;
			if(a[ai]==b[bj])
				row[j]=diag+1;
			else
				row[j]=std::max(row[j],row[j-1]);
			diag=old;
		}
	}
	return row;
}

template<class A,class B,class Emit>
void lcs_recover(const A &a,int al,int ar,const B &b,int bl,int br,Emit &emit){
	if(al==ar||bl==br) return;
	if(ar-al==1){
		for(int j=bl;j<br;++j)
			if(a[al]==b[j]){
				emit(al,j);
				break;
			}
		return;
	}
	int mid=al+(ar-al)/2,split=0,m=br-bl;
	{
		auto f=lcs_row(a,al,mid,b,bl,br,false),g=lcs_row(a,mid,ar,b,bl,br,true);
		for(int j=1;j<=m;++j)
			if(f[j]+g[m-j]>f[split]+g[m-split]) split=j;
	}
	lcs_recover(a,al,mid,b,bl,bl+split,emit);
	lcs_recover(a,mid,ar,b,bl+split,br,emit);
}
} // 命名空间 dp_detail

// 分治回溯只保留两行。普通序列时间 O(nm)，字节串用 64 位并行计算整行。
// 工作数组 O(min(n,m))，递归深度 O(log(max(n,m)+1))。
// auto s=cp::seq::lcs(std::string("abc"),std::string("ac")); // left={0,2}, right={0,1}
template<class A,class B>
auto lcs(const A &a,const B &b){
	CommonSubsequence<typename A::value_type> r;
	auto emit=[&](int i,int j){
		r.left.push_back(i);
		r.right.push_back(j);
		r.values.push_back(a[i]);
	};
	int n=int(a.size()),m=int(b.size()),start=0;
	while(start<std::min(n,m)&&a[start]==b[start]){
		emit(start,start);
		++start;
	}
	while(n>start&&m>start&&a[n-1]==b[m-1]){
		--n;
		--m;
	}
	if(n>=m)
		dp_detail::lcs_recover(a,start,n,b,start,m,emit);
	else{
		auto swapped=[&](int j,int i){
			emit(i,j);
		};
		dp_detail::lcs_recover(b,start,m,a,start,n,swapped);
	}
	for(;n<int(a.size());++n,++m) emit(n,m);
	r.length=(int)r.left.size();
	return r;
}

// 带限编辑距离。若答案超过 limit，返回 limit+1。只转移 |i-j|<=limit 的带状区域。
// O(n min(m+1,2*limit+1)) 时间，O(min(m+1,2*limit+1)) 空间，n>=m。
// cp::Sequence<char>("abc").edit_distance(cp::Sequence<char>("xyz"),1) == 2。
template<class A,class B>
int edit_distance(const A &a,const B &b,int limit){
	if(limit<0) throw std::invalid_argument("negative edit limit");
	if(a.size()<b.size()) return edit_distance(b,a,limit);
	int n=int(a.size()),m=int(b.size()),start=0;
	if(n-m>limit) return limit+1;
	while(start<m&&a[start]==b[start]) ++start;
	while(m>start&&a[n-1]==b[m-1]){
		--n;
		--m;
	}
	if(m==start) return n-m;
	if constexpr(dp_detail::byte_pair<A,B>){
		if(m-start>=32&&limit>=(m-start)/4){
			int d=dp_detail::byte_distance(a,start,n,b,m);
			return d>limit?limit+1:d;
		}
	}
	n-=start;
	m-=start;
	limit=std::min(n,limit);
	const int inf=limit+1;
	const int width=int(std::min<long long>(m+1LL,2LL*limit+1));
	std::vector<int> prev(width),cur(width);
	std::iota(prev.begin(),prev.end(),0);
	int left=0,right=std::min(m,limit);
	for(int i=1;i<=n;++i){
		int lo=std::max(0,i-limit),hi=int(std::min<long long>(m,1LL*i+limit));
		int best=inf;
		for(int j=lo;j<=hi;++j){
			int cost=inf;
			if(j<=right) cost=std::min(cost,prev[j-left]+1);
			if(j>lo) cost=std::min(cost,cur[j-lo-1]+1);
			if(j>left) cost=std::min(cost,prev[j-left-1]+int(!(a[start+i-1]==b[start+j-1])));
			cur[j-lo]=cost;
			best=std::min(best,cost);
		}
		if(best>limit) return inf;
		left=lo;
		right=hi;
		prev.swap(cur);
	}
	return prev[m-left];
}

// 剥离公共前后缀后，字节串用位并行算法，普通序列用 O(nm) 时间的滚动数组。
template<class A,class B>
int edit_distance(const A &a,const B &b){
	if(a.size()<b.size()) return edit_distance(b,a);
	int n=int(a.size()),m=int(b.size()),start=0;
	while(start<m&&a[start]==b[start]) ++start;
	while(m>start&&a[n-1]==b[m-1]){
		--n;
		--m;
	}
	if(m==start) return n-m;
	if constexpr(dp_detail::byte_pair<A,B>)
		if(m-start>=32) return dp_detail::byte_distance(a,start,n,b,m);
	std::vector<int> row(m-start+1);
	std::iota(row.begin(),row.end(),0);
	for(int i=start;i<n;++i){
		int diag=row[0];
		row[0]=i-start+1;
		for(int j=1;j<=m-start;++j){
			int old=row[j];
			row[j]=a[i]==b[start+j-1]?diag:1+std::min({old,row[j-1],diag});
			diag=old;
		}
	}
	return row.back();
}

struct CartesianTree{
	int root=-1;
	std::vector<int> parent,left,right;
};

// O(n) 笛卡尔树，中序即原下标。相等时靠左的元素优先作祖先，空指针/空树为 -1。
// auto t=cp::seq::cartesian_tree(std::vector<int>{4,1,3}); // root=1
template<class A>
CartesianTree cartesian_tree(const A &a,bool is_min=true){
	int n=(int)a.size();
	std::vector<int> stack;
	CartesianTree t{-1,std::vector<int>(n,-1),std::vector<int>(n,-1),std::vector<int>(n,-1)};
	for(int i=0;i<n;++i){
		int last=-1;
		while(!stack.empty()&&(is_min?a[i]<a[stack.back()]:a[stack.back()]<a[i])){
			last=stack.back();
			stack.pop_back();
		}
		if(!stack.empty()){
			t.parent[i]=stack.back();
			t.right[stack.back()]=i;
		}
		if(last>=0){
			t.left[i]=last;
			t.parent[last]=i;
		}
		stack.push_back(i);
	}
	if(n) t.root=stack.front();
	return t;
}

// 三维偏序。每点可用 array<T,3> 或 tuple<X,Y,Z>，返回原顺序每个点 i 的答案。
// 统计 j != i 且 xyz 三维都 <= 点 i 的点数，重复点按各自下标互相贡献。
// O(n log^2 n) 时间、O(n) 空间。例：{{1,1,1},{1,1,1},{2,2,2}} 对应 {1,1,2}。
template<class A>
std::vector<long long> build_cdq_pairs(const A &points){
	int n=(int)points.size();
	if(!n) return {};
	std::vector<int> sorted(n);
	std::iota(sorted.begin(),sorted.end(),0);
	auto key=[&](int i){
		const auto &p=points[i];
		return std::tie(std::get<0>(p),std::get<1>(p),std::get<2>(p));
	};
	std::sort(sorted.begin(),sorted.end(),[&](int i,int j){return key(i)<key(j);});

	struct Block{
		int first,count,z;
		long long ans;
	};

	std::vector<Block> blocks;
	using Z=std::decay_t<decltype(std::get<2>(points[0]))>;
	std::vector<Z> zs;
	for(int l=0;l<n;){
		int r=l+1;
		while(r<n&&!(key(sorted[l])<key(sorted[r]))) ++r;
		blocks.push_back({l,r-l,0,r-l-1});
		zs.push_back(std::get<2>(points[sorted[l]]));
		l=r;
	}
	int size=(int)blocks.size();
	auto [ranks,dict]=compress(zs);
	for(int i=0;i<size;++i) blocks[i].z=ranks[i]+1;
	auto y=[&](int id) -> decltype(auto){
		return std::get<1>(points[sorted[blocks[id].first]]);
	};
	const int z_count=int(dict.size());
	std::vector<long long> bit(dict.size()+1);
	auto add=[&](int z,long long v){
		for(int i=z;i<=z_count;i+=i&-i) bit[i]+=v;
	};
	auto sum=[&](int z){
		long long s=0;
		for(int i=z;i;i-=i&-i) s+=bit[i];
		return s;
	};
	std::vector<int> order(size),tmp(size);
	std::iota(order.begin(),order.end(),0);
	auto solve=[&](auto &&self,int l,int r) -> void{
		if(r-l<=1) return;
		int mid=l+(r-l)/2;
		self(self,l,mid);
		self(self,mid,r);
		// 按第二维归并时直接记录顺序，避免把左右两段再比较一遍。
		int p=l,w=l;
		for(int j=mid;j<r;++j){
			while(p<mid&&!(y(order[j])<y(order[p]))){
				tmp[w++]=order[p];
				auto &b=blocks[order[p++]];
				add(b.z,b.count);
			}
			auto &b=blocks[order[j]];
			if(p!=l) b.ans+=sum(b.z);
			tmp[w++]=order[j];
		}
		for(int i=l;i<p;++i){
			auto &b=blocks[order[i]];
			add(b.z,-b.count);
		}
		std::copy(order.begin()+p,order.begin()+mid,tmp.begin()+w);
		std::copy(tmp.begin()+l,tmp.begin()+r,order.begin()+l);
	};
	solve(solve,0,size);
	std::vector<long long> res(n);
	for(const auto &b:blocks)
		for(int j=0;j<b.count;++j) res[sorted[b.first+j]]=b.ans;
	return res;
}
} // 命名空间 cp::seq

namespace cp{
template<class T,int Base>
auto Sequence<T,Base>::lis(bool strict) const{
	auto result=seq::lis(a,strict);
	shift_positions(result.indices);
	return result;
}

template<class T,int Base>
auto Sequence<T,Base>::lds(bool strict) const{
	auto result=seq::lds(a,strict);
	shift_positions(result.indices);
	return result;
}

template<class T,int Base>
auto Sequence<T,Base>::lcs(const Sequence &b) const{
	auto result=seq::lcs(a,b.a);
	shift_positions(result.left);
	shift_positions(result.right);
	return result;
}

template<class T,int Base>
auto Sequence<T,Base>::edit_distance(const Sequence &b) const{
	return seq::edit_distance(a,b.a);
}

template<class T,int Base>
auto Sequence<T,Base>::cartesian_tree(bool is_min) const{
	auto result=seq::cartesian_tree(a,is_min);
	if(result.root>=0) result.root+=Base;
	shift_positions(result.parent);
	shift_positions(result.left);
	shift_positions(result.right);
	return result;
}

template<class T,int Base>
auto Sequence<T,Base>::build_cdq_pairs() const{
	return seq::build_cdq_pairs(a);
}

template<class T,int Base>
int Sequence<T,Base>::edit_distance(const Sequence &b,int limit) const{
	return seq::edit_distance(a,b.a,limit);
}
} // 命名空间 cp

#endif

#ifndef OTOMACHI_SEQUENCE_BIT_HPP
#define OTOMACHI_SEQUENCE_BIT_HPP

namespace cp::seq{
// 无符号 64 位异或线性基。始终消去其他向量中的主元，按主元从低到高即可数位选解。
// insert/contains/max_xor/kth 均为 O(64)，kth 从 0 编号，含空集的 0，异或值去重。
// 例：cp::seq::XorBasis b; b.insert(3); b.insert(5); // *b.kth(2)==5, b.max_xor()==6
class XorBasis{
	using U=std::uint64_t;
	std::array<U,64> pivot_{};
	int rank_=0;

public:
	int rank() const{return rank_;}

	U reduce(U x) const{
		for(int i=63;i>=0;--i)
			if((x>>i)&1) x^=pivot_[i];
		return x;
	}

	bool contains(U x) const{return !reduce(x);}

	bool insert(U x){
		x=reduce(x);
		if(!x) return false;
		int lead=63-__builtin_clzll(x);
		for(int i=lead+1;i<64;++i)
			if((pivot_[i]>>lead)&1) pivot_[i]^=x;
		pivot_[lead]=x;
		++rank_;
		return true;
	}

	// b.merge(other) 后表示两个线性空间的和，至多插入 64 个向量。
	void merge(const XorBasis &other){
		for(auto x:other.pivot_)
			if(x) insert(x);
	}

	U max_xor(U start=0) const{
		for(int i=63;i>=0;--i) start=std::max(start,start^pivot_[i]);
		return start;
	}

	std::optional<U> kth(U k) const{
		if(rank_<64&&k>=(U(1)<<rank_)) return std::nullopt;
		U x=0;
		for(int i=0;i<64;++i)
			if(pivot_[i]){
				if(k&1) x^=pivot_[i];
				k>>=1;
			}
		return x;
	}
};

// auto b=cp::seq::xor_basis(std::vector<unsigned>{3,5,6}); // b.rank()==2
// 输入按 static_cast<uint64_t> 转换，有符号负数视为其模 2^64 的值。
template<class A>
XorBasis xor_basis(const A &a){
	using T=typename A::value_type;
	static_assert(std::is_integral_v<T>&&sizeof(T)<=8,"at most 64-bit integers required");
	XorBasis b;
	for(auto x:a) b.insert(static_cast<std::uint64_t>(x));
	return b;
}

// 从不同下标选两项，最大化无符号异或值；不足两项为 nullopt。
// 边查询边插入压缩 01-Trie，每个分叉只存发生变化的位。O(64n) 时间、O(n) 空间。
// 查询时优先走相反位；压缩掉的公共位对当前子树内所有选项贡献相同。元素转换同 xor_basis。
// auto ans=cp::seq::max_xor_pair(std::vector<unsigned>{3,5,6}); // *ans==6
template<class A>
std::optional<std::uint64_t> max_xor_pair(const A &a){
	using T=typename A::value_type;
	static_assert(std::is_integral_v<T>&&sizeof(T)<=8,"at most 64-bit integers required");
	if(a.size()<2) return std::nullopt;

	// 负下标 ~i 直接表示原数组中的第 i 个数。每个分支只存两个儿子和分叉位。
	if(a.size()>INT_MAX) throw std::length_error("too many values");

	struct Node{
		int bit,child[2];
	};

	auto digit=[](std::uint64_t x,int bit){
		return int((x>>bit)&1);
	};
	std::vector<Node> trie;
	trie.reserve(std::min<std::size_t>(a.size()-1,1<<20));
	int root=~0;
	std::uint64_t best=0;
	for(int i=1;i<int(a.size());++i){
		auto x=static_cast<std::uint64_t>(a[i]);
		int u=root;
		while(u>=0) u=trie[u].child[1^digit(x,trie[u].bit)];
		best=std::max(best,x^static_cast<std::uint64_t>(a[~u]));
		if(best==UINT64_MAX) break;

		// 沿同位分支下降，再回退到首个不同的二进制位。每层的分叉位严格递减。
		int path[64],depth=0;
		u=root;
		while(u>=0){
			path[depth++]=u;
			u=trie[u].child[digit(x,trie[u].bit)];
		}
		auto diff=x^static_cast<std::uint64_t>(a[~u]);
		if(!diff) continue;
		int bit=63-__builtin_clzll(diff);
		while(depth&&trie[path[depth-1]].bit<bit) u=path[--depth];
		Node split{bit,{u,u}};
		split.child[digit(x,bit)]=~i;
		int id=int(trie.size());
		trie.push_back(split);
		if(!depth)
			root=id;
		else{
			auto &parent=trie[path[depth-1]];
			parent.child[digit(x,parent.bit)]=id;
		}
	}
	return best;
}

namespace bit_detail{
inline int dimensions(std::size_t n){
	if(!n||(n&(n-1))) throw std::invalid_argument("array length must be a positive power of two");
	int k=0;
	for(;n>1;n>>=1) ++k;
	return k;
}

template<class T,class Op>
void transform(std::vector<T> &a,Op op){
	for(std::size_t bit=1;bit<a.size();bit*=2)
		for(std::size_t base=0;base<a.size();base+=bit*2)
			for(std::size_t j=base;j<base+bit;++j) a[j+bit]=op(a[j+bit],a[j]);
}
} // 命名空间 bit_detail

// 返回每个 mask 的全部子集之和。T 支持交换结合的 +。长度 2^k，O(k 2^k)。
// auto sums=cp::seq::sos_dp(std::vector<int>{1,2,3,4}); // {1,3,4,10}
template<class T>
std::vector<T> sos_dp(std::vector<T> a){
	bit_detail::dimensions(a.size());
	bit_detail::transform(a,[](const T &x,const T &y){return x+y;});
	return a;
}

// 子集 Möbius 反演，inverse_sos(sos_dp(a)) == a。
template<class T>
std::vector<T> inverse_sos(std::vector<T> a){
	bit_detail::dimensions(a.size());
	bit_detail::transform(a,[](const T &x,const T &y){return x-y;});
	return a;
}

// 子集卷积 c[S]=sum_{A subset S} a[A]*b[S\A]。要求环运算 T{}、+、-、*。
// 两输入等长 2^k。按基数分层做 zeta/mobius，O(k^2 2^k) 时间、O(k 2^k) 空间。
// auto c=cp::seq::subset_convolution(std::vector<int>{1,2},std::vector<int>{3,4}); // {3,10}
template<class T>
std::vector<T> subset_convolution(const std::vector<T> &a,const std::vector<T> &b){
	if(a.size()!=b.size()) throw std::invalid_argument("subset arrays must have equal length");
	std::size_t n=a.size();
	int k=bit_detail::dimensions(n);
	std::vector<std::vector<T>> fa(k+1,std::vector<T>(n)),fb(k+1,std::vector<T>(n));
	std::vector<unsigned char> count(n);
	for(std::size_t s=0;s<n;++s){
		if(s) count[s]=count[s>>1]+int(s&1);
		fa[count[s]][s]=a[s];
		fb[count[s]][s]=b[s];
	}
	auto add=[](const T &x,const T &y){
		return x+y;
	};
	// 空集的贡献在所有超集中相同，无需做蝶形变换。
	std::fill(fa[0].begin(),fa[0].end(),a[0]);
	std::fill(fb[0].begin(),fb[0].end(),b[0]);
	for(int i=1;i<=k;++i){
		bit_detail::transform(fa[i],add);
		bit_detail::transform(fb[i],add);
	}
	std::vector<T> row(n),result(n);
	for(int size=0;size<=k;++size){
		std::fill(row.begin(),row.end(),T{});
		for(int i=0;i<=size;++i)
			for(std::size_t s=0;s<n;++s) row[s]=row[s]+fa[i][s]*fb[size-i][s];
		bit_detail::transform(row,[](const T &x,const T &y){return x-y;});
		for(std::size_t s=0;s<n;++s)
			if(count[s]==size) result[s]=row[s];
	}
	return result;
}
} // 命名空间 cp::seq

namespace cp{
template<class T,int Base>
auto Sequence<T,Base>::xor_basis() const{
	return seq::xor_basis(a);
}

template<class T,int Base>
auto Sequence<T,Base>::max_xor_pair() const{
	return seq::max_xor_pair(a);
}

template<class T,int Base>
auto Sequence<T,Base>::sos_dp() const{
	return seq::sos_dp(a);
}

template<class T,int Base>
auto Sequence<T,Base>::subset_convolution(const Sequence &b) const{
	return seq::subset_convolution(a,b.a);
}

template<class T,int Base>
auto Sequence<T,Base>::inverse_sos() const{
	return seq::inverse_sos(a);
}
} // 命名空间 cp

#endif

#ifndef OTOMACHI_SEQUENCE_RANGE_HPP
#define OTOMACHI_SEQUENCE_RANGE_HPP

namespace cp{
namespace seq{
// 闭区间下标随 Sequence 的 Base。独立工厂函数的末尾模板参数 Base 默认为 0。
//op 是可保存状态的结合运算，接收两个 const T&。
// auto st=build_st(a,[](int x,int y){return std::min(x,y);}); int mn=st.query(2,5);
// auto fw=build_fenwick(a); fw.add(3,2); auto s=fw.query(1,3);
// auto tr=build_segtree(a,std::plus<int>{},0); tr.set(0,5); auto s=tr.query(0,3);
// auto lazy=build_lazy_segtree<cp::RangeSumInfo<int>,cp::AffineTag<int>>(leaves);
// lazy.apply(0,2,{1,7}); auto s=lazy.query(0,2).sum;
template<class T,class Op,int Base=0>
auto build_st(const std::vector<T> &a,Op op){
	return cp::SparseTable<T,Op,Base>(a,std::move(op));
}

template<class T,int Base=0>
auto build_fenwick(const std::vector<T> &a){
	return cp::Fenwick<T,Base>(a);
}

template<class T,class Op,int Base=0>
auto build_segtree(const std::vector<T> &a,Op op,T e){
	return cp::SegTree<T,Op,Base>(a,std::move(op),std::move(e));
}

template<class Info,class Tag,class T,int Base=0>
auto build_lazy_segtree(const std::vector<T> &a){
	if constexpr(std::is_same_v<T,Info>)
		return cp::LazySegTree<Info,Tag,Base>(a);
	else
		return cp::LazySegTree<Info,Tag,Base>(int(a.size()),[&](int i){return Info(a[i-Base]);});
}

namespace range_index_detail{
template<class T>
struct Alphabet{
	std::vector<T> values;

	explicit Alphabet(const std::vector<T> &a):values(a){
		std::sort(values.begin(),values.end());
		auto ends=
		    std::unique(values.begin(),values.end(),[](const T &a,const T &b){return !(a<b)&&!(b<a);});
		values.erase(ends,values.end());
	}

	// 值域足够小时，临时用直接寻址替代 n 次二分。用无符号差处理跨零和极值。
	std::vector<int> codes(const std::vector<T> &a) const{
		std::vector<int> result(a.size());
		if(a.empty()) return result;
		if constexpr(std::is_integral_v<T>&&sizeof(T)<=sizeof(std::uint64_t)){
			auto offset=[&](T x){
				return std::uint64_t(x)-std::uint64_t(values.front());
			};
			std::uint64_t span=offset(values.back());
			if(span<=2ULL*a.size()){
				std::vector<int> id(span+1);
				for(int i=0;i<int(values.size());++i) id[offset(values[i])]=i;
				for(std::size_t i=0;i<a.size();++i) result[i]=id[offset(a[i])];
				return result;
			}
		}
		for(std::size_t i=0;i<a.size();++i) result[i]=lower(a[i]);
		return result;
	}

	int lower(const T &x) const{
		return static_cast<int>(std::lower_bound(values.begin(),values.end(),x)-values.begin());
	}

	int upper(const T &x) const{
		return static_cast<int>(std::upper_bound(values.begin(),values.end(),x)-values.begin());
	}
};

inline void bounds(int l,int r,int n){
	assert(0<=l&&l<=n&&l-1<=r&&r<n);
	(void)l;
	(void)r;
	(void)n;
}
} // 命名空间 range_index_detail

// 静态主席树。kth(l,r,k) 的 l、r 和 k 均从 Base 数；distinct(l,r) 为不同值个数。
// 对值序及“上次出现位置”分别建前缀版本。O(n log n) 时间与空间，查询 O(log n)。
// auto p=build_persistent_segtree(std::vector<int>{3,1,3}); p.kth(0,2,1)==3，p.distinct(0,2)==2。
template<class T,int Base=0>
class PersistentRanges{
	static_assert(Base==0||Base==1);
	int n;
	range_index_detail::Alphabet<T> alphabet;

	struct Node{
		int child[2]={0,0};
		int count=0;
	};

	std::vector<Node> pool{{}};
	std::vector<int> by_value{0},by_previous{0};

	// 值域树存左子树计数，前驱树存右子树计数。查询时无需再随机访问孩子的计数。
	template<int CountSide>
	int insert(int old,int hi,int pos){
		int lo=0,root=static_cast<int>(pool.size());
		while(true){
			if(pool.size()>=INT_MAX) throw std::length_error("persistent node pool too large");
			Node node=pool[old];
			if(lo==hi){
				++node.count;
				pool.push_back(node);
				return root;
			}
			int mid=lo+(hi-lo)/2,side=pos>mid;
			old=node.child[side];
			node.child[side]=static_cast<int>(pool.size())+1;
			node.count+=side==CountSide;
			pool.push_back(node);
			if(side)
				lo=mid+1;
			else
				hi=mid;
		}
	}

public:
	explicit PersistentRanges(const std::vector<T> &a):n(static_cast<int>(a.size())),alphabet(a){
		assert(a.size()<=INT_MAX);
		int sigma=static_cast<int>(alphabet.values.size());
		// 每次插入仅复制根到叶的路径。预留两棵树的路径总上界，避免节点池倍增。
		auto depth=[](int width){
			int d=1;
			while(width>1){
				width-=width/2;
				++d;
			}
			return d;
		};
		std::size_t nodes=1+a.size()*depth(sigma)+(a.size()-sigma)*depth(n);
		if(nodes<=INT_MAX) pool.reserve(nodes);
		by_value.reserve(a.size()+1);
		by_previous.reserve(a.size()+1);
		auto codes=alphabet.codes(a);
		std::vector<int> last(sigma,-1);
		for(int i=0;i<n;++i){
			int x=codes[i];
			by_value.push_back(insert<0>(by_value.back(),sigma-1,x));
			int prev=by_previous.back();
			if(last[x]>=0) prev=insert<1>(prev,n-1,last[x]);
			by_previous.push_back(prev);
			last[x]=i;
		}
	}

	T kth(int l,int r,int k) const{
		k-=Base;
		l-=Base;
		r-=Base;
		range_index_detail::bounds(l,r,n);
		assert(0<=k&&k<=r-l);
		int a=by_value[l],b=by_value[r+1],lo=0,hi=static_cast<int>(alphabet.values.size())-1;
		while(lo<hi){
			int mid=lo+(hi-lo)/2,count=pool[b].count-pool[a].count,side=k>=count;
			if(side){
				k-=count;
				lo=mid+1;
			} else
				hi=mid;
			a=pool[a].child[side];
			b=pool[b].child[side];
		}
		return alphabet.values[lo];
	}

	int distinct(int l,int r) const{
		l-=Base;
		r-=Base;
		range_index_detail::bounds(l,r,n);
		if(l>r) return 0;
		// 只看前 r+1 个位置。上次出现位置 >= l 的恰好是区间中重复的那些项。
		int u=by_previous[r+1],lo=0,hi=n-1,answer=r-l+1;
		while(u&&lo<hi){
			int mid=lo+(hi-lo)/2;
			if(l<=mid){
				answer-=pool[u].count;
				hi=mid;
				u=pool[u].child[0];
			} else{
				lo=mid+1;
				u=pool[u].child[1];
			}
		}
		return answer-pool[u].count;
	}
};

template<class T,int Base=0>
auto build_persistent_segtree(const std::vector<T> &a){
	return PersistentRanges<T,Base>(a);
}

// 静态小波矩阵。l、r 和 k 均从 Base 数，rank 统计等于 x 的个数；前驱/后继为严格小于/大于 x 的最近值。
// 建立 O(n log n)，每层仅用约 1.5n 位保存位图和块前缀；查询 O(log(sigma+1))。
// auto w=build_wavelet_matrix(std::vector<int>{3,1,3}); w.rank(0,2,3)==2，*w.predecessor(0,2,3)==1。
template<class T,int Base=0>
class WaveletMatrix{
	static_assert(Base==0||Base==1);
	int n,levels=0;
	range_index_detail::Alphabet<T> alphabet;

	struct Layer{
		// 位图和计数放在一起。两个字共 24 字节，避免单字结构尾部的填充。
		struct Block{
			std::uint64_t bits[2]{};
			int prefix[2]{};
		};

		std::vector<Block> blocks;
		int zeros;

		int ones(int p) const{
			const auto &b=blocks[p>>7];
			int j=(p>>6)&1;
			return b.prefix[j]+__builtin_popcountll(b.bits[j]&((1ULL<<(p&63))-1));
		}
	};

	std::vector<Layer> layer;

	int count_below(int l,int r,int code) const{
		l-=Base;
		r-=Base;
		range_index_detail::bounds(l,r,n);
		if(code==0) return 0;
		if(code>=static_cast<int>(alphabet.values.size())) return r-l+1;
		++r;
		int total=0;
		for(int i=0;i<levels;++i){
			const auto &row=layer[i];
			int x=row.ones(l),y=row.ones(r);
			if(code>>(levels-1-i)&1){
				total+=(r-l)-(y-x);
				l=row.zeros+x;
				r=row.zeros+y;
			} else{
				l-=x;
				r-=y;
			}
		}
		return total;
	}

public:
	explicit WaveletMatrix(const std::vector<T> &a):n(static_cast<int>(a.size())),alphabet(a){
		assert(a.size()<=INT_MAX);
		while((1ULL<<levels)<alphabet.values.size()) ++levels;
		layer.reserve(levels);
		auto data=alphabet.codes(a);
		std::vector<int> next(n);
		for(int bit=levels-1;bit>=0;--bit){
			auto &row=layer.emplace_back();
			row.blocks.resize(a.size()/128+1); // 允许 ones(n) 正好位于块边界
			int ones=0;
			for(std::size_t i=0;i<=a.size();i+=64){
				auto &block=row.blocks[i>>7];
				int j=(i>>6)&1;
				std::uint64_t word=0;
				int len=int(std::min<std::size_t>(64,a.size()-i));
				for(int k=0;k<len;++k) word|=std::uint64_t((data[i+k]>>bit)&1)<<k;
				block.bits[j]=word;
				block.prefix[j]=ones;
				ones+=__builtin_popcountll(word);
			}
			row.zeros=n-ones;
			if(!bit) break;
			int cursor[2]={0,row.zeros};
			for(int x:data) next[cursor[(x>>bit)&1]++]=x;
			data.swap(next);
		}
	}

	T kth(int l,int r,int k) const{
		k-=Base;
		l-=Base;
		r-=Base;
		range_index_detail::bounds(l,r,n);
		assert(0<=k&&k<=r-l);
		++r;
		int code=0;
		for(const auto &row:layer){
			int x=row.ones(l),y=row.ones(r),count=(r-l)-(y-x);
			code*=2;
			if(k<count){
				l-=x;
				r-=y;
			} else{
				++code;
				k-=count;
				l=row.zeros+x;
				r=row.zeros+y;
			}
		}
		return alphabet.values[code];
	}

	int count_less(int l,int r,const T &x) const{return count_below(l,r,alphabet.lower(x));}

	int rank(int l,int r,const T &x) const{
		l-=Base;
		r-=Base;
		range_index_detail::bounds(l,r,n);
		int code=alphabet.lower(x);
		if(code==int(alphabet.values.size())||x<alphabet.values[code]) return 0;
		++r;
		// 只沿目标编码的一条路径下降，区间长度就是出现次数。
		for(int i=0;i<levels&&l<r;++i){
			const auto &row=layer[i];
			int before=row.ones(l),through=row.ones(r);
			if(code>>(levels-1-i)&1){
				l=row.zeros+before;
				r=row.zeros+through;
			} else{
				l-=before;
				r-=through;
			}
		}
		return r-l;
	}

	// 闭区间 [l,r] 内值属于 [lo,hi) 的元素个数。
	int count_range(int l,int r,const T &lo,const T &hi) const{
		return lo<hi?count_less(l,r,hi)-count_less(l,r,lo):0;
	}

	std::optional<T> predecessor(int l,int r,const T &x) const{
		int k=count_less(l,r,x);
		if(!k) return std::nullopt;
		return kth(l,r,k-1+Base);
	}

	std::optional<T> successor(int l,int r,const T &x) const{
		int k=count_below(l,r,alphabet.upper(x));
		if(k==r-l+1) return std::nullopt;
		return kth(l,r,k+Base);
	}
};

template<class T,int Base=0>
auto build_wavelet_matrix(const std::vector<T> &a){
	return WaveletMatrix<T,Base>(a);
}

namespace range_index_detail{
template<class Add,class Remove>
void move_window(int &left,int &right,int l,int r,Add &add,Remove &remove){
	while(left>l) add(--left);
	while(right<r) add(right++);
	while(left<l) remove(left++);
	while(right>r) remove(--right);
}
} // 命名空间 range_index_detail

// 普通莫队。初态为空；加入和删除调用 f(index,value)，report(id) 记录答案。
// 位置和询问编号均从 Base 开始，输入数组和询问列表均紧凑存放。
// 回调可以顺序无关地插入/删除任一位置；结束时维护的是最后访问的窗口。
// std::vector<int> ans(q.size()); int sum=0; mo(a,q,[&](int,int x){sum+=x;},
//     [&](int,int x){sum-=x;},[&](int id){ans[id]=sum;});
template<class T,class Add,class Remove,class Report,int Base=0>
void mo(const std::vector<T> &a,const std::vector<std::pair<int,int>> &q,Add add,Remove remove,Report report){
	static_assert(Base==0||Base==1);
	if(q.empty()) return;
	int n=static_cast<int>(a.size()),block=std::max(1,int(n/std::sqrt(q.size())));
	// 预先计算块号和蛇形顺序，比较器中无需再做除法。
	std::vector<std::array<int,3>> order;
	order.reserve(q.size());
	for(int id=0;id<int(q.size());++id){
		auto [l,r]=q[id];
		l-=Base;
		r-=Base;
		range_index_detail::bounds(l,r,n);
		int x=l/block;
		order.push_back({x,(x&1)?-r:r,id});
	}
	std::sort(order.begin(),order.end());
	auto insert=[&](int i){
		add(i+Base,a[i]);
	};
	auto erase=[&](int i){
		remove(i+Base,a[i]);
	};
	int left=0,right=0;
	for(const auto &key:order){
		int id=key[2];
		range_index_detail::move_window(left,right,q[id].first-Base,q[id].second-Base+1,insert,erase);
		report(id+Base);
	}
}

// 带单点赋值的莫队。修改给出 {下标,新值}，询问 {l,r,t} 看前 t 次修改后的序列。
// t 是操作次数，始终允许为 0。位置和询问编号均从 Base 开始。
// 例：mo_updates(a,{{1,7}},{{0,2,0},{0,2,1}},add,remove,report);
template<class T,class Add,class Remove,class Report,int Base=0>
void mo_updates(std::vector<T> a,std::vector<std::pair<int,T>> updates,const std::vector<std::array<int,3>> &q,
    Add add,Remove remove,Report report){
	static_assert(Base==0||Base==1);
	int n=static_cast<int>(a.size()),block=std::max(1,static_cast<int>(std::pow(n,2.0/3)));
	std::vector<std::array<int,4>> order;
	order.reserve(q.size());
	for(auto &u:updates){
		u.first-=Base;
		assert(0<=u.first&&u.first<n);
		(void)u;
	}
	for(int id=0;id<int(q.size());++id){
		auto [l,r,t]=q[id];
		l-=Base;
		r-=Base;
		range_index_detail::bounds(l,r,n);
		assert(0<=t&&static_cast<std::size_t>(t)<=updates.size());
		int x=l/block,y=r<0?-1:r/block;
		order.push_back({x,(x&1)?-y:y,((x^y)&1)?-t:t,id});
	}
	std::sort(order.begin(),order.end());
	int left=0,right=0,time=0;
	auto insert=[&](int i){
		add(i+Base,std::as_const(a)[i]);
	};
	auto erase=[&](int i){
		remove(i+Base,std::as_const(a)[i]);
	};
	auto toggle=[&](int t){
		auto &change=updates[t];
		int p=change.first;
		bool active=left<=p&&p<right;
		if(active) erase(p);
		T old=std::move(a[p]);
		a[p]=std::move(change.second);
		change.second=std::move(old);
		if(active) insert(p);
	};
	for(const auto &key:order){
		int id=key[3];
		auto [l,r,t]=q[id];
		while(time<t) toggle(time++);
		while(time>t) toggle(--time);
		range_index_detail::move_window(left,right,l-Base,r-Base+1,insert,erase);
		report(id+Base);
	}
}
} // 命名空间 seq
} // 命名空间 cp

namespace cp{
template<class T,int Base>
template<class Op>
auto Sequence<T,Base>::build_st(Op op) const{
	return seq::build_st<T,Op,Base>(a,std::move(op));
}

template<class T,int Base>
auto Sequence<T,Base>::build_fenwick() const{
	return seq::build_fenwick<T,Base>(a);
}

template<class T,int Base>
template<class Op>
auto Sequence<T,Base>::build_segtree(Op op,T identity) const{
	return seq::build_segtree<T,Op,Base>(a,std::move(op),std::move(identity));
}

template<class T,int Base>
template<class Tag>
auto Sequence<T,Base>::build_lazy_segtree() const{
	return seq::build_lazy_segtree<T,Tag,T,Base>(a);
}

template<class T,int Base>
template<class Info,class Tag>
auto Sequence<T,Base>::build_lazy_segtree() const{
	return seq::build_lazy_segtree<Info,Tag,T,Base>(a);
}

template<class T,int Base>
auto Sequence<T,Base>::build_persistent_segtree() const{
	return seq::build_persistent_segtree<T,Base>(a);
}

template<class T,int Base>
auto Sequence<T,Base>::build_wavelet_matrix() const{
	return seq::build_wavelet_matrix<T,Base>(a);
}

template<class T,int Base>
template<class Add,class Remove,class Report>
void Sequence<T,Base>::mo_query(
    const std::vector<std::pair<int,int>> &qs,Add add,Remove remove,Report report) const{
	seq::mo<T,Add,Remove,Report,Base>(a,qs,std::move(add),std::move(remove),std::move(report));
}

template<class T,int Base>
template<class Add,class Remove,class Report>
void Sequence<T,Base>::mo_query(const std::vector<std::pair<int,T>> &updates,
    const std::vector<std::array<int,3>> &qs,Add add,Remove remove,Report report) const{
	seq::mo_updates<T,Add,Remove,Report,Base>(a,updates,qs,std::move(add),std::move(remove),std::move(report));
}

template<class T,int Base>
auto Sequence<T,Base>::build_range_fenwick() const{
	return RangeFenwick<T,std::multiplies<>,Base>(a);
}
} // 命名空间 cp

#endif

#ifndef OTOMACHI_STRING_BASIC_HPP
#define OTOMACHI_STRING_BASIC_HPP

// cp::String s("ababa",1); auto p=s.kmp_find("aba"); 返回 {1,3}。默认从 0 开始。
// 不加占位符。s[i] 使用指定的起始下标，底层字符串与返回的长度表始终紧凑存放。
// 每组接口上方标明实现文件。复制对应文件即可，已经贴过的部分会自动跳过。
namespace cp{
struct String{
	std::string s;
	int base=0;

	String()=default;
	explicit String(std::string str,int first=0):s(std::move(str)),base(first){
		assert(first==0||first==1);
	}
	int size() const{return int(s.size());}
	bool empty() const{return s.empty();}
	char &operator[](int i){return s[i-base];}
	char operator[](int i) const{return s[i-base];}
	void read(std::istream &in=std::cin){in>>s;}
	void print(std::ostream &out=std::cout) const{out<<s<<'\n';}
	bool is_palindrome() const{return std::equal(s.begin(),s.begin()+size()/2,s.rbegin());}

	// 扩展 string/kmp.hpp
	auto min_period() const;
	auto kmp_pi() const;
	auto kmp_find(std::string_view pattern) const;
	auto z_func() const;

	// 扩展 string/manacher.hpp
	auto manacher() const;

	// 扩展 string/hash.hpp
	auto rolling_hash() const;

	// 扩展 string/suffix.hpp
	auto suffix_array() const;

	// 扩展 string/lyndon.hpp
	auto min_rotation() const;
	auto lyndon_factorization() const;

	// 扩展 string/automaton/sam.hpp
	auto build_sam() const;

	// 扩展 string/automaton/pam.hpp
	auto build_pam() const;

	// 扩展 string/automaton/ac.hpp
	static auto build_ac_automaton(const std::vector<std::string> &patterns);
	// 扩展结束
};
} // 命名空间 cp

#endif

#ifndef OTOMACHI_STRING_KMP_HPP
#define OTOMACHI_STRING_KMP_HPP

namespace cp::seq{
// 字符也可以是任意可比较的序列元素。前缀函数和 Z 函数只存长度，不加占位。
template<class S>
std::vector<int> kmp_pi(const S &s){
	std::vector<int> p(s.size());
	for(int i=1,j=0;i<int(s.size());++i){
		while(j&&!(s[i]==s[j])) j=p[j-1];
		if(s[i]==s[j]) ++j;
		p[i]=j;
	}
	return p;
}

// 最小正周期允许最后一段不完整。空串返回 0；整段重复另检查 size()%period。
template<class S>
int min_period(const S &s){
	return s.empty()?0:int(s.size())-kmp_pi(s).back();
}

template<class S,class P>
std::vector<int> kmp_find(const S &s,const P &pattern,int base=0){
	assert(base==0||base==1);
	std::vector<int> hits;
	if(pattern.size()>s.size()) return hits;
	if(pattern.empty()){
		hits.resize(s.size()+1);
		std::iota(hits.begin(),hits.end(),base);
		return hits;
	}
	auto p=kmp_pi(pattern);
	for(int i=0,j=0;i<int(s.size());++i){
		while(j&&!(s[i]==pattern[j])) j=p[j-1];
		if(s[i]==pattern[j]) ++j;
		if(j==int(p.size())){
			hits.push_back(i+1-j+base);
			j=p[j-1];
		}
	}
	return hits;
}

template<class S>
std::vector<int> z_func(const S &s){
	int n=s.size();
	std::vector<int> z(n);
	if(n) z[0]=n;
	for(int i=1,l=0,r=0;i<n;++i){
		if(i<r){
			// 匹配在已知区间内结束，无需再比较右端字符。
			z[i]=z[i-l];
			if(z[i]<r-i) continue;
			z[i]=r-i;
		}
		while(i+z[i]<n&&s[z[i]]==s[i+z[i]]) ++z[i];
		if(i+z[i]>r) l=i,r=i+z[i];
	}
	return z;
}
} // 命名空间 cp::seq

namespace cp{
inline auto String::min_period() const{return seq::min_period(s);}
inline auto String::kmp_pi() const{return seq::kmp_pi(s);}
inline auto String::kmp_find(std::string_view pattern) const{return seq::kmp_find(s,pattern,base);}
inline auto String::z_func() const{return seq::z_func(s);}
} // 命名空间 cp

#endif

#ifndef OTOMACHI_STRING_MANACHER_HPP
#define OTOMACHI_STRING_MANACHER_HPP

namespace cp::seq{
struct Radii{
	std::vector<int> odd,even;
};

// 只存半径。原串位置 i 的奇、偶半径分别在 odd[i-base]、even[i-base]。
// 半径 k 对应的奇、偶区间分别为 [i-k+1,i+k-1]、[i-k,i+k-1]。O(n)。
template<class S>
Radii manacher(const S &s){
	const int n=s.size();
	Radii d{std::vector<int>(n),std::vector<int>(n)};
	for(int parity=0;parity<=1;++parity){
		auto &a=parity?d.even:d.odd;
		for(int i=0,l=0,r=-1;i<n;++i){
			int k=i>r?1-parity:std::min(a[l+(r-i)+parity],r-i+1);
			while(i-k-parity>=0&&i+k<n&&s[i-k-parity]==s[i+k]) ++k;
			a[i]=k;
			if(i+k-1>r){
				l=i-k+1-parity;
				r=i+k-1;
			}
		}
	}
	return d;
}
} // 命名空间 cp::seq

namespace cp{
inline auto String::manacher() const{return seq::manacher(s);}
} // 命名空间 cp

#endif

#ifndef OTOMACHI_STRING_HASH_HPP
#define OTOMACHI_STRING_HASH_HPP

namespace cp::seq{
class DoubleHash{
	static constexpr std::array<unsigned,2> mods{1000000007,1000000009};
	static constexpr unsigned base=911382323;
	using Pair=std::array<unsigned,2>;
	std::vector<Pair> p_,h_;
	int first_;

public:
	template<class S,class Encode>
	DoubleHash(const S &s,Encode encode,int first=0):p_(s.size()+1),h_(s.size()+1),first_(first){
		assert(first==0||first==1);
		p_[0]={1,1};
		for(std::size_t i=0;i<s.size();++i){
			std::uint64_t x=encode(s[i]); // 混合高低位；调用者可传自己的字符编码
			x+=0x9e3779b97f4a7c15ULL;
			x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL;
			x=(x^(x>>27))*0x94d049bb133111ebULL;
			x^=x>>31;
			for(int j=0;j<2;++j){
				p_[i+1][j]=std::uint64_t(p_[i][j])*base%mods[j];
				h_[i+1][j]=(std::uint64_t(h_[i][j])*base+x%mods[j]+1)%mods[j];
			}
		}
	}

	int size() const{return int(h_.size())-1;}

	// 闭区间；get(l,l-1) 为空串。比较结果有哈希碰撞可能。
	Pair get(int l,int r) const{
		l-=first_;
		r-=first_;
		assert(0<=l&&l<=r+1&&r<size());
		Pair ans{};
		for(int j=0;j<2;++j){
			unsigned cut=std::uint64_t(h_[l][j])*p_[r+1-l][j]%mods[j];
			ans[j]=(h_[r+1][j]+mods[j]-cut)%mods[j];
		}
		return ans;
	}

	// 两个后缀的 LCP 用区间哈希二分，O(log n)，可跨使用相同编码的两个对象。
	int lcp(int i,const DoubleHash &other,int j) const{
		assert(first_<=i&&i-first_<=size()&&other.first_<=j&&j-other.first_<=other.size());
		int lo=0,hi=std::min(size()-(i-first_),other.size()-(j-other.first_));
		if(this==&other&&i==j) return hi;
		if(!hi||get(i,i)!=other.get(j,j)) return 0;
		lo=1;
		while(lo<hi){
			int m=lo+(hi-lo+1)/2;
			if(get(i,i+m-1)==other.get(j,j+m-1))
				lo=m;
			else
				hi=m-1;
		}
		return lo;
	}

	int lcp(int i,int j) const{return lcp(i, *this,j);}
};

template<class S,class Encode=std::hash<typename S::value_type>>
DoubleHash rolling_hash(const S &s,Encode encode={},int first=0){
	return DoubleHash(s,std::move(encode),first);
}
} // 命名空间 cp::seq

namespace cp{
inline auto String::rolling_hash() const{return seq::rolling_hash(s,std::hash<char>{},base);}
} // 命名空间 cp

#endif

#ifndef OTOMACHI_STRING_SUFFIX_HPP
#define OTOMACHI_STRING_SUFFIX_HPP

namespace cp::seq{
class SuffixLCP{
	std::vector<int> rank_;
	int base_;
	std::vector<std::vector<int>> table_;

public:
	SuffixLCP(const std::vector<int> &rank,const std::vector<int> &height,int base=0):rank_(rank),base_(base){
		assert(base==0||base==1);
		int n=rank.size();
		table_.push_back(height);
		for(int k=1;(1LL<<k)<=n;++k){
			int half=1<<(k-1),count=n-2*half+1;
			std::vector<int> row(count);
			for(int i=0;i<count;++i) row[i]=std::min(table_.back()[i],table_.back()[i+half]);
			table_.push_back(std::move(row));
		}
	}

	int query(int i,int j) const{
		int n=rank_.size();
		if(!n){
			assert(i==j&&(i==0||i==1));
			return 0;
		}
		i-=base_;
		j-=base_;
		assert(0<=i&&i<=n&&0<=j&&j<=n);
		if(i==j) return n-i;
		if(i==n||j==n) return 0;
		int l=rank_[i],r=rank_[j];
		if(l>r) std::swap(l,r);
		int k=31-__builtin_clz(unsigned(r-l));
		return std::min(table_[k][l+1],table_[k][r-(1<<k)+1]);
	}
};

struct SuffixData{
	// sa[r] 是第 r 小后缀的起点。rank[sa[r]-base]==r，r 始终从 0 开始。
	std::vector<int> sa,rank,height;

	// 按需建 height 的 RMQ，O(n log n) 时间与空间，随后 query(i,j) 精确 O(1)。
	// 原串是第 rank[0] 小的后缀，其起点就是 base。仍可用三个变量结构化绑定。
	SuffixLCP lcp_index() const{return SuffixLCP(rank,height,sa.empty()?0:sa[rank[0]]);}
};

// 字节串用 SA-IS 在线性时间内构建，其他序列先离散化。height[r]=LCP(sa[r-1],sa[r])。
namespace suffix_detail{
// 输入以唯一最小的 0 结尾。先排出各桶中的 LMS 后缀，再由左右两次扫描诱导其余后缀。
inline std::vector<int> induced(const std::vector<int> &key,int alphabet){
	const int n=int(key.size());
	if(n==1) return {0};
	std::vector<unsigned char> small(n);
	small.back()=1;
	for(int i=n-2;i>=0;--i) small[i]=key[i]==key[i+1]?small[i+1]:key[i]<key[i+1];
	auto is_lms=[&](int i){
		return i>0&&small[i]&&!small[i-1];
	};

	std::vector<int> lms,boundary(alphabet+1),cur(alphabet),sa(n);
	for(int i=0;i<n;++i){
		++boundary[key[i]+1];
		if(is_lms(i)) lms.push_back(i);
	}
	std::partial_sum(boundary.begin(),boundary.end(),boundary.begin());
	auto induce=[&](const std::vector<int> &order){
		std::fill(sa.begin(),sa.end(),-1);
		std::copy(boundary.begin()+1,boundary.end(),cur.begin());
		for(auto it=order.rbegin();it!=order.rend();++it) sa[--cur[key[*it]]]=*it;
		std::copy_n(boundary.begin(),alphabet,cur.begin());
		for(int i=0;i<n;++i){
			int j=sa[i]-1;
			if(j>=0&&!small[j]) sa[cur[key[j]]++]=j;
		}
		std::copy(boundary.begin()+1,boundary.end(),cur.begin());
		for(int i=n-1;i>=0;--i){
			int j=sa[i]-1;
			if(j>=0&&small[j]) sa[--cur[key[j]]]=j;
		}
	};
	induce(lms);
	if(lms.size()==1) return sa;

	// LMS 位置不相邻，可用 i/2 存放编号。子串包含下一个 LMS 字符。
	auto equal=[&](int a,int b){
		for(int d=0;;++d){
			if(key[a+d]!=key[b+d]||small[a+d]!=small[b+d]) return false;
			if(d&&is_lms(a+d)) return true;
		}
	};
	std::vector<int> name((n+1)/2);
	int last=-1,classes=0;
	for(int i:sa){
		if(!is_lms(i)) continue;
		if(last<0||!equal(last,i)) ++classes;
		name[i/2]=classes-1;
		last=i;
	}
	std::vector<int> order(lms.size());
	if(classes==int(lms.size())){
		for(int i:lms) order[name[i/2]]=i;
	} else{
		for(size_t i=0;i<lms.size();++i) order[i]=name[lms[i]/2];
		order=induced(order,classes);
		for(int &i:order) i=lms[i];
	}
	induce(order);
	return sa;
}
} // 命名空间 suffix_detail

template<class S,class Sort>
SuffixData make_suffix_array(const S &s,Sort sort_indices,int base=0){
	assert(base==0||base==1);
	int n=s.size();
	SuffixData out;
	if(!n) return out;
	auto &a=out.sa;
	auto &rk=out.rank;
	std::vector<int> key(n+1);
	int classes=0;
	using T=std::decay_t<decltype(s[0])>;
	if constexpr(std::is_integral_v<T>&&sizeof(T)==1){
		// char 的符号性因平台而异，保留元素自身的比较规则。
		for(int i=0;i<n;++i) key[i]=int(s[i])-int(std::numeric_limits<T>::min())+1;
		classes=256;
	} else{
		auto order=sort_indices(s);
		int last=-1;
		for(int i:order){
			if(last<0||s[last]<s[i]) ++classes;
			key[i]=classes;
			last=i;
		}
		if(classes==n) a=std::move(order);
	}
	if(a.empty()){
		a=suffix_detail::induced(key,classes+1);
		a.erase(a.begin()); // 去掉空后缀
	}
	rk.resize(n);
	out.height.resize(n);
	for(int i=0;i<n;++i) rk[a[i]]=i;
	for(int i=0,k=0;i<n;++i){
		int r=rk[i];
		if(!r){
			k=0;
			continue;
		}
		int j=a[r-1];
		while(i+k<n&&j+k<n&&s[i+k]==s[j+k]) ++k;
		out.height[r]=k;
		if(k) --k;
	}
	if(base)
		for(int &x:a) ++x;
	return out;
}

template<class S>
SuffixData suffix_array(const S &s,int base=0){
	return make_suffix_array(
	    s,
	    [](const auto &v){
		    std::vector<int> order(v.size());
		    std::iota(order.begin(),order.end(),0);
		    std::sort(order.begin(),order.end(),[&](int i,int j){return v[i]<v[j];});
		    return order;
	    },
	    base);
}
} // 命名空间 cp::seq

namespace cp{
inline auto String::suffix_array() const{return seq::suffix_array(s,base);}
} // 命名空间 cp

#endif

#ifndef OTOMACHI_STRING_LYNDON_HPP
#define OTOMACHI_STRING_LYNDON_HPP

namespace cp::seq{
template<class S>
int min_rotation(const S &s,int base=0){
	assert(base==0||base==1);
	const int n=s.size();
	if(!n) return base;
	int i=0,j=1,k=0;
	while(i<n&&j<n&&k<n){
		const auto &x=s[(std::size_t(i)+k)%n];
		const auto &y=s[(std::size_t(j)+k)%n];
		if(x==y){
			++k;
			continue;
		}
		if(y<x){
			i+=k+1;
			if(i==j) ++i;
		} else{
			j+=k+1;
			if(i==j) ++j;
		}
		k=0;
	}
	return std::min(i,j)+base;
}

// Duval，返回字典序非增的 Lyndon 因子的闭区间，O(n)。
template<class S>
std::vector<std::pair<int,int>> lyndon(const S &s,int base=0){
	assert(base==0||base==1);
	std::vector<std::pair<int,int>> out;
	int n=s.size();
	for(int i=0;i<n;){
		int j=i+1,k=i;
		while(j<n&&!(s[j]<s[k])){
			k=s[k]==s[j]?k+1:i;
			++j;
		}
		int len=j-k;
		while(i<=k){
			out.emplace_back(i+base,i+len-1+base);
			i+=len;
		}
	}
	return out;
}
} // 命名空间 cp::seq

namespace cp{
inline auto String::min_rotation() const{return seq::min_rotation(s,base);}
inline auto String::lyndon_factorization() const{return seq::lyndon(s,base);}
} // 命名空间 cp

#endif

#ifndef OTOMACHI_STRING_AUTOMATON_AUTOMATON_NODE_HPP
#define OTOMACHI_STRING_AUTOMATON_AUTOMATON_NODE_HPP

// 首次出现的右端点 first_end 随原串下标变化，虚根保留 -1。自动机状态号不变。
namespace cp::seq{
template<class T>
struct AutomatonNode{
	std::map<T,int> next;
	int link=-1,len=0,occ=0,first_end=-1;
};
} // 命名空间 cp::seq

#endif

#ifndef OTOMACHI_STRING_AUTOMATON_SAM_HPP
#define OTOMACHI_STRING_AUTOMATON_SAM_HPP

namespace cp::seq{
template<class S>
auto build_sam(const S &s,int base=0){
	assert(base==0||base==1);
	using Node=AutomatonNode<typename S::value_type>;
	std::vector<Node> a(1);
	a.reserve(2*s.size()+1);
	int last=0;
	for(int i=0;i<int(s.size());++i){
		const auto &c=s[i];
		int u=a.size();
		a.emplace_back();
		a[u].len=a[last].len+1;
		a[u].occ=1;
		a[u].first_end=i+base;
		int p=last;
		int target=-1;
		while(p!=-1){
			auto [it,inserted]=a[p].next.try_emplace(c,u);
			if(!inserted){
				target=it->second;
				break;
			}
			p=a[p].link;
		}
		if(p==-1)
			a[u].link=0;
		else{
			int q=target;
			if(a[q].len==a[p].len+1)
				a[u].link=q;
			else{
				int v=a.size();
				a.push_back(a[q]);
				a[v].len=a[p].len+1;
				a[v].occ=0;
				while(p!=-1){
					auto it=a[p].next.find(c);
					if(it==a[p].next.end()||it->second!=q) break;
					it->second=v;
					p=a[p].link;
				}
				a[q].link=a[u].link=v;
			}
		}
		last=u;
	}
	std::vector<int> cnt(s.size()+1),order(a.size());
	for(auto &v:a) ++cnt[v.len];
	std::partial_sum(cnt.begin(),cnt.end(),cnt.begin());
	for(int u=0;u<int(a.size());++u) order[--cnt[a[u].len]]=u;
	for(int i=int(order.size())-1;i>0;--i){
		int u=order[i];
		a[a[u].link].occ+=a[u].occ;
	}
	return a;
}
} // 命名空间 cp::seq

namespace cp{
inline auto String::build_sam() const{return seq::build_sam(s,base);}
} // 命名空间 cp

#endif

#ifndef OTOMACHI_STRING_AUTOMATON_PAM_HPP
#define OTOMACHI_STRING_AUTOMATON_PAM_HPP

namespace cp::seq{
// PAM 的 0、1 分别为长度 -1、0 的虚根；真实节点从 2 开始。O(n log |Σ|)。
template<class S>
auto build_pam(const S &s,int base=0){
	assert(base==0||base==1);
	using Node=AutomatonNode<typename S::value_type>;
	std::vector<Node> a(2);
	a.reserve(s.size()+2);
	a[0].len=-1;
	a[0].link=a[1].link=0;
	int last=1;
	for(int i=0;i<int(s.size());++i){
		auto fit=[&](int u){
			while(i-a[u].len-1<0||!(s[i-a[u].len-1]==s[i])) u=a[u].link;
			return u;
		};
		int p=fit(last);
		auto it=a[p].next.find(s[i]);
		if(it!=a[p].next.end())
			last=it->second;
		else{
			int u=a.size();
			a.emplace_back();
			a[u].len=a[p].len+2;
			a[u].first_end=i+base;
			a[u].link=a[u].len==1?1:a[fit(a[p].link)].next.at(s[i]);
			a[p].next[s[i]]=u;
			last=u;
		}
		++a[last].occ;
	}
	for(int u=int(a.size())-1;u>=2;--u) a[a[u].link].occ+=a[u].occ;
	return a;
}
} // 命名空间 cp::seq

namespace cp{
inline auto String::build_pam() const{return seq::build_pam(s,base);}
} // 命名空间 cp

#endif

#ifndef OTOMACHI_STRING_AUTOMATON_AC_HPP
#define OTOMACHI_STRING_AUTOMATON_AC_HPP

namespace cp::seq{
template<class T>
struct ACAutomaton{
	struct Node{
		std::map<T,int> next;
		int fail=0;
	};

	std::vector<Node> a{1};
	std::vector<int> order{0},terminal;

	int step(int u,const T &c) const{
		while(true){
			auto it=a[u].next.find(c);
			if(it!=a[u].next.end()) return it->second;
			if(!u) return 0;
			u=a[u].fail;
		}
	}

	// 按模式输入顺序给出现次数；可重叠，重复模式分别计数，空模式出现 n+1 次。
	template<class S>
	std::vector<int> count(const S &text) const{
		std::vector<int> freq(a.size()),out;
		out.reserve(terminal.size());
		int u=0;
		freq[0]=1;
		for(const auto &c:text){
			u=step(u,c);
			++freq[u];
		}
		for(int i=int(order.size())-1;i>0;--i) freq[a[order[i]].fail]+=freq[order[i]];
		for(int v:terminal) out.push_back(freq[v]);
		return out;
	}
};

template<class Patterns>
auto build_ac(const Patterns &patterns){
	using T=typename Patterns::value_type::value_type;
	ACAutomaton<T> ac;
	for(const auto &pat:patterns){
		int u=0;
		for(const auto &c:pat){
			auto [it,inserted]=ac.a[u].next.try_emplace(c,int(ac.a.size()));
			u=it->second;
			if(inserted) ac.a.emplace_back();
		}
		ac.terminal.push_back(u);
	}
	ac.order.reserve(ac.a.size());
	for(std::size_t i=0;i<ac.order.size();++i){
		int u=ac.order[i];
		for(const auto &e:ac.a[u].next){
			int v=e.second;
			ac.a[v].fail=u?ac.step(ac.a[u].fail,e.first):0;
			ac.order.push_back(v);
		}
	}
	return ac;
}
} // 命名空间 cp::seq

namespace cp{
inline auto String::build_ac_automaton(const std::vector<std::string> &patterns){return seq::build_ac(patterns);}
} // 命名空间 cp

#endif

#ifndef OTOMACHI_STRING_ALL_HPP
#define OTOMACHI_STRING_ALL_HPP

#endif

#ifndef OTOMACHI_SEQUENCE_STRING_HPP
#define OTOMACHI_SEQUENCE_STRING_HPP

namespace cp{
template<class T,int Base>
auto Sequence<T,Base>::kmp_pi() const{
	return seq::kmp_pi(a);
}

template<class T,int Base>
auto Sequence<T,Base>::kmp_find(const Sequence &pattern) const{
	return seq::kmp_find(a,pattern.a,Base);
}

template<class T,int Base>
auto Sequence<T,Base>::z_func() const{
	return seq::z_func(a);
}

template<class T,int Base>
auto Sequence<T,Base>::manacher() const{
	return seq::manacher(a);
}

template<class T,int Base>
auto Sequence<T,Base>::rolling_hash() const{
	return seq::rolling_hash(a,std::hash<T>{},Base);
}

template<class T,int Base>
template<class Encode>
auto Sequence<T,Base>::rolling_hash(Encode encode) const{
	return seq::rolling_hash(a,std::move(encode),Base);
}

template<class T,int Base>
auto Sequence<T,Base>::suffix_array() const{
	return seq::make_suffix_array(a,[](const auto &v){return seq::arg_sort(v);},Base);
}

template<class T,int Base>
auto Sequence<T,Base>::build_sam() const{
	return seq::build_sam(a,Base);
}

template<class T,int Base>
auto Sequence<T,Base>::build_pam() const{
	return seq::build_pam(a,Base);
}

template<class T,int Base>
auto Sequence<T,Base>::build_ac_automaton(const std::vector<std::vector<T>> &patterns){
	return seq::build_ac(patterns);
}

template<class T,int Base>
auto Sequence<T,Base>::min_rotation() const{
	return seq::min_rotation(a,Base);
}

template<class T,int Base>
auto Sequence<T,Base>::lyndon_factorization() const{
	return seq::lyndon(a,Base);
}

template<class T,int Base>
int Sequence<T,Base>::min_period() const{
	return seq::min_period(a);
}
} // 命名空间 cp

#endif

#ifndef OTOMACHI_POLYNOMIAL_BASIC_HPP
#define OTOMACHI_POLYNOMIAL_BASIC_HPP

// a[i] 是 x^i 的系数。保留末尾的零，方便指定形式幂级数项数。
// cp::Polynomial<long long> f{1,2,3}; auto d=f.derivative(); // f.eval(2)==17，d 的系数为 {2,6}
// 基础运算沿用系数类型 T。需要模卷积时粘贴 polynomial/ntt.hpp，使用 f.ntt_mul(g,mod)。
namespace cp{
// Base 只影响 [] 等位置接口。coeff(i) 始终取 x^i 的系数。
template<class T,int Base=0>
struct Polynomial:Sequence<T,Base>{
	using Sequence<T,Base>::Sequence;
	using Sequence<T,Base>::a;
	using Sequence<T,Base>::size;

	template<class Input=std::istream>
	static Polynomial read(int n,Input &in=std::cin){
		return Polynomial(Sequence<T,Base>::read(n,in).a);
	}

	// 零多项式的次数为 -1。越界的项一律视为零。
	int degree() const{
		int i=size()-1;
		while(i>=0&&a[i]==T{}) --i;
		return i;
	}

	void trim(){a.resize(degree()+1);}
	T coeff(int i) const{return i>=0&&i<size()?a[i]:T{};}

	// 保留前 n 项，缺项补零。
	Polynomial prefix(int n) const{
		if(n<0) throw std::invalid_argument("negative series length");
		Polynomial f(n);
		std::copy_n(a.begin(),std::min(n,size()),f.a.begin());
		return f;
	}

	T eval(const T &x) const{
		T v{};
		for(int i=size();i-->0;) v=v*x+a[i];
		return v;
	}

	Polynomial derivative() const{
		Polynomial d(std::max(0,size()-1));
		for(int i=1;i<size();++i) d.a[i-1]=a[i]*T(i);
		return d;
	}

	Polynomial &operator+=(const Polynomial &b){
		if(size()<b.size()) this->resize(b.size());
		for(int i=0;i<b.size();++i) a[i]=a[i]+b.a[i];
		return *this;
	}

	Polynomial &operator-=(const Polynomial &b){
		if(size()<b.size()) this->resize(b.size());
		for(int i=0;i<b.size();++i) a[i]=a[i]-b.a[i];
		return *this;
	}

	friend Polynomial operator+(Polynomial a,const Polynomial &b){
		a+=b;
		return a;
	}

	friend Polynomial operator-(Polynomial a,const Polynomial &b){
		a-=b;
		return a;
	}
};
} // 命名空间 cp

#endif

#ifndef OTOMACHI_POLYNOMIAL_TRANSFORM_SIZE_HPP
#define OTOMACHI_POLYNOMIAL_TRANSFORM_SIZE_HPP

// FFT、NTT、FWT 都补齐到不小于所需长度的最小二次幂。
namespace cp::seq::poly_detail{
inline std::size_t padded(std::size_t need){
	std::size_t n=1;
	while(n<need){
		if(n>std::numeric_limits<std::size_t>::max()/2) throw std::length_error("transform too large");
		n*=2;
	}
	return n;
}
} // 命名空间 cp::seq::poly_detail

#endif

#ifndef OTOMACHI_POLYNOMIAL_FFT_HPP
#define OTOMACHI_POLYNOMIAL_FFT_HPP

// cp::Polynomial<int> f{1,2},g{3,4}; auto h=f.fft_mul(g); // {3,10,8}
namespace cp::seq{
namespace poly_detail{
template<class V>
void bit_reverse(V &a){
	for(std::size_t i=1,j=0;i<a.size();++i){
		auto k=a.size()/2;
		for(;j&k;k/=2) j^=k;
		j^=k;
		if(i<j) std::swap(a[i],a[j]);
	}
}
} // 命名空间 poly_detail

// FFT：浮点序列返回 long double，整数序列四舍五入到 long long。
// 系数过大时浮点误差可超过 0.5；需要严格模运算时使用 ntt_mul。O(N log N)。
template<class S,class R>
auto fft_mul(const S &a,const R &b){
	using A=typename S::value_type;
	using B=typename R::value_type;
	using Out=std::conditional_t<std::is_integral_v<A>&&std::is_integral_v<B>,long long,long double>;
	using C=std::complex<long double>;
	std::vector<Out> ans;
	if(a.empty()||b.empty()) return ans;
	auto n=poly_detail::padded(a.size()+b.size()-1);
	std::vector<C> f(n),g(n);
	for(std::size_t i=0;i<a.size();++i) f[i]=static_cast<long double>(a[i]);
	for(std::size_t i=0;i<b.size();++i) g[i]=static_cast<long double>(b[i]);
	auto transform=[&](std::vector<C> &x,bool inverse){
		poly_detail::bit_reverse(x);
		for(std::size_t h=1;h<n;h*=2){
			long double angle=(inverse?-1:1)*std::acos(-1.0L)/h;
			C step=std::polar(1.0L,angle);
			for(std::size_t i=0;i<n;i+=2*h){
				C w=1;
				for(std::size_t j=0;j<h;++j){
					C s=x[i+j],t=x[i+h+j]*w;
					x[i+j]=s+t;
					x[i+h+j]=s-t;
					w*=step;
				}
			}
		}
	};
	transform(f,false);
	transform(g,false);
	for(std::size_t i=0;i<n;++i) f[i]*=g[i];
	transform(f,true);
	ans.resize(a.size()+b.size()-1);
	for(std::size_t i=0;i<ans.size();++i){
		long double x=f[i].real()/n;
		if constexpr(std::is_integral_v<Out>){
			x=std::round(x);
			if(x<-std::ldexp(1.0L,63)||x>=std::ldexp(1.0L,63))
				throw std::overflow_error("FFT coefficient out of range");
			ans[i]=static_cast<long long>(x);
		} else
			ans[i]=x;
	}
	return ans;
}
} // 命名空间 cp::seq

namespace cp{
template<class T,int Base>
auto Sequence<T,Base>::fft_mul(const Sequence &b) const{
	return seq::fft_mul(a,b.a);
}
} // 命名空间 cp

#endif

#ifndef OTOMACHI_POLYNOMIAL_FWT_HPP
#define OTOMACHI_POLYNOMIAL_FWT_HPP

// cp::Polynomial<long long> f{1,2},g{3,4}; auto h=f.fwt_xor(g); // {11,10}
namespace cp::seq{
namespace poly_detail{
enum class BitOp{Or,And,Xor};

// 只有模整数可以把除法换成乘逆元。大整数等自定义类型要逐层精确除以 2。
template<class T,class=void>
inline constexpr bool modular=false;
template<class T>
inline constexpr bool modular<T,std::void_t<decltype(T::mod()),decltype(std::declval<T>().inv())>> = true;

template<BitOp op,bool inverse,class T>
void bit_transform(std::vector<T> &a){
	for(std::size_t k=1;k<a.size();k*=2)
		for(std::size_t i=0;i<a.size();i+=2*k)
			for(std::size_t j=0;j<k;++j){
				T x=a[i+j],y=a[i+j+k];
				if constexpr(op==BitOp::Or){
					a[i+j+k]=inverse?y-x:y+x;
				} else if constexpr(op==BitOp::And){
					a[i+j]=inverse?x-y:x+y;
				} else if constexpr(std::is_integral_v<T>){
					using W=std::conditional_t<(sizeof(T)<=4),long long,__int128>;
					W u=W(x)+y,v=W(x)-y;
					if(inverse){
						u/=2;
						v/=2;
					}
					if(u<std::numeric_limits<T>::lowest()||u>std::numeric_limits<T>::max()||
					    v<std::numeric_limits<T>::lowest()||v>std::numeric_limits<T>::max())
						throw std::overflow_error("FWT coefficient out of range");
					a[i+j]=T(u);
					a[i+j+k]=T(v);
				} else{
					a[i+j]=x+y;
					a[i+j+k]=x-y;
					if constexpr(op==BitOp::Xor&&inverse&&!modular<T>){
						a[i+j]=a[i+j]/T(2);
						a[i+j+k]=a[i+j+k]/T(2);
					}
				}
			}
	// 模域中的逆变换最后统一归一化，一次求逆即可。
	if constexpr(modular<T>&&inverse&&op==BitOp::Xor){
		if(a.size()>1){
			T half=T(1)/T(2),scale=half;
			for(std::size_t k=2;k<a.size();k*=2) scale=scale*half;
			for(T &x:a) x=x*scale;
		}
	}
}

template<BitOp op,class S,class R>
auto bit_convolve(const S &a,const R &b){
	using T=typename S::value_type;
	if(a.empty()||b.empty()) return std::vector<T>{};
	auto n=padded(std::max(a.size(),b.size()));
	std::vector<T> x(a.begin(),a.end()),y(b.begin(),b.end());
	x.resize(n);
	y.resize(n);
	bit_transform<op,false>(x);
	bit_transform<op,false>(y);
	for(std::size_t i=0;i<n;++i) x[i]=x[i]*y[i];
	bit_transform<op,true>(x);
	return x;
}
} // 命名空间 poly_detail

// 位卷积，长度补到不小于两个输入的最小二次幂。整数中间结果须可表示；模域 XOR 要求 2 可逆。
template<class S,class R>
auto fwt_or(const S &a,const R &b){
	return poly_detail::bit_convolve<poly_detail::BitOp::Or>(a,b);
}

template<class S,class R>
auto fwt_and(const S &a,const R &b){
	return poly_detail::bit_convolve<poly_detail::BitOp::And>(a,b);
}

template<class S,class R>
auto fwt_xor(const S &a,const R &b){
	return poly_detail::bit_convolve<poly_detail::BitOp::Xor>(a,b);
}
} // 命名空间 cp::seq

namespace cp{
template<class T,int Base>
auto Sequence<T,Base>::fwt_or(const Sequence &b) const{
	return seq::fwt_or(a,b.a);
}

template<class T,int Base>
auto Sequence<T,Base>::fwt_and(const Sequence &b) const{
	return seq::fwt_and(a,b.a);
}

template<class T,int Base>
auto Sequence<T,Base>::fwt_xor(const Sequence &b) const{
	return seq::fwt_xor(a,b.a);
}
} // 命名空间 cp

#endif

#ifndef OTOMACHI_POLYNOMIAL_MOD_COEFF_HPP
#define OTOMACHI_POLYNOMIAL_MOD_COEFF_HPP

// 系数按升幂给出，模运算的结果规范到 [0,mod)。
namespace cp::seq::poly_detail{
using Poly=std::vector<int>;

inline int inv(int a,int p){
	long long x=a,y=p,u=1,v=0;
	while(y){
		auto q=x/y;
		auto r=x%y;
		x=y;
		y=r;
		auto t=u-q*v;
		u=v;
		v=t;
	}
	if(x!=1) throw std::domain_error("coefficient is not invertible");
	return int((u%p+p)%p);
}

inline void check_mod(int p){
	if(p<2) throw std::invalid_argument("expected modulus >= 2");
}

template<class T>
int residue(const T &x,int p){
	if constexpr(std::is_integral_v<T>){
		if constexpr(std::is_signed_v<T>){
			if(x>=0&&x<p) return int(x);
			using Wide=std::conditional_t<(sizeof(T)<=8),long long,__int128>;
			auto r=Wide(x)%p;
			return int(r<0?r+p:r);
		} else
			return int(x%static_cast<unsigned>(p));
	} else
		return int(x.val()%static_cast<unsigned>(p));
}

template<class S>
Poly normalize(const S &s,int p){
	check_mod(p);
	Poly a;
	a.reserve(s.size());
	for(auto x:s) a.push_back(residue(x,p));
	return a;
}
} // 命名空间 cp::seq::poly_detail

#endif

#ifndef OTOMACHI_POLYNOMIAL_NTT_HPP
#define OTOMACHI_POLYNOMIAL_NTT_HPP

// cp::Polynomial<int> f{1,2},g{3,4}; auto h=f.ntt_mul(g,7); // {3,3,1}
namespace cp::seq{
namespace poly_detail{
inline int power(int a,int k,int p){
	long long x=a,r=1;
	for(;k;k>>=1,x=x*x%p)
		if(k&1) r=r*x%p;
	return int(r);
}

// 正变换按频率抽取，逆变换按时间抽取。两者之间保持相同的位逆序，省掉重排。
// roots[h+j] 是长度 2h 时第 j 个旋转因子。较短层的偶数幂直接复用。
template<unsigned P>
struct NTT{
	Poly roots;

	explicit NTT(int len):roots(len){
		if(len<=1) return;
		roots[1]=1;
		for(int h=2;h<len;h*=2){
			unsigned step=power(3,(P-1)/(2*h),P);
			for(int i=h/2;i<h;++i){
				roots[2*i]=roots[i];
				roots[2*i+1]=mul(roots[i],step);
			}
		}
	}

	static unsigned mul(unsigned a,unsigned b){return 1ULL*a*b%P;}

	static unsigned add(unsigned a,unsigned b){
		unsigned x=a+b;
		return x>=P?x-P:x;
	}

	Poly forward(const Poly &src) const{
		int n=int(roots.size());
		Poly a(n);
		for(std::size_t i=0;i<src.size();++i) a[i]=unsigned(src[i])%P;
		for(int h=n/2;h;h/=2)
			for(int i=0;i<n;i+=2*h)
				for(int j=0;j<h;++j){
					unsigned x=a[i+j],y=a[i+j+h];
					a[i+j]=add(x,y);
					a[i+j+h]=mul(x+P-y,roots[h+j]);
				}
		return a;
	}

	void inverse(Poly &a) const{
		int n=int(a.size());
		for(int h=1;h<n;h*=2)
			for(int i=0;i<n;i+=2*h)
				for(int j=0;j<h;++j){
					unsigned x=a[i+j],y=mul(a[i+j+h],roots[h+j]);
					a[i+j]=add(x,y);
					a[i+j+h]=add(x,P-y);
				}
		std::reverse(a.begin()+1,a.end());
		unsigned scale=P-(P-1)/n;
		for(int &x:a) x=mul(x,scale);
	}
};

template<unsigned P>
Poly prime_mul(const Poly &a,const Poly &b,int len){
	NTT<P> plan(len);
	auto f=plan.forward(a);
	if(&a==&b){
		for(int &x:f) x=plan.mul(x,x);
	} else{
		auto g=plan.forward(b);
		for(int i=0;i<len;++i) f[i]=plan.mul(f[i],g[i]);
	}
	plan.inverse(f);
	f.resize(a.size()+b.size()-1);
	return f;
}

inline Poly mul(const Poly &a,const Poly &b,int p){
	if(a.empty()||b.empty()) return {};
	if(std::min(a.size(),b.size())<=16){
		Poly c(a.size()+b.size()-1);
		for(std::size_t i=0;i<a.size();++i)
			for(std::size_t j=0;j<b.size();++j) c[i+j]=int((c[i+j]+1LL*a[i]*b[j])%p);
		return c;
	}
	auto n=padded(a.size()+b.size()-1);
	constexpr int A=167772161,B=469762049,C=1224736769;
	if((p-1)%n==0){
		if(p==998244353) return prime_mul<998244353>(a,b,int(n));
		if(p==A) return prime_mul<A>(a,b,int(n));
		if(p==B) return prime_mul<B>(a,b,int(n));
		if(p==C) return prime_mul<C>(a,b,int(n));
	}
	if(n>(1u<<24)) throw std::length_error("CRT-NTT length exceeds 2^24");
	// 系数非负且有上界。按实际需要选择一个、两个或三个 NTT 素数。
	int max_a=*std::max_element(a.begin(),a.end());
	int max_b=&a==&b?max_a:*std::max_element(b.begin(),b.end());
	const auto bound=__int128(std::min(a.size(),b.size()))*max_a*max_b;
	auto x=prime_mul<A>(a,b,int(n));
	if(bound<A){
		for(int &v:x) v%=p;
		return x;
	}
	auto y=prime_mul<B>(a,b,int(n));
	static const int ib=inv(A,B);
	auto low=[&](std::size_t i){
		long long k=(y[i]-x[i]+B)*1LL*ib%B;
		return x[i]+k*A;
	};
	if(bound<1LL*A*B){
		for(std::size_t i=0;i<x.size();++i) x[i]=int(low(i)%p);
		return x;
	}
	auto z=prime_mul<C>(a,b,int(n));
	static const int ic=inv(int(1LL*A*B%C),C);
	const long long scale=1LL*A*B%p;
	for(std::size_t i=0;i<x.size();++i){
		long long v=low(i);
		long long t=(z[i]-v%C+C)*ic%C;
		x[i]=int((v+scale*t)%p);
	}
	return x;
}

inline Poly trunc_mul(const Poly &a,const Poly &b,int n,int p){
	auto c=mul(a,b,p);
	c.resize(n);
	return c;
}
} // 命名空间 poly_detail

// 任意 2..INT_MAX 模数；常见 NTT 素数直接变换，其他模数按需做多模 CRT。
// 三模 CRT 支持补齐长度 <= 2^24，此范围内整数卷积系数小于三模乘积。
template<class S,class R>
auto ntt_mul(const S &a,const R &b,int mod=998244353){
	auto x=poly_detail::normalize(a,mod);
	if constexpr(std::is_same_v<S,R>)
		if(std::addressof(a)==std::addressof(b)) return poly_detail::mul(x,x,mod);
	return poly_detail::mul(x,poly_detail::normalize(b,mod),mod);
}
} // 命名空间 cp::seq

namespace cp{
template<class T,int Base>
auto Sequence<T,Base>::ntt_mul(const Sequence &b,int mod) const{
	return seq::ntt_mul(a,b.a,mod);
}
} // 命名空间 cp

#endif

#ifndef OTOMACHI_POLYNOMIAL_FPS_HPP
#define OTOMACHI_POLYNOMIAL_FPS_HPP

// n 为保留项数。cp::Polynomial<int> f{1,-1}; auto g=f.poly_inv(4); // {1,1,1,1}
namespace cp::seq{
namespace poly_detail{
inline void trim(Poly &a){
	while(!a.empty()&&!a.back()) a.pop_back();
}

inline void check_n(int n){
	if(n<0) throw std::invalid_argument("negative series length");
}

inline Poly inverse(const Poly &a,int n,int p){
	check_n(n);
	if(n==0) return {};
	if(a.empty()) throw std::domain_error("zero series");
	Poly b{inv(a[0],p)};
	while(int(b.size())<n){
		int k=int(std::min<long long>(n,2LL*b.size()));
		Poly prefix(a.begin(),a.begin()+std::min<std::size_t>(a.size(),k));
		// 对 998244353，循环卷积的回卷只影响已知的低半段。两次乘法共用 b 的频谱。
		if(p==998244353&&b.size()>=32&&b.size()<(1u<<23)){
			int h=int(b.size());
			NTT<998244353> plan(2*h);
			auto u=plan.forward(prefix),v=plan.forward(b);
			for(int i=0;i<2*h;++i) u[i]=plan.mul(u[i],v[i]);
			plan.inverse(u);
			std::fill(u.begin(),u.begin()+h,0);
			u=plan.forward(u);
			for(int i=0;i<2*h;++i) u[i]=plan.mul(u[i],v[i]);
			plan.inverse(u);
			b.resize(k);
			for(int i=h;i<k;++i) b[i]=u[i]?p-u[i]:0;
			continue;
		}
		auto e=trunc_mul(prefix,b,k,p);
		for(auto &x:e)
			if(x) x=p-x;
		e[0]=int((2LL+e[0])%p);
		b=trunc_mul(b,e,k,p);
	}
	return b;
}

inline Poly logarithm(const Poly &a,int n,int p){
	check_n(n);
	if(!n) return {};
	if(a.empty()||a[0]!=1) throw std::domain_error("log requires constant 1");
	Poly dif(std::min<std::size_t>(n,a.size())-1);
	for(int i=0;i<int(dif.size());++i) dif[i]=int(1LL*(i+1)*a[i+1]%p);
	auto q=trunc_mul(dif,inverse(a,n-1,p),n-1,p);
	// 批量求逆只用一次扩展欧几里得；积是单位当且仅当各因子都是单位。
	Poly ans(n);
	ans[0]=1;
	for(int i=1;i<n;++i) ans[i]=int(1LL*ans[i-1]*i%p);
	long long scale=inv(ans.back(),p);
	for(int i=n-1;i>0;--i){
		ans[i]=int(scale*ans[i-1]%p*q[i-1]%p);
		scale=scale*i%p;
	}
	ans[0]=0;
	return ans;
}
} // 命名空间 poly_detail

template<class S>
auto poly_inv(const S &a,int n,int mod=998244353){
	return poly_detail::inverse(poly_detail::normalize(a,mod),n,mod);
}

template<class S>
auto poly_ln(const S &a,int n,int mod=998244353){
	return poly_detail::logarithm(poly_detail::normalize(a,mod),n,mod);
}

// Newton 倍增。exp 要求常数项 0，ln 要求常数项 1；两者都要求 1..n-1 在模数下可逆。
template<class S>
auto poly_exp(const S &a,int n,int mod=998244353){
	auto f=poly_detail::normalize(a,mod);
	poly_detail::check_n(n);
	if(!n) return std::vector<int>{};
	if(!f.empty()&&f[0]) throw std::domain_error("exp requires constant 0");
	std::vector<int> b{1};
	while(int(b.size())<n){
		int k=int(std::min<long long>(n,2LL*b.size()));
		auto e=poly_detail::logarithm(b,k,mod);
		for(int i=0;i<k;++i) e[i]=int(((i<int(f.size())?f[i]:0)-e[i]+(long long)mod)%mod);
		e[0]=1;
		b=poly_detail::trunc_mul(b,e,k,mod);
	}
	return b;
}

// 非负整数幂，含 0^0=1；O(M(n) log(k+1))。不要求模数为质数。
template<class S>
auto poly_pow(const S &a,std::uint64_t k,int n,int mod=998244353){
	auto f=poly_detail::normalize(a,mod);
	poly_detail::check_n(n);
	if(!n) return std::vector<int>{};
	if(int(f.size())>n) f.resize(n);
	poly_detail::trim(f);
	std::vector<int> ans{1};
	if(k&&f.empty()) return std::vector<int>(n);
	auto product=[&](const auto &x,const auto &y){
		auto z=poly_detail::mul(x,y,mod);
		if(int(z.size())>n) z.resize(n);
		poly_detail::trim(z);
		return z;
	};
	for(;k;k>>=1){
		if(k&1) ans=product(ans,f);
		if(k>1) f=product(f,f);
	}
	ans.resize(n);
	return ans;
}

// 返回 {商,余式}，零多项式表示为空；除式首项系数须为单位。
template<class S,class R>
auto poly_div_mod(const S &a,const R &b,int mod=998244353){
	using namespace poly_detail;
	auto f=normalize(a,mod),g=normalize(b,mod);
	trim(f);
	trim(g);
	if(g.empty()) throw std::domain_error("zero divisor");
	if(f.size()<g.size()) return std::make_pair(Poly{},f);
	int k=int(f.size()-g.size()+1);
	Poly rf(f.rbegin(),f.rbegin()+k),rg(g.rbegin(),g.rend());
	auto q=trunc_mul(rf,inverse(rg,k,mod),k,mod);
	std::reverse(q.begin(),q.end());
	auto sub=mul(q,g,mod);
	for(std::size_t i=0;i<f.size();++i) f[i]=int((f[i]-sub[i]+(long long)mod)%mod);
	trim(f);
	return std::make_pair(q,f);
}
} // 命名空间 cp::seq

namespace cp{
template<class T,int Base>
auto Sequence<T,Base>::poly_inv(int n,int mod) const{
	return seq::poly_inv(a,n,mod);
}

template<class T,int Base>
auto Sequence<T,Base>::poly_ln(int n,int mod) const{
	return seq::poly_ln(a,n,mod);
}

template<class T,int Base>
auto Sequence<T,Base>::poly_exp(int n,int mod) const{
	return seq::poly_exp(a,n,mod);
}

template<class T,int Base>
auto Sequence<T,Base>::poly_pow(unsigned long long k,int n,int mod) const{
	return seq::poly_pow(a,k,n,mod);
}

template<class T,int Base>
auto Sequence<T,Base>::poly_div_mod(const Sequence &b,int mod) const{
	return seq::poly_div_mod(a,b.a,mod);
}
} // 命名空间 cp

#endif

#ifndef OTOMACHI_POLYNOMIAL_BM_HPP
#define OTOMACHI_POLYNOMIAL_BM_HPP

// cp::Polynomial<int> a{0,1,1,2,3,5}; auto c=a.berlekamp_massey(); // {1,1}
namespace cp::seq{

// O(n²)。在质数模下由前缀推得最短递推 c，a[i]=sum c[j]*a[i-1-j]。
template<class S>
auto berlekamp_massey(const S &src,int mod=998244353){
	auto a=poly_detail::normalize(src,mod);
	std::vector<int> cur{1},prev{1};
	int len=0,shift=1,last=1;
	for(int i=0;i<int(a.size());++i){
		__uint128_t acc=a[i];
		for(int j=1;j<=len;++j) acc+=1ULL*cur[j]*a[i-j];
		long long d=acc%mod;
		if(!d){
			++shift;
			continue;
		}
		bool grow=2LL*len<=i;
		std::vector<int> old;
		if(grow) old=cur;
		long long c=d*poly_detail::inv(last,mod)%mod;
		cur.resize(std::max(cur.size(),prev.size()+shift));
		for(int j=0;j<int(prev.size());++j){
			int diff=cur[j+shift]-int(c*prev[j]%mod);
			cur[j+shift]=diff<0?diff+mod:diff;
		}
		if(grow){
			len=i+1-len;
			prev=std::move(old);
			last=int(d);
			shift=1;
		} else
			++shift;
	}
	std::vector<int> out(len);
	for(int i=0;i<len;++i) out[i]=cur[i+1]?mod-cur[i+1]:0;
	return out;
}
} // 命名空间 cp::seq

namespace cp{
template<class T,int Base>
auto Sequence<T,Base>::berlekamp_massey(int mod) const{
	return seq::berlekamp_massey(a,mod);
}
} // 命名空间 cp

#endif

#ifndef OTOMACHI_POLYNOMIAL_RECURRENCE_HPP
#define OTOMACHI_POLYNOMIAL_RECURRENCE_HPP

// cp::Polynomial<int> a{0,1,1,2,3,5}; auto x=a.linear_recurrence_kth(10); // 55
namespace cp::seq{

// Bostan–Mori，第 k 项从 0 计；给定 d 阶递推及最少 d 项初值，O(M(d) log(k+1))。
template<class S,class R,class=decltype(std::declval<const R &>().size())>
int linear_recurrence_kth(const S &src,const R &coeff,std::uint64_t k,int mod=998244353){
	using namespace poly_detail;
	auto a=normalize(src,mod),c=normalize(coeff,mod);
	if(k<a.size()) return a[std::size_t(k)];
	if(a.size()<c.size()) throw std::invalid_argument("too few initial values");
	if(c.empty()) return 0;
	a.resize(c.size());
	Poly q(c.size()+1);
	q[0]=1;
	for(std::size_t i=0;i<c.size();++i) q[i+1]=c[i]?mod-c[i]:0;
	auto p=trunc_mul(a,q,int(c.size()),mod);
	while(k){
		if(k<p.size()) p.resize(std::size_t(k)+1);
		if(k<q.size()) q.resize(std::size_t(k)+1);
		auto neg=q;
		for(std::size_t i=1;i<neg.size();i+=2)
			if(neg[i]) neg[i]=mod-neg[i];
		auto num=mul(p,neg,mod),den=mul(q,neg,mod);
		p.resize((num.size()+1-(k&1))/2);
		if(p.empty()) return 0;
		for(std::size_t i=0;i<p.size();++i) p[i]=num[2*i+(k&1)];
		for(std::size_t i=0;i<q.size();++i) q[i]=den[2*i];
		k>>=1;
	}
	return int(1LL*p[0]*inv(q[0],mod)%mod);
}

template<class S>
int linear_recurrence_kth(const S &a,std::uint64_t k,int mod=998244353){
	auto c=berlekamp_massey(a,mod);
	return linear_recurrence_kth(a,c,k,mod);
}
} // 命名空间 cp::seq

namespace cp{
template<class T,int Base>
auto Sequence<T,Base>::linear_recurrence_kth(unsigned long long k,int mod) const{
	return seq::linear_recurrence_kth(a,k,mod);
}

template<class T,int Base>
auto Sequence<T,Base>::linear_recurrence_kth(const Sequence &coeff,unsigned long long k,int mod) const{
	return seq::linear_recurrence_kth(a,coeff.a,k,mod);
}
} // 命名空间 cp

#endif

#ifndef OTOMACHI_SEQUENCE_POLYNOMIAL_HPP
#define OTOMACHI_SEQUENCE_POLYNOMIAL_HPP

// 同时扩展 cp::Sequence<T> 和 cp::Polynomial<T>。只用其中一项时直接包含对应头文件。

#endif

#ifndef OTOMACHI_SEQUENCE_ALL_HPP
#define OTOMACHI_SEQUENCE_ALL_HPP

#endif

#ifndef OTOMACHI_GENERIC_EXAMPLES_CPP
#define OTOMACHI_GENERIC_EXAMPLES_CPP

#if !defined(OTOMACHI_UNA_TEMPLATE_CPP)
// 从库根目录运行：g++ -std=c++17 -O2 generic/examples.cpp -o examples

namespace{
using namespace cp;

void range_example(){
	FoldQueue<std::string> q;
	q.push("a");
	q.push("b");
	q.pop();
	q.push("c");
	assert(q.fold()=="bc");
	using I=MaxSubarrayInfo<int>;
	SegTree<I> seg(std::vector<I>{I(-3),I(4),I(-1),I(2)});
	assert(seg.query(0,3).best==5);
	using Sum=RangeSumInfo<long long>;
	using Tag=AffineTag<long long>;
	LazySegTree<Sum,Tag> lazy(std::vector<Sum>{Sum(2),Sum(3),Sum(1)});
	lazy.apply(0,2,{2,1});
	lazy.apply(0,2,{3,4}); // [19,25,13]
	assert(lazy.find_first(1,2,[](const Sum &s){return s.sum>=30;})==2);
	assert(lazy.find_last(0,2,[](const Sum &s){return s.sum>=30;})==1);
	Tag t{2,3};
	t.apply(t);
	assert(t.mul==4&&t.add==9);
	SparseTable<std::string> st({"ab","cd","e"});
	assert(st.query(0,2)=="abcde");
	PrefixSum<XorGroup<unsigned>> p({{1},{3},{7}});
	assert(p.query(1,2).value==4);
	Fenwick<int> bit(std::vector<int>{1,2,3});
	bit.add(0,2);
	assert(bit.find_first(0,2,[](int x){return x>=5;})==1);
	assert(divide_fold(0,2,[](int i){return std::to_string(i);})=="012");
}

void dsu_example(){
	struct Bag{
		int size=1,sum=0;

		void merge(Bag &b){
			size+=b.size;
			sum+=b.sum;
		}
	};

	std::vector<Bag> bags{{1,3},{1,2},{1,6}};
	MergeDSU<Bag> d(bags);
	d.merge(2,0);
	assert(d.info(0).sum==9);
	std::vector<int> ans(3);
	subtree_merge({-1,0,0},bags,[&](int u,const Bag &b){ans[u]=b.sum;});
	assert(ans[0]==11);
	PotentialDSU<ModAddGroup<7>> pot(3);
	pot.link(0,1,ModAddGroup<7>(5));
	pot.link(1,2,ModAddGroup<7>(4));
	assert(pot.diff(0,2)->value()==2);
	assert(pot.merge(0,2,ModAddGroup<7>(3))==ConstraintResult::conflict);
}

void tree_example(){
	TreeLayout tree({-1,0,0});
	std::vector<std::string> label{"a","b","c"};
	HLD<std::string> h(tree,label);
	BinaryLift<std::string> b(tree,label);
	assert(h.query(2,1)=="cab"&&b.query(1,2)=="bac");
	using S=RangeSumInfo<int>;
	using T=AffineTag<int>;
	std::vector<S> a{S(2),S(5)};
	FHQTreap<S,T> treap(a);
	treap.reverse(0,1);
	assert(treap.query(0,0).sum==5);
	Splay<S,T> splay(a);
	splay.apply(0,1,{2,3});
	assert(splay.query(0,1).sum==20);
	LinkCutTree<S,T> forest(a);
	forest.link(0,1);
	forest.apply_path(1,0,{1,2});
	assert(forest.query_path(0,1).sum==11);
}

// 最大权独立集。列向量的两行分别表示不选、选当前点。每个轻儿子 v 给这两行
// 分别贡献 max(dp[v][0],dp[v][1]) 与 dp[v][0]，重儿子通过矩阵乘法合并。
void tree_dp_example(){
	using Z=MaxPlus<long long>;
	using M=Transition<Z,2>;
	auto single=[](long long w){
		M m=M::zero();
		m[0][0]=m[0][1]=Z(0);
		m[1][0]=Z(w);
		return m;
	};
	auto light=[](M &p,int,int,const M *old,const M &now){
		auto best=[](const M &x){
			return std::max(x[0][0].value,x[1][0].value);
		};
		long long a=best(now)-(old?best(*old):0);
		long long b=now[0][0].value-(old?(*old)[0][0].value:0);
		p[0][0].value+=a;
		p[0][1].value+=a;
		p[1][0].value+=b;
	};
	TreeDP dp(TreeLayout({-1,0,0}),std::vector<M>{single(5),single(4),single(4)},light);
	auto m=dp.query(0);
	assert(std::max(m[0][0].value,m[1][0].value)==8);
	dp.modify(0,[](M &v){v[1][0].value+=5;}); // 根的权从 5 改成 10
	m=dp.query(0);
	assert(std::max(m[0][0].value,m[1][0].value)==10);
}

void graph_example(){
	using D=AdditiveDist<long long>;
	std::vector<std::vector<PathEdge<int>>> g{{{1,0},{2,1}},{{2,1}},{}};
	auto labels=dijkstra<D>(g,0);
	assert(count_optimal_walks<int>(g,labels).ways[2]==2);
	assert(zero_one_bfs<D>(g,0,[](auto e){return e.w;}).dist[2].value==1);
	assert(spfa<D>(g,0)->dist[2].value==1);
	using M=Transition<MinPlus<int>,2>;
	auto step=M::zero();
	step[0][1]=MinPlus<int>(3);
	step[1][0]=MinPlus<int>(2);
	SegTree<M> ddp(std::vector<M>{step,step});
	assert(ddp.query(0,1)[0][0].value==5);
}

void sequence_example(){
	Sequence<int> a{3,1,2,1};
	auto ranges=a.build_range_fenwick();
	ranges.add(1,3,2);
	assert(ranges.query(0,3)==13);
	auto squares=a.filter([](int x){return x>1;}).map([](int x){return x*x;});
	assert(squares.sum()==13);
	assert(Sequence<char>("abc").edit_distance(Sequence<char>("xyz"),1)==2);
	assert(a.inversions()==4&&a.lis().length==2);
	assert(a.prev_smaller(false)==std::vector<int>({-1,-1,1,1}));
	auto kth=a.build_wavelet_matrix();
	assert(kth.kth(0,3,2)==2);
	Sequence<char> text("banana");
	assert(text.kmp_find(Sequence<char>("ana"))==std::vector<int>({1,3}));
	Sequence<int> fib{0,1,1,2,3,5,8,13};
	assert(fib.linear_recurrence_kth(10)==55);
}
} // 命名空间

int main(){
	range_example();
	dsu_example();
	tree_example();
	tree_dp_example();
	graph_example();
	sequence_example();
}
#endif

#endif
