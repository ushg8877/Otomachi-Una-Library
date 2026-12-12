// 已内嵌 generic/algebra.hpp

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
