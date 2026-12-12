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
