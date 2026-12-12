// 已内嵌 generic/basic.hpp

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
