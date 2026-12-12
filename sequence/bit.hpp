// 已内嵌 sequence/basic.hpp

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
