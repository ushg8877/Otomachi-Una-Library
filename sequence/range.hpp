// 已内嵌 sequence/basic.hpp generic/range.hpp generic/group-range.hpp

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
