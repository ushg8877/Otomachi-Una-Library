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
