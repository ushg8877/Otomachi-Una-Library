// 已内嵌 string/kmp.hpp string/manacher.hpp string/hash.hpp string/suffix.hpp string/lyndon.hpp string/automaton/sam.hpp string/automaton/pam.hpp string/automaton/ac.hpp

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
