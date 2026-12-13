////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/basic/template.cpp
//
////////////////////////////////////////////////////////////////
// 在 Linux 下用 g++ -std=gnu++17 -O2 编译。只有使用文件输入输出时才加 -DLOCAL。
#include<bits/stdc++.h>
#if defined(__i386__) || defined(__x86_64__)
#include<immintrin.h>
#endif
#define OTOMACHI_UNA_TEMPLATE_CPP
using namespace std;
using ll=long long;
using ull=unsigned long long;

template<typename T>
inline constexpr T inf=T{};
template<>
inline constexpr int inf<int> = 1010000000;
template<>
inline constexpr ll inf<ll> = 2020000000000000000LL;

// 容器内的 128 位整数读入需配合 fast-io.cpp。
istream &operator>>(istream &,__int128 &);
istream &operator>>(istream &,__uint128_t &);

// 读入前先确定大小。两个声明使 array 和 vector 可以任意嵌套。
template<typename T,size_t N>
istream &operator>>(istream &,array<T,N> &);
template<typename T>
istream &operator>>(istream &,vector<T> &);

template<typename T,size_t N>
istream &operator>>(istream &in,array<T,N> &a){
	for(auto &x:a)
		if(!(in>>x)) break;
	return in;
}

template<typename T>
istream &operator>>(istream &in,vector<T> &a){
	if constexpr(is_same_v<T,bool>){
		for(auto bit:a){
			bool x;
			if(!(in>>x)) break;
			bit=x;
		}
	} else{
		for(auto &x:a)
			if(!(in>>x)) break;
	}
	return in;
}

// 容器预览最多展示 50 项。输出完整答案请逐项写出。
namespace preview{
constexpr size_t limit=50;

template<class T,class=void>
struct iterable:false_type{};

template<class T,class=void>
struct sized:false_type{};

template<class T>
struct sized<T,void_t<decltype(std::size(declval<const T &>()))>>:true_type{};

template<typename T>
struct iterable<T,void_t<decltype(begin(declval<const T &>())),decltype(end(declval<const T &>()))>>:true_type{};

template<typename T>
void value(ostream &out,const T &x);

// 只在打印时复制适配器，按实际出队顺序展示，保留原堆的比较器。
template<class Q,class Peek>
ostream &adapter(ostream &out,Q q,Peek peek){
	size_t n=q.size();
	out<<'[';
	for(size_t i=0;i<min(n,limit);++i){
		if(i) out<<',';
		value(out,peek(q));
		q.pop();
	}
	if(n>limit) out<<",...(total "<<n<<" elements)";
	return out<<']';
}
} // 命名空间 preview

template<class T,class C,class Compare>
ostream &operator<<(ostream &out,const priority_queue<T,C,Compare> &q){
	return preview::adapter(out,q,[](const auto &a) -> decltype(auto){return a.top();});
}

template<class T,class C>
ostream &operator<<(ostream &out,const queue<T,C> &q){
	return preview::adapter(out,q,[](const auto &a) -> decltype(auto){return a.front();});
}

template<class T,class C>
ostream &operator<<(ostream &out,const stack<T,C> &s){
	return preview::adapter(out,s,[](const auto &a) -> decltype(auto){return a.top();});
}

template<class Range>
ostream &print_preview(ostream &out,const Range &a){
	out<<'[';
	size_t i=0;
	for(const auto &x:a){
		if(i<preview::limit){
			if(i) out<<',';
			preview::value(out,x);
		} else if constexpr(preview::sized<Range>::value){
			i=std::size(a);
			break;
		}
		++i;
	}
	// 前向星等轻量视图只需支持范围遍历，无需提供迭代器类型信息。
	if(i>preview::limit) out<<",...(total "<<i<<" elements)";
	return out<<']';
}

template<typename T,size_t N>
ostream &operator<<(ostream &out,const array<T,N> &a){
	return print_preview(out,a);
}

template<class T,class Alloc>
ostream &operator<<(ostream &out,const vector<T,Alloc> &a){
	return print_preview(out,a);
}

template<class T,class Alloc>
ostream &operator<<(ostream &out,const deque<T,Alloc> &a){
	return print_preview(out,a);
}

template<class A,class B>
ostream &operator<<(ostream &out,const pair<A,B> &p){
	out<<'(';
	preview::value(out,p.first);
	out<<',';
	preview::value(out,p.second);
	return out<<')';
}

template<class... Ts>
ostream &operator<<(ostream &out,const tuple<Ts...> &t){
	out<<'(';
	apply(
	    [&](const auto &...xs){
		    size_t i=0;
		    ((out<<(i++?",":""),preview::value(out,xs)),...);
	    },
	    t);
	return out<<')';
}

namespace preview{
template<typename T>
void value(ostream &out,const T &x){
	if constexpr(is_same_v<T,__int128>||is_same_v<T,__uint128_t>){
		__uint128_t u=x;
		if(x<0) out<<'-',u=0-u;
		char digits[40], *p=digits+40;
		do{
			*--p=char('0'+u%10);
			u/=10;
		} while(u);
		out.write(p,digits+40-p);
	} else if constexpr(iterable<T>::value&&!is_convertible_v<const T &,string_view>){
		print_preview(out,x);
	} else{
		out<<x;
	}
}

#if defined(DEBUG) || defined(LOCAL)
// 跳过函数实参和字符串内部的逗号，例如 debug(min(x,y), dq, pq)。
inline string_view next_name(string_view &names){
	// 代码片段展开时可能再次处理转义字符，直接用对应的字符编码。
	constexpr char backslash=92,single_quote=39,double_quote=34;
	int depth=0;
	char quote=0;
	size_t i=0;
	for(;i<names.size();++i){
		char c=names[i];
		if(quote){
			if(c==backslash)
				++i;
			else if(c==quote)
				quote=0;
		} else if(c==double_quote||c==single_quote)
			quote=c;
		else if(c=='('||c=='['||c=='{')
			++depth;
		else if(c==')'||c==']'||c=='}')
			--depth;
		else if(c=='<'&&i&&isalnum(static_cast<unsigned char>(names[i-1]))){
			// 跳过 pair<int,int>{...} 这类带模板参数的构造表达式。
			size_t j=names.find_first_of(">",i+1);
			if(j!=string_view::npos&&j+1<names.size()&&(names[j+1]=='{'||names[j+1]=='(')) i=j;
		} else if(c==','&&!depth)
			break;
	}
	auto name=names.substr(0,i);
	names.remove_prefix(min(i+1,names.size()));
	while(!names.empty()&&names.front()==' ') names.remove_prefix(1);
	return name;
}

template<class Label,class... Ts>
void log(int line,const Label &label,string_view names,const Ts &...xs){
	ostringstream out;
	out<<"(line "<<line<<"): ";
	if constexpr(!is_same_v<Label,nullptr_t>){
		out<<'<';
		label(out);
		out<<"> ";
	}
	size_t i=0;
	((out<<(i++?", ":"")<<next_name(names)<<'=',value(out,xs)),...);
	cerr<<out.str()<<'\n';
}
#endif
} // 命名空间 preview

// DEBUG 控制 cerr、debug 和 debugl。LOCAL 单独控制文件重定向。两者都可使用 dbg。
#ifdef DEBUG
#define debug(...) ::preview::log(__LINE__, nullptr, #__VA_ARGS__, ##__VA_ARGS__)
#define debugl(s, ...) ::preview::log(__LINE__, [&](auto &label_out_) { label_out_ << s; }, #__VA_ARGS__, ##__VA_ARGS__)
#else
// 用短路保留 cerr 和 std::cerr 两种流式写法，输出参数不求值。
#define cerr cerr && false && std::cerr
#define debug(...) ((void)0)
#define debugl(...) ((void)0)
#endif
#if defined(DEBUG) || defined(LOCAL)
#define dbg(...) ::preview::log(__LINE__, nullptr, #__VA_ARGS__, ##__VA_ARGS__)
#else
#define dbg(...) ((void)0)
#endif

// 在闭区间 [l,r] 二分。无解返回 nullopt。用无符号差处理跨越整个有符号值域的情况。
template<class Int,class Pred>
optional<Int> first_true(Int l,Int r,Pred &&pred){
	static_assert(is_integral_v<Int>&&sizeof(Int)<=8);
	if(l>r||!pred(r)) return nullopt;
	while(l<r){
		Int mid=l+Int((ull(r)-ull(l))/2);
		if(pred(mid))
			r=mid;
		else
			l=mid+1;
	}
	return l;
}

template<class Int,class Pred>
optional<Int> last_true(Int l,Int r,Pred &&pred){
	static_assert(is_integral_v<Int>&&sizeof(Int)<=8);
	if(l>r||!pred(l)) return nullopt;
	while(l<r){
		Int mid=r-Int((ull(r)-ull(l))/2);
		if(pred(mid))
			l=mid;
		else
			r=mid-1;
	}
	return l;
}

// first_bit 和 last_bit 的参数必须非零。
inline int last_bit(ull x){
	assert(x);
	return 63-__builtin_clzll(x);
}

inline int first_bit(ull x){
	assert(x);
	return __builtin_ctzll(x);
}

inline int popc(ull x){return __builtin_popcountll(x);}

template<typename A,typename B>
inline bool chkmax(A &x,const B &y){
	if(x<y){
		x=y;
		return true;
	}
	return false;
}

template<typename A,typename B>
inline bool chkmin(A &x,const B &y){
	if(x>y){
		x=y;
		return true;
	}
	return false;
}

int main(){
#ifdef LOCAL
	assert(freopen("Otomachi_Una.in","r",stdin));
	assert(freopen("Otomachi_Una.out","w",stdout));
#endif
	ios::sync_with_stdio(false);
	cin.tie(0);
	cout.tie(0);

	return 0;
}
