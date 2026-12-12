#ifndef OTOMACHI_BASIC_VECTOR_CPP
#define OTOMACHI_BASIC_VECTOR_CPP

////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/basic/vector.cpp
//
////////////////////////////////////////////////////////////////
// 生成闭区间 [l,r] 中的整数，时间 O(r-l+1)。
template<typename T=int>
vector<T> vrange(T l,T r){
	static_assert(is_integral_v<T>&&sizeof(T)<=8&&!is_same_v<T,bool>);
	assert(l<=r);
	__int128 n=(__int128)r-l+1;
	assert(n<=vector<T>().max_size());
	vector<T> a((size_t)n);
	a[0]=l;
	for(size_t i=1;i<a.size();i++) a[i]=a[i-1]+1;
	return a;
}

// 依次返回 f(l) 到 f(r)，无需构造下标数组。
template<typename T,typename F>
auto vrange(T l,T r,F f){
	static_assert(is_integral_v<T>&&sizeof(T)<=8&&!is_same_v<T,bool>);
	using U=decay_t<decltype(f((const T &)l))>;
	assert(l<=r);
	__int128 n=(__int128)r-l+1;
	vector<U> a;
	assert(n<=a.max_size());
	a.reserve((size_t)n);
	for(;;){
		const T x=l;
		a.push_back(f(x));
		if(l==r) break;
		++l;
	}
	return a;
}

// 拼接两个数组，时间 O(a.size()+b.size())。
template<typename T>
vector<T> vcat(vector<T> a,const vector<T> &b){
	assert(b.size()<=a.max_size()-a.size());
	a.reserve(a.size()+b.size());
	a.insert(a.end(),b.begin(),b.end());
	return a;
}

// 将 f 作用于每个元素，自动推导结果类型，时间 O(n)。
template<typename T,typename F,typename Alloc>
auto vmap(const vector<T,Alloc> &a,F f){
	using U=decay_t<decltype(f((const T &)a[0]))>;
	vector<U> b;
	b.reserve(a.size());
	for(const T &x:a) b.push_back(f(x));
	return b;
}

template<typename T,typename U>
auto vadd(const vector<T> &a,const U &x){
	return vmap(a,[&](const T &y){return y+x;});
}

template<typename T,typename U>
auto vsub(const vector<T> &a,const U &x){
	return vmap(a,[&](const T &y){return y-x;});
}

// 显式写出分配器类型，保留标准库两个数组之间的比较重载。
// 右侧为标量时，算术和位运算返回新数组。
// 比较、逻辑与和逻辑或返回 vector<bool>，不短路。
// 数组间比较沿用标准库规则，^ 表示按位异或，时间 O(n)。
#define VEC_BINARY(op)                                                                                                 \
	template <typename T, typename U, typename Alloc>                                                                  \
	auto operator op(const vector<T, Alloc> &a, const U &x) {                                                          \
		return vmap(a, [&](const T &y) { return y op x; });                                                            \
	}

VEC_BINARY(+)
VEC_BINARY(-)
VEC_BINARY(*)
VEC_BINARY(/)
VEC_BINARY(%)
VEC_BINARY(&)
VEC_BINARY(|)
VEC_BINARY(^)
VEC_BINARY(<<)
VEC_BINARY(>>)
VEC_BINARY(==)
VEC_BINARY(!=)
VEC_BINARY(<)
VEC_BINARY(<=)
VEC_BINARY(>)
VEC_BINARY(>=)
VEC_BINARY(&&)
VEC_BINARY(||)
#undef VEC_BINARY

// 若 x 引用数组元素，先复制其值。只有 vector<bool> 需要临时变量。
// 复合赋值直接修改原数组，保持元素类型，时间 O(n)。
#define VEC_ASSIGN(op)                                                                                                 \
	template <typename T, typename U>                                                                                  \
	vector<T> &operator op(vector<T> &a, U x) {                                                                        \
		if constexpr(is_same_v<T, bool>) {                                                                             \
			for(size_t i = 0; i < a.size(); i++) {                                                                     \
				bool y = a[i];                                                                                         \
				y op x;                                                                                                \
				a[i] = y;                                                                                              \
			}                                                                                                          \
		} else                                                                                                         \
			for(auto &y: a) y op x;                                                                                    \
		return a;                                                                                                      \
	}
VEC_ASSIGN(+=)
VEC_ASSIGN(-=)
VEC_ASSIGN(*=)
VEC_ASSIGN(/=)
VEC_ASSIGN(%=)
VEC_ASSIGN(&=)
VEC_ASSIGN(|=)
VEC_ASSIGN(^=)
VEC_ASSIGN(<<=)
VEC_ASSIGN(>>=)
#undef VEC_ASSIGN

// 逐元素计算正、负、按位取反和逻辑非。逻辑非返回 vector<bool>，时间 O(n)。
#define VEC_UNARY(op)                                                                                                  \
	template <typename T>                                                                                              \
	auto operator op(const vector<T> &a) {                                                                             \
		return vmap(a, [](const T &x) { return op x; });                                                               \
	}
VEC_UNARY(+)
VEC_UNARY(-)
VEC_UNARY(~)
VEC_UNARY(!)
#undef VEC_UNARY

template<typename T>
vector<T> &operator++(vector<T> &a){
	for(T &x:a) ++x;
	return a;
}

template<typename T>
vector<T> operator++(vector<T> &a,int){
	vector<T> b=a;
	++a;
	return b;
}

template<typename T>
vector<T> &operator--(vector<T> &a){
	for(T &x:a) --x;
	return a;
}

template<typename T>
vector<T> operator--(vector<T> &a,int){
	vector<T> b=a;
	--a;
	return b;
}

// 按原顺序保留满足 f(x) 的元素，时间 O(n)。
template<typename T,typename F>
vector<T> vfilter(const vector<T> &a,F f){
	vector<T> b;
	b.reserve(a.size());
	for(const T &x:a)
		if(f(x)) b.push_back(x);
	return b;
}

// 将两个等长数组按位置合并，省去中间的二元组数组。
template<class T,class U,class F>
auto vzip(const vector<T> &a,const vector<U> &b,F &&f){
	assert(a.size()==b.size());
	using R=decay_t<decltype(invoke(f,a[0],b[0]))>;
	vector<R> c;
	c.reserve(a.size());
	for(size_t i=0;i<a.size();++i) c.emplace_back(invoke(f,a[i],b[i]));
	return c;
}

// 返回排好序的副本，时间 O(n log n)。
template<typename T>
vector<T> vsort(vector<T> a){
	if(!is_sorted(a.begin(),a.end())) sort(a.begin(),a.end());
	return a;
}

// 返回排序去重后的副本，时间 O(n log n)。
template<typename T>
vector<T> vunique(vector<T> a){
	if(!is_sorted(a.begin(),a.end())) sort(a.begin(),a.end());
	a.erase(unique(a.begin(),a.end()),a.end());
	return a;
}

// 集合运算允许输入无序、含重复元素。
// 结果有序且无重复，时间 O(n log n+m log m)。
template<typename T>
vector<T> vintersection(vector<T> a,vector<T> b){
	if(a.empty()||b.empty()) return {};
	a=vunique(move(a));
	b=vunique(move(b));
	if(a.back()<b.front()||b.back()<a.front()) return {};
	vector<T> c;
	c.reserve(min(a.size(),b.size()));
	set_intersection(a.begin(),a.end(),b.begin(),b.end(),back_inserter(c));
	return c;
}

template<typename T>
vector<T> vunion(vector<T> a,vector<T> b){
	a=vunique(move(a));
	b=vunique(move(b));
	if(a.empty()) return b;
	if(b.empty()) return a;
	vector<T> c;
	assert(b.size()<=c.max_size()-a.size());
	c.reserve(a.size()+b.size());
	set_union(a.begin(),a.end(),b.begin(),b.end(),back_inserter(c));
	return c;
}

template<typename T>
vector<T> operator&(const vector<T> &a,const vector<T> &b){
	return vintersection(a,b);
}

template<typename T>
vector<T> operator|(const vector<T> &a,const vector<T> &b){
	return vunion(a,b);
}

template<typename T>
vector<T> &operator&=(vector<T> &a,const vector<T> &b){
	return a=vintersection(a,b);
}

template<typename T>
vector<T> &operator|=(vector<T> &a,const vector<T> &b){
	return a=vunion(a,b);
}

// 返回翻转后的副本，时间 O(n)。
template<typename T>
vector<T> vreverse(vector<T> a){
	reverse(a.begin(),a.end());
	return a;
}

// 从紧凑数组复制闭区间 [l,r]。vslice(a,1,3,1) 取前三项，时间 O(r-l+1)。
template<typename T>
vector<T> vslice(const vector<T> &a,size_t l,size_t r,size_t base=0){
	assert(base<=1&&base<=l&&l<=r&&r-base<a.size());
	return vector<T>(a.begin()+(l-base),a.begin()+(r-base+1));
}

#endif
