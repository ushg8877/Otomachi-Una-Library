#ifndef OTOMACHI_DATA_STRUCTURE_BITSET_CPP
#define OTOMACHI_DATA_STRUCTURE_BITSET_CPP

////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/data-structure/bitset.cpp
//
////////////////////////////////////////////////////////////////
struct Bitset{
	using ull=unsigned long long;
	int n=0;
	vector<ull> a;
	Bitset()=default;

	explicit Bitset(int n){setN(n);}

	// 第 i 个元素表示第 i 位，取值为 0 或 1，耗时 O(n)。
	template<typename T>
	explicit Bitset(const vector<T> &v){
		assert(v.size()<=INT_MAX);
		setN(v.size());
		for(int i=0;i<n;i++){
			assert(v[i]==0||v[i]==1);
			a[i>>6]|=ull(v[i]==1)<<(i&63);
		}
	}

	// 字符 i 表示第 i 位，str() 也从第 0 位开始，耗时 O(n)。
	explicit Bitset(const string &s){
		assert(s.size()<=INT_MAX);
		setN(s.size());
		for(int i=0;i<n;i++){
			assert(s[i]=='0'||s[i]=='1');
			a[i>>6]|=ull(s[i]=='1')<<(i&63);
		}
	}

	// 调整长度并清零，下标为 0..n-1，耗时 O(ceil(n/64))。
	void setN(int _n){
		assert(_n>=0);
		n=_n;
		a.assign((n+63ull)/64,0);
	}

	// 保持长度不变并清零。
	void set(){fill(false);}

	// fill(true) 将有效位全部置 1，未使用的高位保持为 0。
	void fill(bool v){
		std::fill(a.begin(),a.end(),v?~0ull:0);
		trim();
	}

	int size() const{return n;}

	void set(int i,bool v=true){
		assert(0<=i&&i<n);
		ull m=1ull<<(i&63);
		if(v)
			a[i>>6]|=m;
		else
			a[i>>6]&=~m;
	}

	void reset(int i){set(i,false);}

	void flip(int i){
		assert(0<=i&&i<n);
		a[i>>6]^=1ull<<(i&63);
	}

	void flip(){
		for(ull &x:a) x=~x;
		trim();
	}

	bool get(int i) const{
		assert(0<=i&&i<n);
		return a[i>>6]>>(i&63)&1;
	}

	bool operator[](int i) const{return get(i);}

	// 统计所有 1 的个数，耗时 O(ceil(n/64))。
	int count() const{
		int ans=0;
		for(ull x:a) ans+=__builtin_popcountll(x);
		return ans;
	}

	// 统计闭区间 [l,r] 内 1 的个数，耗时 O((r-l+1)/64+1)。
	int count(int l,int r) const{
		assert(0<=l&&l<=r&&r<n);
		int L=l>>6,R=r>>6;
		ull x=~0ull<<(l&63),y=mask((r&63)+1);
		if(L==R) return __builtin_popcountll(a[L]&x&y);
		int ans=__builtin_popcountll(a[L]&x)+__builtin_popcountll(a[R]&y);
		for(int i=L+1;i<R;i++) ans+=__builtin_popcountll(a[i]);
		return ans;
	}

	// 按升序列出所有 1 的位置，耗时 O(ceil(n/64) + 1 的个数)。
	vector<int> positions() const{
		vector<int> v;
		v.reserve(count());
		for(int i=0;i<(int)a.size();i++){
			for(ull x=a[i];x;x&=x-1) v.push_back(i*64+__builtin_ctzll(x));
		}
		return v;
	}

	// 原地完成 0/1 背包转移 *this |= *this << k，省去临时位集。
	void or_shift_left(long long k){
		assert(k>=0);
		if(!k||k>=n) return;
		int words=int(k>>6),bits=k&63;
		int last=int(a.size())-1;
		if(!bits){
			for(int i=last;i>=words;--i) a[i]|=a[i-words];
		} else{
			for(int i=last;i>words;--i) a[i]|=(a[i-words]<<bits)|(a[i-words-1]>>(64-bits));
			a[words]|=a[0]<<bits;
		}
		trim();
	}

	bool intersects(const Bitset &b) const{
		assert(n==b.n);
		for(size_t i=0;i<a.size();++i)
			if(a[i]&b.a[i]) return true;
		return false;
	}

	bool any() const{
		for(ull x:a)
			if(x) return true;
		return false;
	}

	bool none() const{return !any();}

	bool all() const{
		if(!n) return true;
		for(size_t i=0;i+1<a.size();i++)
			if(~a[i]) return false;
		return a.back()==mask(((n-1)&63)+1);
	}

	// 返回严格在 p 之后的第一个 1，找不到时返回 n。从 next(-1) 开始枚举。
	int next(int p) const{
		assert(-1<=p&&p<=n);
		if(p>=n-1) return n;
		int i=(p+1)>>6;
		ull x=a[i]&(~0ull<<((p+1)&63));
		while(true){
			if(x) return i*64+__builtin_ctzll(x);
			if(++i==(int)a.size()) return n;
			x=a[i];
		}
	}

	// 返回严格在 p 之前的最后一个 1，找不到时返回 -1。从 prev(n) 开始倒序枚举。
	int prev(int p) const{
		assert(0<=p&&p<=n);
		if(!p) return -1;
		int i=(p-1)>>6;
		ull x=a[i]&mask(((p-1)&63)+1);
		while(true){
			if(x) return i*64+63-__builtin_clzll(x);
			if(--i<0) return -1;
			x=a[i];
		}
	}

	int first() const{return next(-1);}

	int last() const{return prev(n);}

	int _Find_first() const{return first();}

	int _Find_next(int p) const{return next(p);}

// 等长位集逐字进行与、或、异或运算，耗时 O(ceil(n/64))。
#define BITSET_OP(op)                                                                                                  \
	Bitset &operator op## = (const Bitset &b) {                                                                        \
		assert(n == b.n);                                                                                              \
		for(size_t i = 0; i < a.size(); i++) a[i] op## = b.a[i];                                                       \
		return *this;                                                                                                  \
	}                                                                                                                  \
	friend Bitset operator op(Bitset a, const Bitset &b) {                                                             \
		a op## = b;                                                                                                    \
		return a;                                                                                                      \
	}

	BITSET_OP(&)

	BITSET_OP(|)
	BITSET_OP(^)
#undef BITSET_OP
	Bitset operator~() const{
		Bitset b=*this;
		b.flip();
		return b;
	}

	bool operator==(const Bitset &b) const{return n==b.n&&a==b.a;}

	bool operator!=(const Bitset &b) const{return !(*this==b);}

	// 按非负二进制整数比较，最低位为第 0 位。
	bool operator<(const Bitset &b) const{
		assert(n==b.n);
		for(int i=(int)a.size()-1;i>=0;i--)
			if(a[i]!=b.a[i]) return a[i]<b.a[i];
		return false;
	}

	// 向高位移动，越界位丢弃，k>=n 时清零。
	Bitset &operator<<=(long long k){
		assert(k>=0);
		if(!k) return *this;
		if(k>=n){
			set();
			return *this;
		}
		int q=k>>6,s=k&63;
		if(!s)
			std::move_backward(a.begin(),a.end()-q,a.end());
		else{
			for(int i=int(a.size())-1;i>q;--i) a[i]=(a[i-q]<<s)|(a[i-q-1]>>(64-s));
			a[q]=a[0]<<s;
		}
		std::fill(a.begin(),a.begin()+q,0);
		trim();
		return *this;
	}

	// 向低位移动，越界位丢弃，k>=n 时清零。
	Bitset &operator>>=(long long k){
		assert(k>=0);
		if(!k) return *this;
		if(k>=n){
			set();
			return *this;
		}
		int q=k>>6,s=k&63,m=a.size();
		if(!s)
			std::move(a.begin()+q,a.end(),a.begin());
		else{
			for(int i=0;i+q+1<m;++i) a[i]=(a[i+q]>>s)|(a[i+q+1]<<(64-s));
			a[m-q-1]=a.back()>>s;
		}
		std::fill(a.begin()+m-q,a.end(),0);
		return *this;
	}

	friend Bitset operator<<(Bitset a,long long k){
		a<<=k;
		return a;
	}

	friend Bitset operator>>(Bitset a,long long k){
		a>>=k;
		return a;
	}

	// b[to+i] &= 原值[l+i]，0<=i<=r-l，允许源区间和目标区间重叠。
	// 耗时 O((r-l+1)/64+1)，额外空间 O(1)。
	void window_and(int l,int r,Bitset &b,int to) const{window<'&'>(l,r,b,to);}

	// b[to+i] |= 原值[l+i]，范围同 window_and。
	void window_or(int l,int r,Bitset &b,int to) const{window<'|'>(l,r,b,to);}

	// b[to+i] ^= 原值[l+i]，范围同 window_and。
	void window_xor(int l,int r,Bitset &b,int to) const{window<'^'>(l,r,b,to);}

	string str() const{
		string s(n,'0');
		for(int i=0;i<n;i++) s[i]+=get(i);
		return s;
	}

private:
	static ull mask(int k){return k==64?~0ull:(1ull<<k)-1;}

	void trim(){
		if(n&63) a.back()&=mask(n&63);
	}

	// 从位置 p 开始读取 k 位，存入返回值的低位。
	ull read(int p,int k) const{
		int i=p>>6,s=p&63;
		ull x=a[i]>>s;
		if(s&&k>64-s) x|=a[i+1]<<(64-s);
		return x&mask(k);
	}

	template<char OP>
	void window(int l,int r,Bitset &b,int to) const{
		assert(0<=l&&l<=r&&r<n);
		int len=r-l+1;
		assert(0<=to&&len<=b.n&&to<=b.n-len);
		auto apply=[&](int p,int k){
			int i=(to+p)>>6,s=(to+p)&63;
			ull x=read(l+p,k)<<s,m=mask(k)<<s;
			if constexpr(OP=='&') b.a[i]&=x|~m;
			if constexpr(OP=='|') b.a[i]|=x;
			if constexpr(OP=='^') b.a[i]^=x;
		};
		if(this==&b&&to>l){
			for(int p=len;p;){
				int k=min(p,((to+p-1)&63)+1);
				p-=k;
				apply(p,k);
			}
		} else{
			for(int p=0;p<len;){
				int k=min(len-p,64-((to+p)&63));
				apply(p,k);
				p+=k;
			}
		}
	}
};

using BS=Bitset;
// 模板结束 data-structure/bitset.cpp
/////////////////////////

#endif
