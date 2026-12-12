////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/string/rolling-hash.cpp
//
////////////////////////////////////////////////////////////////
const ll HM=(1LL<<61)-1;
const ll HB=[](){
	mt19937_64 rnd(chrono::steady_clock::now().time_since_epoch().count());
	return uniform_int_distribution<ll>(256,HM-2)(rnd);
}();
vector<ll> hash_pw{1};

inline ll hash_fix(ll x){return x>=HM?x-HM:x;}

// 计算 (a*b+c) mod (2^61-1)，要求 0<=a,b,c<HM。
inline ll hash_mul(ll a,ll b,ll c=0){
	__uint128_t x=(__uint128_t)a*b+c;
	return hash_fix((ll)(x>>61)+(ll)(x&HM));
}

void init_hash(int n=0){
	assert(n>=0);
	if((size_t)n>=hash_pw.capacity()) hash_pw.reserve(max((size_t)n+1,2*hash_pw.size()));
	while(hash_pw.size()<=(size_t)n) hash_pw.push_back(hash_mul(hash_pw.back(),HB));
}

struct Hash{
	int l=0;
	ll h=0;

	ll v() const{return h;}

	friend bool operator==(const Hash &a,const Hash &b){return a.l==b.l&&a.h==b.h;}

	friend bool operator!=(const Hash &a,const Hash &b){return !(a==b);}
};

inline Hash operator+(const Hash &x,const Hash &y){
	assert(x.l>=0&&y.l>=0&&x.l<=INT_MAX-y.l);
	if(size_t(y.l)>=hash_pw.size()) init_hash(y.l);
	return {x.l+y.l,hash_mul(x.h,hash_pw[y.l],y.h)};
}

// 从 x 中去掉前缀 y。
inline Hash operator-(const Hash &x,const Hash &y){
	assert(0<=y.l&&y.l<=x.l);
	int n=x.l-y.l;
	if(size_t(n)>=hash_pw.size()) init_hash(n);
	return {n,hash_fix(x.h+HM-hash_mul(y.h,hash_pw[n]))};
}

template<typename T>
inline Hash operator+(const Hash &h,const T &x){
	assert(0<=h.l&&h.l<INT_MAX);
	ll v=x%HM;
	if(v<0) v+=HM;
	return {h.l+1,hash_mul(h.h,HB,v)};
}

template<typename T>
inline void operator+=(Hash &h,const T &x){
	h=h+x;
}

// 首位空格占位，下标从 1 开始的字符串前缀哈希。
vector<Hash> Hash_of(const string &s){
	assert(!s.empty()&&s[0]==' '&&s.size()<=INT_MAX);
	int n=(int)s.size()-1;
	init_hash(n);
	vector<Hash> a(n+1);
	for(int i=1;i<=n;i++) a[i]=a[i-1]+(unsigned char)s[i];
	return a;
}

// 普通 0-based 字符串，用 h.get(l,r) 查询闭区间。空段返回单位元。
struct RollingHash{
	vector<Hash> prefix;

	explicit RollingHash(string_view text):prefix(text.size()+1){
		init_hash(int(text.size()));
		for(size_t i=0;i<text.size();++i) prefix[i+1]=prefix[i]+(unsigned char)text[i];
	}

	Hash get(int l,int r) const{
		assert(l>=0&&r>=l-1&&r<int(prefix.size())-1);
		return prefix[r+1]-prefix[l];
	}
};
