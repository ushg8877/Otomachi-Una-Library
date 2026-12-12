#ifndef OTOMACHI_MATH_SEQUENCE_INFERENCE_CPP
#define OTOMACHI_MATH_SEQUENCE_INFERENCE_CPP

// 有理数重构：找最简 p/q，使 q*x ≡ p (mod m)，|p|,q <= floor(sqrt((m-1)/2))。
// 该界下解唯一。m>=2，q>0 且与 m 互质。无解返回 nullopt，O(log m)。
inline optional<pair<long long,long long>> reconstruct_rational(long long x,long long m){
	assert(m>=2);
	if(m==2) return nullopt; // 此时上述界为 0，没有正分母。
	x%=m;
	if(x<0) x+=m;
	if(x==0) return pair<long long,long long>{0,1};
	long long limit=(m-1)/2;
	long long bound=sqrtl((long double)limit);
	while((__int128)(bound+1)*(bound+1)<=limit) ++bound;
	while((__int128)bound*bound>limit) --bound;
	long long a=m,b=x;
	__int128 u=0,v=1;
	while(b>bound){
		long long k=a/b,r=a%b;
		a=b;
		b=r;
		__int128 t=u-k*v;
		u=v;
		v=t;
	}
	if(v<0){
		b=-b;
		v=-v;
	}
	if(v<1||v>bound||gcd(b,(long long)v)!=1||gcd(m,(long long)v)!=1) return nullopt;
	return pair<long long,long long>{b,(long long)v};
}

// 域上运算，常用 math/mod-int.cpp 的 mint（质数模）。
// BM 返回 c，a[i] = c[0]*a[i-1] + ... + c[L-1]*a[i-L]。全零序列返回空。
// O(n^2) 时间与 O(n) 空间。只保证递推符合给出的前缀，后续可用留出的项验证。
template<class F>
vector<F> berlekamp_massey(const vector<F> &a){
	vector<F> cur{F(1)},prev{F(1)};
	int len=0,shift=1;
	F last(1);
	for(int i=0;i<(int)a.size();++i){
		F d=a[i];
		for(int j=1;j<=len;++j) d+=cur[j]*a[i-j];
		if(d==F(0)){
			++shift;
			continue;
		}
		bool grow=2LL*len<=i;
		vector<F> old;
		if(grow) old=cur;
		F factor=d/last;
		if(cur.size()<prev.size()+shift) cur.resize(prev.size()+shift,F(0));
		for(int j=0;j<(int)prev.size();++j) cur[j+shift]-=factor*prev[j];
		if(grow){
			len=i+1-len;
			prev=move(old);
			last=d;
			shift=1;
		} else
			++shift;
	}
	cur.resize(len+1);
	vector<F> c(len);
	for(int i=0;i<len;++i) c[i]=F(0)-cur[i+1];
	return c;
}

template<class F,class=void>
struct lagrange_mod32:false_type{};

template<class F>
struct lagrange_mod32<F,void_t<typename F::canonical_mod32>>:true_type{};

// 不要求横坐标连续。x 在域中两两不同，返回次数 < n 的插值多项式在 k 处的值。
template<class F,class K>
F lagrange_interp(const vector<F> &x,const vector<F> &y,const K &k){
	assert(x.size()==y.size());
	size_t n=x.size();
	F at(k),ans(0);
	if(!n) return ans;
	if constexpr(!lagrange_mod32<F>::value){
		for(size_t i=0;i<n;++i){
			F num(1),den(1);
			for(size_t j=0;j<n;++j)
				if(j!=i){
					num*=at-x[j];
					den*=x[i]-x[j];
				}
			assert(den!=F(0));
			ans+=y[i]*num/den;
		}
		return ans;
	} else{
		// 各项共享同一个分子。排除 x_i 后需要除以 (k-x_i)，先处理 k 命中节点的情况。
		F product(1);
		for(size_t i=0;i<n;++i){
			if(at==x[i]) return y[i];
			product*=at-x[i];
		}
		vector<F> den(n,F(1)),prefix(n+1,F(1));
		for(size_t i=0;i<n;++i){
			for(size_t j=0;j<i;++j){
				F delta=x[i]-x[j];
				den[i]*=delta;
				den[j]*=F(0)-delta;
			}
			den[i]*=at-x[i];
		}
		for(size_t i=0;i<n;++i) prefix[i+1]=prefix[i]*den[i];
		assert(prefix[n]!=F(0));
		F suffix=product/prefix[n];
		for(size_t i=n;i-->0;){
			ans+=y[i]*prefix[i]*suffix;
			suffix*=den[i];
		}
		return ans;
	}
}

// 连续横坐标 0..n-1。前缀与后缀排除第 i 项，全部分母只求一次逆。
// 例：lagrange_consecutive(vector<mint>{0,1,4},10)==100。要求 (n-1)! 可逆。
template<class F,class K>
F lagrange_consecutive(const vector<F> &y,K k){
	int n=y.size();
	if(!n) return F(0);
	F at(k),factorial(1);
	vector<F> prefix(n+1,F(1)),inv_fact(n);
	for(int i=0;i<n;++i){
		prefix[i+1]=prefix[i]*(at-F(i));
		if(i) factorial*=F(i);
	}
	inv_fact[n-1]=F(1)/factorial;
	for(int i=n-1;i>0;--i) inv_fact[i-1]=inv_fact[i]*F(i);
	F suffix(1),ans(0);
	for(int i=n-1;i>=0;--i){
		F term=y[i]*prefix[i]*suffix*inv_fact[i]*inv_fact[n-1-i];
		if((n-1-i)&1)
			ans-=term;
		else
			ans+=term;
		suffix*=at-F(i);
	}
	return ans;
}

// !!!!! 任意横坐标插值 O(n²)，连续横坐标插值 O(n)。整型除法不能代替域上的除法。 !!!!

#endif
