#ifndef OTOMACHI_DATA_STRUCTURE_LI_CHAO_TREE_STATIC_CPP
#define OTOMACHI_DATA_STRUCTURE_LI_CHAO_TREE_STATIC_CPP

////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/data-structure/li-chao-tree-static.cpp
//
////////////////////////////////////////////////////////////////
// F 须定义 value_type 及常成员函数 operator()(ll)。例如
// struct F{using value_type=ll;ll k,b;int id;
//     ll operator()(ll x)const{return k*x+b;}
// };
// COMPRESS=true 时离散化横坐标，MINIMIZE=true 时取最小值。
template<typename F,bool COMPRESS=true,bool MINIMIZE=true>
struct LiChao{
	using T=typename F::value_type;
	int n=0,sz=1;
	ll lo=0,hi=0;
	vector<ll> X;
	vector<F> a;

	// 初始化可查询的横坐标，所有询问点均须属于 X。
	// f 为空节点的默认函数，不能优于任何插入的函数。
	// 求最小值传 F{0,LLONG_MAX,-1}，求最大值传 F{0,LLONG_MIN,-1}，耗时 O(n log n)。
	void set(vector<ll> x,const F &f){
		static_assert(COMPRESS);
		X=move(x);
		if(!is_sorted(X.begin(),X.end())) sort(X.begin(),X.end());
		X.erase(unique(X.begin(),X.end()),X.end());
		assert(!X.empty()&&X.size()<=(1<<29));
		n=X.size();
		build(f);
	}

	// 初始化 [l,r) 中全部整数坐标，要求 COMPRESS=false。
	// 空间 O(r-l)，f 为空节点的默认函数。
	void setRange(ll l,ll r,const F &f){
		static_assert(!COMPRESS);
		assert(l<r&&(__int128)r-l<=(1<<29));
		lo=l;
		hi=r;
		n=r-l;
		build(f);
	}

	// 清空已插入的函数，保留横坐标及默认函数。
	void set(){
		assert(n);
		fill(a.begin()+1,a.end(),a[0]);
	}

	// 在整个定义域插入函数，耗时 O(log n)。
	void add(F f){
		assert(n);
		add(1,move(f));
	}

	// 仅在左闭右开区间 [l,r) 插入函数，耗时 O(log² n)。
	void add(F f,ll l,ll r){
		assert(n&&l<=r);
		if constexpr(!COMPRESS){
			assert(lo<=l&&r<=hi);
		}
		int L=idx(l)+sz,R=idx(r)+sz;
		if(L==R) return;
		// 将半开区间按最高差异位分成左右两部分，各自跳过最大对齐块。
		int h=__lg((L-1)^R);
		int mid=R>>h<<h;
		for(;L<mid;L+=L&-L) add(L>>__builtin_ctz(L),f);
		for(;R>mid;R&=R-1) add((R>>__builtin_ctz(R))-1,f);
	}

	// 返回最优值及对应函数，并列时任选一个，耗时 O(log n)。
	// 所有函数值均应在 F::value_type 的取值范围内。
	pair<T,F> ask(ll x) const{
		assert(n);
		int p=idx(x);
		if constexpr(COMPRESS){
			assert(p<n&&X[p]==x);
		} else{
			assert(lo<=x&&x<hi);
		}
		int best=0;
		T ans=a[best](x);
		for(int i=p+sz;i;i>>=1){
			T v=a[i](x);
			if(better(v,ans)) ans=v,best=i;
		}
		return {ans,a[best]};
	}

private:
	void build(const F &f){
		sz=1;
		while(sz<n) sz<<=1;
		a.assign(sz*2,f);
	}

	static bool better(const T &x,const T &y){
		if constexpr(MINIMIZE)
			return x<y;
		else
			return y<x;
	}

	int idx(ll x) const{
		if constexpr(COMPRESS)
			return lower_bound(X.begin(),X.end(),x)-X.begin();
		else{
			assert(lo<=x&&x<=hi);
			return x-lo;
		}
	}

	ll coord(int i) const{
		i=min(i,n-1);
		if constexpr(COMPRESS)
			return X[i];
		else
			return lo+i;
	}

	void add(int i,F f){
		int k=31-__builtin_clz((unsigned)i),len=sz>>k;
		int l=(i-(1<<k))*len,r=l+len;
		while(l<r){
			bool wins_left=better(f(coord(l)),a[i](coord(l)));
			if(l+1==r){
				if(wins_left) a[i]=move(f);
				return;
			}
			bool wins_right=better(f(coord(r-1)),a[i](coord(r-1)));
			if(wins_left&&wins_right){
				a[i]=move(f);
				return;
			}
			if(!wins_left&&!wins_right) return;
			int m=l+(r-l)/2;
			bool wins_mid=better(f(coord(m)),a[i](coord(m)));
			// 将中点更优的函数留在当前节点，另一个函数至多在单侧胜出。
			if(wins_mid) swap(a[i],f);
			if(wins_left!=wins_mid)
				i=i*2,r=m;
			else
				i=i*2+1,l=m;
		}
	}
};

// 模板结束 data-structure/li-chao-tree-static.cpp
/////////////////////////
// 定义域内任意两个函数的优劣关系至多交换一次。

#endif
