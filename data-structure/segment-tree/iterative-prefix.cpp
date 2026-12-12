#ifndef OTOMACHI_DATA_STRUCTURE_SEGMENT_TREE_ITERATIVE_PREFIX_CPP
#define OTOMACHI_DATA_STRUCTURE_SEGMENT_TREE_ITERATIVE_PREFIX_CPP

////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/data-structure/segment-tree/iterative-prefix.cpp
//
////////////////////////////////////////////////////////////////
template<typename type=ll,int Base=0>
struct zkw_segt{
	static_assert(Base==0||Base==1);
	//////////////////////////////////////////////////////////////
	// 节点信息
	struct info{
		// 总和与最大前缀和，允许空前缀。
		type s,mx;

		info():s(),mx(){}

		info(const type &_s,const type &_mx):s(_s),mx(_mx){}

		inline info &operator+=(const info &y){
			type os=s;
			s+=y.s;
			type t=os+y.mx;
			mx=max(mx,t);
			return *this;
		}

		inline info operator+(const info &y) const{
			info ans=*this;
			ans+=y;
			return ans;
		}
	};

	/////////////////////////////////////////////////////////////////
	// 线段树内部操作
private:
	int n=0,base=0;
	vector<info> a;

	void modify(int x,info v){
		x+=base+1;
		a[x]=v;
		while(x>1) x>>=1,a[x]=a[x<<1]+a[x<<1|1];
	}

	info query(int l,int r) const{
		unsigned i=base+l+1,j=base+r+2;
		int h=__lg((i-1)^j);
		unsigned mid=j>>h<<h;
		info prefix,suffix;
		for(;i<mid;i+=i&-i) prefix+=a[i>>__builtin_ctz(i)];
		for(;j>mid;j&=j-1) suffix=a[(j>>__builtin_ctz(j))-1]+suffix;
		return prefix+suffix;
	}

	/////////////////////////////////////////////////////////////////
	// 线段树对外接口
public:
	void setN(int _n){
		assert(1<=_n&&_n<(1<<29));
		n=_n;
		base=1;
		while(base<n+2) base*=2;
		a.assign(size_t(2)*base,info());
	}

	// 批量初始化 [Base,Base+n)，耗时 O(n)。
	template<class Leaf>
	void setN(int count,Leaf &&leaf){
		setN(count);
		for(int i=0;i<n;i++){
			type x=leaf(i+Base);
			a[base+1+i]=info(x,max(type{},x));
		}
		for(int i=base-1;i>0;--i) a[i]=a[2*i]+a[2*i+1];
	}

	// 用单个值设置叶子，最大前缀和允许取空前缀。
	void upd(int x,const type &a){upd(x,a,max(type(),a));}

	// 直接设置叶子的总和与最大前缀和。
	void upd(int x,const type &a,const type &b){
		x-=Base;
		assert(0<=x&&x<n);
		modify(x,info(a,b));
	}

	type ask(int l,int r) const{
		l-=Base;
		r-=Base;
		assert(0<=l&&l<=r&&r<n);
		return query(l,r).mx;
	}

	// O(log n) 求合法的最大 r，返回 {r,info}，空区间取 r=l-1。
	// 空区间满足 f，区间延长时 f 只能由真变假。
	template<class F>
	pair<ll,info> max_right(ll l,F f) const{
		l-=Base;
		assert(0<=l&&l<=n);
		info s;
		bool ok=f(s);
		assert(ok);
		(void)ok;
		if(l==n) return {l-1+Base,s};
		int p=l+base+1;
		do{
			while(!(p&1)) p>>=1;
			info next=s+a[p];
			if(!f(next)){
				while(p<base){
					p<<=1;
					info t=s+a[p];
					if(f(t)){
						s=t;
						p++;
					}
				}
				return {p-base-2+Base,s};
			}
			s=move(next);
			p++;
		} while((p&-p)!=p);
		return {n-1+Base,s};
	}

	// 求合法的最小 l，返回 {l,info}，空区间取 l=r+1。
	// 谓词要求同上，合并顺序仍为从左到右。
	template<class F>
	pair<ll,info> min_left(ll r,F f) const{
		r-=Base;
		assert(-1<=r&&r<n);
		info s;
		bool ok=f(s);
		assert(ok);
		(void)ok;
		if(r==-1) return {Base,s};
		int p=r+base+2;
		do{
			p--;
			while(p>1&&(p&1)) p>>=1;
			info next=a[p]+s;
			if(!f(next)){
				while(p<base){
					p=p<<1|1;
					info t=a[p]+s;
					if(f(t)){
						s=t;
						p--;
					}
				}
				return {p-base+Base,s};
			}
			s=move(next);
		} while((p&-p)!=p);
		return {Base,s};
	}
};

// 模板结束 data-structure/segment-tree/iterative-prefix.cpp
/////////////////////////
// 谓词必须单调，且对单位元返回真。

#endif
