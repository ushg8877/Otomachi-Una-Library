#ifndef OTOMACHI_DATA_STRUCTURE_FENWICK_FENWICK_CPP
#define OTOMACHI_DATA_STRUCTURE_FENWICK_FENWICK_CPP

////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/data-structure/fenwick/fenwick.cpp
//
////////////////////////////////////////////////////////////////
// info() 为单位元，+= 满足结合律和交换律。
template<typename info=ll>
struct BIT{
private:
	int first=1,last=0,n=0;
	vector<info> a;

	info query(int x) const{
		info ans=info();
		for(;x;x-=x&-x) ans+=a[x];
		return ans;
	}

public:
	void set(){
		first=1;
		last=n=0;
		a.clear();
	}

	void setRange(int l,int r){
		ll m=(ll)r-l+1;
		assert(0<=m&&m<INT_MAX-1);
		first=l;
		last=r;
		n=m;
		a.assign(n+1,info());
	}

	void setN(int n){setRange(1,n);}

	// 在 [l,r] 上初始化 a[i]=f(i)，耗时 O(n)。
	template<class F>
	void setRange(int l,int r,F f){
		setRange(l,r);
		for(int i=1;i<=n;i++){
			a[i]+=f((int)((ll)first+i-1));
			ll j=(ll)i+(i&-i);
			if(j<=n) a[j]+=a[i];
		}
	}

	template<class F>
	void setN(int n,F f){
		setRange(1,n,move(f));
	}

	void add(ll x,const info &v){
		assert(!a.empty()&&first<=x&&x<=(ll)last+1);
		// last+1 仅作差分哨兵，不会被查询，无需写入。
		for(unsigned i=x-first+1;i<=unsigned(n);i+=i&-i) a[i]+=v;
	}

	// 前缀查询 O(log n)，ask(first-1) 返回单位元。
	info ask(ll x) const{
		assert((ll)first-1<=x&&x<=last);
		return query(x-first+1);
	}

	// 区间查询 O(log n)，仅此接口要求支持减法。
	info ask(int l,int r) const{
		assert(first<=l&&(ll)l<=1ll+r&&r<=last);
		if(l>r) return info();
		int x=r-first+1,y=l-first;
		info right{},left{};
		while(x>y){
			right+=a[x];
			x-=x&-x;
		}
		while(y>x){
			left+=a[y];
			y-=y&-y;
		}
		return right-left;
	}

	// 返回非空前缀首次满足单调谓词的位置。
	// 无解时返回 last+1。例：lower_bound([&](ll s){return s>=k;});
	template<class Pred>
	ll lower_bound(Pred &&reached) const{
		int k=0;
		info sum{};
		for(int step=n?1<<__lg(n):0;step;step>>=1){
			int j=k+step;
			if(j>n) continue;
			info next=sum;
			next+=a[j];
			if(!reached(next)){
				sum=move(next);
				k=j;
			}
		}
		return (ll)first+k;
	}
};

// 区间加、区间和。依次调用 setRange(l,r)、add(l,r,v)、ask(l,r)。
template<typename type=ll>
struct rars{
	int vl=1,vr=0;
	BIT<type> T0,T1;

	void set(){
		vl=1;
		vr=0;
		T0.set();
		T1.set();
	}

	void setRange(int l,int r){
		vl=l;
		vr=r;
		T0.setRange(l,r);
		T1.setRange(l,r);
	}

	void setN(int n){setRange(1,n);}

	// 给 [l,r] 加 x，内部处理差分末尾的哨兵。
	void add(int l,int r,const type &x){
		assert(vl<=l&&(ll)l<=1ll+r&&r<=vr);
		if(l>r) return;
		ll a=(ll)l-vl+1,b=(ll)r-vl+2;
		T0.add(l,x);
		T1.add(l,x*a);
		if(r!=vr){
			T0.add((ll)r+1,-x);
			T1.add((ll)r+1,-(x*b));
		}
	}

	type query(ll x) const{return T0.ask(x)*(x-vl+2)-T1.ask(x);}

	type ask(int l,int r) const{
		assert(vl<=l&&(ll)l<=1ll+r&&r<=vr);
		return l<=r?query(r)-query((ll)l-1):type();
	}
};

// 模板结束 data-structure/fenwick/fenwick.cpp
/////////////////////////

#endif
