#ifndef OTOMACHI_DATA_STRUCTURE_FENWICK_SUM_CPP
#define OTOMACHI_DATA_STRUCTURE_FENWICK_SUM_CPP

////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/data-structure/fenwick/sum.cpp
//
////////////////////////////////////////////////////////////////
template<typename type=ll>
struct Sum_BIT{
private:
	int first=1,last=0,n=0;
	vector<type> a;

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
		a.assign(n+1,type());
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

	// 单点加，允许使用 last+1 作为差分哨兵。
	void add(ll x,const type &v){
		assert(!a.empty()&&first<=x&&x<=(ll)last+1);
		// last+1 仅作差分哨兵，不会被查询，无需写入。
		for(unsigned i=x-first+1;i<=unsigned(n);i+=i&-i) a[i]+=v;
	}

	type ask(ll x) const{
		assert((ll)first-1<=x&&x<=last);
		type ans=type();
		for(int i=x-first+1;i;i-=i&-i) ans+=a[i];
		return ans;
	}

	type ask(int l,int r) const{
		assert(first<=l&&(ll)l<=1ll+r&&r<=last);
		if(l>r) return type();
		int x=r-first+1,y=l-first;
		type right{},left{};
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
		type sum{};
		for(int step=n?1<<__lg(n):0;step;step>>=1){
			int j=k+step;
			if(j>n) continue;
			type next=sum;
			next+=a[j];
			if(!reached(next)){
				sum=move(next);
				k=j;
			}
		}
		return (ll)first+k;
	}
};

// 模板结束 data-structure/fenwick/sum.cpp
/////////////////////////

#endif
