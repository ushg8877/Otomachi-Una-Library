#ifndef OTOMACHI_DATA_STRUCTURE_FENWICK_MAX_CPP
#define OTOMACHI_DATA_STRUCTURE_FENWICK_MAX_CPP

////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/data-structure/fenwick/max.cpp
//
////////////////////////////////////////////////////////////////
template<typename type=ll>
struct Max_BIT{
private:
	int first=1,last=0,n=0;
	vector<type> a;
	type e=type();

	static type empty(){
		static_assert(numeric_limits<type>::is_specialized,"Pass the empty value to setN/setRange.");
		if constexpr(numeric_limits<type>::has_infinity)
			return -numeric_limits<type>::infinity();
		else
			return numeric_limits<type>::lowest();
	}

public:
	Max_BIT(){
		if constexpr(numeric_limits<type>::is_specialized) e=empty();
	}

	void set(){
		first=1;
		last=n=0;
		a.clear();
	}

	void setRange(int l,int r,const type &v=empty()){
		ll m=(ll)r-l+1;
		assert(0<=m&&m<INT_MAX-1);
		first=l;
		last=r;
		n=m;
		e=v;
		a.assign(n+1,e);
	}

	void setN(int n,const type &v=empty()){setRange(1,n,v);}

	// 在 [l,r] 上批量初始化 a[i]=leaf(i)。
	template<class Leaf>
	void setRange(int l,int r,const type &v,Leaf &&leaf){
		setRange(l,r,v);
		for(int i=1;i<=n;++i){
			type x=leaf(int((ll)first+i-1));
			if(a[i]<x) a[i]=move(x);
			ll parent=(ll)i+(i&-i);
			if(parent<=n&&a[parent]<a[i]) a[parent]=a[i];
		}
	}

	template<class Leaf>
	void setN(int n,const type &v,Leaf &&leaf){
		setRange(1,n,v,std::forward<Leaf>(leaf));
	}

	// 将位置 i 与新值取最大，初值 e 须不大于所有合法值。
	void upd(ll x,const type &v){
		assert(first<=x&&x<=last);
		for(unsigned i=x-first+1;i<=unsigned(n);i+=i&-i){
			if(!(a[i]<v)) break;
			a[i]=v;
		}
	}

	// 查询 [first,r]。最值运算没有逆元，不能通过两次前缀查询求区间最值。
	type ask(ll x) const{
		assert((ll)first-1<=x&&x<=last);
		type ans=e;
		for(int i=x-first+1;i;i-=i&-i)
			if(ans<a[i]) ans=a[i];
		return ans;
	}
};

// 模板结束 data-structure/fenwick/max.cpp
/////////////////////////
// 使用 pair 或自定义类型时，需显式给出空区间的初值。

#endif
