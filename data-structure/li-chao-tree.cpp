#ifndef OTOMACHI_DATA_STRUCTURE_LI_CHAO_TREE_CPP
#define OTOMACHI_DATA_STRUCTURE_LI_CHAO_TREE_CPP

////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/data-structure/li-chao-tree.cpp
//
////////////////////////////////////////////////////////////////
template<typename T=ll>
struct lichao{
	struct line{
		T k,b;

		T f(ll x) const{return k*x+b;}
	};

	T inf=T(2000000000000000000LL);
	int vl=-1000000000,vr=1000000000;
	vector<int> ls{0},rs{0},p{0};
	int tot=0,cnt=0,rt=0;
	vector<line> L{{0,inf}};

	inline T gv(const int &id,const ll &v) const{return L[id].f(v);}

	// 清空直线，保留定义域及无穷大。
	void set(){
		ls.assign(1,0);
		rs.assign(1,0);
		p.assign(1,0);
		L.assign(1,{0,inf});
		tot=cnt=rt=0;
	}

	// 设置整数闭区间 [l,r] 及空查询的返回值。
	void setRange(int l,int r,T x){
		assert(l<=r);
		vl=l;
		vr=r;
		inf=x;
		set();
	}

	int new_node(){
		assert(tot<INT_MAX-1);
		ls.push_back(0);
		rs.push_back(0);
		p.push_back(0);
		return ++tot;
	}

	int add(int x,int id,int l,int r){
		if(!id) id=new_node();
		if(!p[id]){
			p[id]=x;
			return id;
		}
		if(l==r){
			if(gv(x,l)<gv(p[id],l)) p[id]=x;
			return id;
		}
		int mid=l+((ll)r-l)/2;
		if(gv(x,mid)<gv(p[id],mid)) swap(x,p[id]);
		// 若两端都不更优，这条直线在整个区间内已被覆盖。
		if(gv(x,l)<gv(p[id],l))
			ls[id]=add(x,ls[id],l,mid);
		else if(gv(x,r)<gv(p[id],r))
			rs[id]=add(x,rs[id],mid+1,r);
		return id;
	}

	int upd(int x,int ql,int qr,int id,int l,int r){
		if(qr<l||ql>r) return id;
		if(!id) id=new_node();
		if(ql<=l&&r<=qr) return add(x,id,l,r);
		// 两条直线至多相交一次。只比较线段实际覆盖的区间，避免域外求值。
		if(p[id]){
			int a=max(ql,l),b=min(qr,r);
			if(!(gv(x,a)<gv(p[id],a))&&!(gv(x,b)<gv(p[id],b))) return id;
		}
		int mid=l+((ll)r-l)/2;
		if(ql<=mid){
			int a=upd(x,ql,qr,ls[id],l,mid);
			ls[id]=a;
		}
		if(mid<qr){
			int b=upd(x,ql,qr,rs[id],mid+1,r);
			rs[id]=b;
		}
		return id;
	}

	T ask(int x,int id,int l,int r) const{
		T ans=inf;
		while(id){
			ans=min(ans,gv(p[id],x));
			if(l==r) break;
			int mid=int(l+((ll)r-l)/2);
			if(x<=mid){
				id=ls[id];
				r=mid;
			} else{
				id=rs[id];
				l=mid+1;
			}
		}
		return ans;
	}

	//////////////////////////////////////////////////

	// 在整个定义域插入直线，耗时 O(log(vr-vl+1))。
	void add(line x){
		assert(cnt<INT_MAX-1);
		L.push_back(x);
		rt=add(++cnt,rt,vl,vr);
	}

	// 在闭区间 [l,r] 插入线段，耗时 O(log²(vr-vl+1))。
	void add(line x,int l,int r){
		assert(vl<=l&&l<=r&&r<=vr&&cnt<INT_MAX-1);
		L.push_back(x);
		rt=upd(++cnt,l,r,rt,vl,vr);
	}

	// 查询 x 处最小值，无直线覆盖时返回 inf，耗时 O(log V)。
	T ask(int x) const{
		assert(vl<=x&&x<=vr);
		return ask(x,rt,vl,vr);
	}
};

// 模板结束 data-structure/li-chao-tree.cpp
/////////////////////////
// 每个 k*x+b 都应在 T 的取值范围内，且不超过设定的无穷大。

#endif
