#ifndef OTOMACHI_DATA_STRUCTURE_SEGMENT_TREE_RANGE_ADD_SUM_CPP
#define OTOMACHI_DATA_STRUCTURE_SEGMENT_TREE_RANGE_ADD_SUM_CPP

////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/data-structure/segment-tree/range-add-sum.cpp
//
////////////////////////////////////////////////////////////////
template<typename type=ll>
struct AddSum_segt{
private:
	// 每个节点的聚合已经计入自身标记，两个孩子还未计入该标记。
	struct node{
		type aggregate=type(),pending=type();
	};

	int first=1,last=0;
	vector<node> tree;

	inline void pushup(int id){tree[id].aggregate=tree[id<<1].aggregate+tree[id<<1|1].aggregate;}

	template<class F>
	void build(int id,int l,int r,F &f){
		if(l==r){
			tree[id].aggregate=f(l);
			return;
		}
		int mid=l+(r-l)/2;
		build(id<<1,l,mid,f);
		build(id<<1|1,mid+1,r,f);
		pushup(id);
	}

	inline void push(int id,const type &x,int len){
		tree[id].aggregate+=x*len;
		if(len>1) tree[id].pending+=x;
	}

	inline void pushdown(int id,int l,int r){
		type x=tree[id].pending;
		if(x==type()) return;
		int mid=l+(r-l)/2;
		push(id<<1,x,mid-l+1);
		push(id<<1|1,x,r-mid);
		tree[id].pending=type();
	}

	void update(int x,const type &v,bool assign,int id,int l,int r){
		while(l<r){
			pushdown(id,l,r);
			int mid=l+(r-l)/2;
			id=2*id+(x>mid);
			if(x<=mid)
				r=mid;
			else
				l=mid+1;
		}
		if(assign)
			tree[id].aggregate=v;
		else
			tree[id].aggregate+=v;
		for(id/=2;id;id/=2) pushup(id);
	}

	// 区间跨过中点后，分别修改左子树的后缀、右子树的前缀。
	// 每层只沿一个边界向下，另一侧若被完全覆盖就直接挂标记。
	template<bool Suffix>
	void modify_side(int p,const type &x,int id,int l,int r){
		int top=id;
		while(p!=(Suffix?l:r)){
			int mid=l+(r-l)/2;
			pushdown(id,l,r);
			if(p<=mid){
				if constexpr(Suffix) push(2*id+1,x,r-mid);
				id=2*id;
				r=mid;
			} else{
				if constexpr(!Suffix) push(2*id,x,mid-l+1);
				id=2*id+1;
				l=mid+1;
			}
		}
		push(id,x,r-l+1);
		for(id/=2;id>=top;id/=2) pushup(id);
	}

	void modify(int ql,int qr,const type &x,int id,int l,int r){
		while(ql!=l||qr!=r){
			int mid=l+(r-l)/2;
			pushdown(id,l,r);
			if(qr<=mid){
				id=2*id;
				r=mid;
			} else if(ql>mid){
				id=2*id+1;
				l=mid+1;
			} else{
				modify_side<true>(ql,x,2*id,l,mid);
				modify_side<false>(qr,x,2*id+1,mid+1,r);
				pushup(id);
				break;
			}
		}
		if(ql==l&&qr==r) push(id,x,r-l+1);
		for(id/=2;id;id/=2) pushup(id);
	}

	template<bool Suffix>
	type query_side(int p,int id,int l,int r,type pending) const{
		type result{};
		while(p!=(Suffix?l:r)){
			int mid=l+(r-l)/2;
			pending+=tree[id].pending;
			if(p<=mid){
				if constexpr(Suffix) result+=tree[2*id+1].aggregate+pending*(r-mid);
				id=2*id;
				r=mid;
			} else{
				if constexpr(!Suffix) result+=tree[2*id].aggregate+pending*(mid-l+1);
				id=2*id+1;
				l=mid+1;
			}
		}
		return result+(tree[id].aggregate+pending*(r-l+1));
	}

	// 查询只携带祖先标记，不写入任何节点。
	type query(int ql,int qr,int id,int l,int r,type pending) const{
		while(ql!=l||qr!=r){
			int mid=l+(r-l)/2;
			pending+=tree[id].pending;
			if(qr<=mid){
				id=2*id;
				r=mid;
			} else if(ql>mid){
				id=2*id+1;
				l=mid+1;
			} else
				return query_side<true>(ql,2*id,l,mid,pending)+
				       query_side<false>(qr,2*id+1,mid+1,r,pending);
		}
		return tree[id].aggregate+pending*(r-l+1);
	}

	int find(type x,bool reverse_scan) const{
		int id=1,l=first,r=last;
		type pending=type();
		while(l<r){
			int mid=l+(r-l)/2;
			pending+=tree[id].pending;
			type aggregate=tree[id<<1|reverse_scan].aggregate+pending*(reverse_scan?r-mid:mid-l+1);
			bool right=reverse_scan;
			if(x>aggregate){
				x-=aggregate;
				right=!right;
			}
			id=id<<1|right;
			if(right)
				l=mid+1;
			else
				r=mid;
		}
		return l;
	}

	template<class F>
	// 仅对完整覆盖的节点测试谓词，将通过测试的整段合并到累加器。
	ll search(int q,bool reverse_scan,F &f,type &aggregate,int id,int l,int r,type pending) const{
		if(reverse_scan?l>q:r<q) return reverse_scan?(ll)first-1:(ll)last+1;
		if(reverse_scan?r<=q:q<=l){
			type t=aggregate+tree[id].aggregate+pending*(r-l+1);
			if(f(t)){
				aggregate=t;
				return reverse_scan?(ll)first-1:(ll)last+1;
			}
			if(l==r) return l;
		}
		int mid=l+(r-l)/2;
		pending+=tree[id].pending;
		ll p=reverse_scan?search(q,reverse_scan,f,aggregate,id<<1|1,mid+1,r,pending)
		                    :search(q,reverse_scan,f,aggregate,id<<1,l,mid,pending);
		if(p!=(reverse_scan?(ll)first-1:(ll)last+1)) return p;
		return reverse_scan?search(q,reverse_scan,f,aggregate,id<<1,l,mid,pending)
		                    :search(q,reverse_scan,f,aggregate,id<<1|1,mid+1,r,pending);
	}

public:
	void set(){
		first=1;
		last=0;
		tree.clear();
	}

	void set(int l,int r){
		ll n=(ll)r-l+1;
		assert(0<=n&&n<=INT_MAX/4);
		first=l;
		last=r;
		tree.assign(n?2<<__lg(2*n-1):0,node());
	}

	void setN(int n){set(1,n);}

	// 在 [l,r] 上初始化 a[i]=f(i)，耗时 O(n)。
	template<class F>
	void set(int l,int r,F f){
		set(l,r);
		if(l<=r) build(1,l,r,f);
	}

	template<class F>
	void setN(int n,F f){
		set(1,n,move(f));
	}

	void upd(int x,const type &v){
		assert(first<=x&&x<=last);
		update(x,v,true,1,first,last);
	}

	void add(int x,const type &v){
		assert(first<=x&&x<=last);
		update(x,v,false,1,first,last);
	}

	void add(int l,int r,const type &v){
		assert(first<=l&&(ll)l<=1ll+r&&r<=last);
		if(l<=r&&!(v==type{})) modify(l,r,v,1,first,last);
	}

	type ask(int l,int r) const{
		assert(first<=l&&(ll)l<=1ll+r&&r<=last);
		if(l>r) return type{};
		if(l==first&&r==last) return tree[1].aggregate;
		return query(l,r,1,first,last,type());
	}

	type ask(int x) const{return ask(x,x);}

	type ask() const{return tree.empty()?type():tree[1].aggregate;}

	// find_* 还要求支持比较和 -=，且叶子值均非负。
	int find_first(type x) const{
		assert(!tree.empty()&&type()<x&&x<=tree[1].aggregate);
		return find(x,false);
	}

	int find_last(type x) const{
		assert(!tree.empty()&&type()<x&&x<=tree[1].aggregate);
		return find(x,true);
	}

	// 求区间信息满足 f 的最大 r，返回 {r,info}，空区间取 r=l-1。
	// O(log n)。空区间满足 f，区间延长时 f 只能由真变假。
	template<class F>
	pair<ll,type> max_right(ll l,F f) const{
		assert(first<=l&&l<=(ll)last+1);
		type aggregate=type();
		bool ok=f(aggregate);
		assert(ok);
		(void)ok;
		if(l==(ll)last+1) return {l-1,aggregate};
		ll p=search((int)l,false,f,aggregate,1,first,last,type());
		return {p-1,aggregate};
	}

	// 求区间信息满足 f 的最小 l，返回 {l,info}，空区间取 l=r+1。
	// 谓词要求同上，合并顺序仍为从左到右。
	template<class F>
	pair<ll,type> min_left(ll r,F f) const{
		assert((ll)first-1<=r&&r<=last);
		type aggregate=type();
		bool ok=f(aggregate);
		assert(ok);
		(void)ok;
		if(r==(ll)first-1) return {r+1,aggregate};
		ll p=search((int)r,true,f,aggregate,1,first,last,type());
		return {p+1,aggregate};
	}
};

// 模板结束 data-structure/segment-tree/range-add-sum.cpp
/////////////////////////
// 按前缀和二分时，所有叶子值必须非负。
// 谓词必须单调，且对单位元返回真。

#endif
