#ifndef OTOMACHI_DATA_STRUCTURE_SEGMENT_TREE_DYNAMIC_CPP
#define OTOMACHI_DATA_STRUCTURE_SEGMENT_TREE_DYNAMIC_CPP

////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/data-structure/segment-tree/dynamic.cpp
//
////////////////////////////////////////////////////////////////
// info() 为单位元，+ 和 += 按从左到右的顺序合并。
template<typename info=ll>
struct dynamic_segt{
private:
	int L=-1e9,R=1e9,tot=0;

	struct node{
		int p=0,left=0,right=0;
		info self=info(),aggregate=info();
	};

	vector<node> tree=vector<node>(1);
	int root=0;

	int new_node(int p,const info &x){
		assert(tree.size()<INT_MAX);
		tree.push_back({p,0,0,x,x});
		return ++tot;
	}

	inline void pushup(int id){
		tree[id].aggregate=tree[tree[id].left].aggregate+tree[id].self+tree[tree[id].right].aggregate;
	}

	int add(int p,info v,int id,int l,int r){
		if(!id) return new_node(p,v);
		if(tree[id].p==p){
			tree[id].self+=v;
			pushup(id);
			return id;
		}
		int mid=l+((ll)r-l)/2;
		// 每个实点只占一个节点。交换后仍满足 左子树 < 当前点 < 右子树。
		if(p<=mid){
			if(p>tree[id].p) swap(tree[id].p,p),swap(tree[id].self,v);
			int x=add(p,move(v),tree[id].left,l,mid);
			tree[id].left=x;
		} else{
			if(p<tree[id].p) swap(tree[id].p,p),swap(tree[id].self,v);
			int x=add(p,move(v),tree[id].right,mid+1,r);
			tree[id].right=x;
		}
		pushup(id);
		return id;
	}

	void query(int query_left,int query_right,int id,int l,int r,info &X) const{
		if(!id) return;
		if(query_left<=l&&r<=query_right){
			X+=tree[id].aggregate;
			return;
		}
		int mid=l+((ll)r-l)/2;
		if(query_left<=mid&&query_left<tree[id].p) query(query_left,query_right,tree[id].left,l,mid,X);
		if(query_left<=tree[id].p&&tree[id].p<=query_right) X+=tree[id].self;
		if(mid<query_right&&tree[id].p<query_right) query(query_left,query_right,tree[id].right,mid+1,r,X);
	}

	template<class F>
	ll search(int q,bool reverse_scan,F &f,info &s,int id,int l,int r) const{
		if(!id||(reverse_scan?l>q:r<q)) return reverse_scan?(ll)L-1:(ll)R+1;
		if(reverse_scan?r<=q:q<=l){
			info t=reverse_scan?tree[id].aggregate+s:s+tree[id].aggregate;
			if(f(t)){
				s=move(t);
				return reverse_scan?(ll)L-1:(ll)R+1;
			}
			if(l==r) return l;
		}
		int mid=l+((ll)r-l)/2;
		ll p=reverse_scan?search(q,reverse_scan,f,s,tree[id].right,mid+1,r)
		                    :search(q,reverse_scan,f,s,tree[id].left,l,mid);
		if(p!=(reverse_scan?(ll)L-1:(ll)R+1)) return p;
		// 当前节点自己持有一个实点，查询顺序必须夹在两棵子树之间。
		if(reverse_scan?tree[id].p<=q:q<=tree[id].p){
			info t=reverse_scan?tree[id].self+s:s+tree[id].self;
			if(!f(t)) return tree[id].p;
			s=move(t);
		}
		return reverse_scan?search(q,reverse_scan,f,s,tree[id].left,l,mid)
		                    :search(q,reverse_scan,f,s,tree[id].right,mid+1,r);
	}

public:
	int nodes() const{return tot;}

	info all() const{return tree[root].aggregate;}

	void set(int m=0){
		assert(m>=0);
		tot=root=0;
		tree.assign(1,node());
		tree.reserve((size_t)m+1);
	}

	// 设置整数坐标范围并清空，预留 m 个节点。
	void setRange(int l,int r,int m=0){
		assert(l<=r);
		L=l;
		R=r;
		set(m);
	}

	// 给位置 p 加 x，耗时 O(log(R-L+1))。
	void add(int p,const info &x){
		assert(L<=p&&p<=R);
		root=add(p,x,root,L,R);
	}

	// 查询 [l,r] 的信息，不存在的位置贡献单位元。
	info ask(int l,int r) const{
		assert(L<=l&&l<=r&&r<=R);
		info X=info();
		query(l,r,root,L,R,X);
		return X;
	}

	// 求区间信息满足 f 的最大 r，返回 {r,info}，空区间取 r=l-1。
	// O(log(R-L+1))。空区间满足 f，区间延长时 f 只能由真变假。
	template<class F>
	pair<ll,info> max_right(ll l,F f) const{
		assert(L<=l&&l<=(ll)R+1);
		info s=info();
		bool ok=f(s);
		assert(ok);
		(void)ok;
		if(l==(ll)R+1) return {l-1,s};
		ll p=search((int)l,false,f,s,root,L,R);
		return {p-1,s};
	}

	// 求区间信息满足 f 的最小 l，返回 {l,info}，空区间取 l=r+1。
	// 谓词要求同上，合并顺序仍为从左到右。
	template<class F>
	pair<ll,info> min_left(ll r,F f) const{
		assert((ll)L-1<=r&&r<=R);
		info s=info();
		bool ok=f(s);
		assert(ok);
		(void)ok;
		if(r==(ll)L-1) return {r+1,s};
		ll p=search((int)r,true,f,s,root,L,R);
		return {p+1,s};
	}
};

// 模板结束 data-structure/segment-tree/dynamic.cpp
/////////////////////////
// 谓词必须单调，且对单位元返回真。

#endif
