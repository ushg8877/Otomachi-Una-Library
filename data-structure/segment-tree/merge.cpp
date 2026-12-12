#ifndef OTOMACHI_DATA_STRUCTURE_SEGMENT_TREE_MERGE_CPP
#define OTOMACHI_DATA_STRUCTURE_SEGMENT_TREE_MERGE_CPP

////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/data-structure/segment-tree/merge.cpp
//
////////////////////////////////////////////////////////////////
// info() 为单位元，a+b 合并相邻区间。
template<typename info=ll,int Base=0>
struct segt_merge{
	static_assert(Base==0||Base==1);

private:
	vector<info> tree=vector<info>(1);
	vector<int> left{0},right{0};
	int n=0,tot=0;

	inline void pushup(int id){tree[id]=tree[left[id]]+tree[right[id]];}

	int add(int x,const info &v,int id,int l,int r){
		if(!id){
			assert(tot<INT_MAX-1);
			id=++tot;
			tree.emplace_back();
			left.push_back(0);
			right.push_back(0);
		}
		if(l==r){
			tree[id]+=v;
			return id;
		}
		int mid=l+(r-l)/2;
		if(x<=mid){
			int t=add(x,v,left[id],l,mid);
			left[id]=t;
		} else{
			int t=add(x,v,right[id],mid+1,r);
			right[id]=t;
		}
		pushup(id);
		return id;
	}

	info query(int query_left,int query_right,int id,int l,int r) const{
		if(!id) return info();
		if(query_left<=l&&r<=query_right) return tree[id];
		int mid=l+(r-l)/2;
		if(query_right<=mid) return query(query_left,query_right,left[id],l,mid);
		if(query_left>mid) return query(query_left,query_right,right[id],mid+1,r);
		return query(query_left,query_right,left[id],l,mid)+query(query_left,query_right,right[id],mid+1,r);
	}

	template<class F>
	void merge(int &u,int v,int l,int r,F &f){
		// 任意一侧为空时可以直接移交整棵子树。
		if(!v) return;
		if(!u){
			u=v;
			return;
		}
		if(l==r){
			f(tree[u],tree[v],l);
			return;
		}
		int mid=l+(r-l)/2;
		merge(left[u],left[v],l,mid,f);
		merge(right[u],right[v],mid+1,r,f);
		pushup(u);
	}

	template<class F>
	ll search(int q,bool reverse_scan,F &f,info &s,int id,int l,int r) const{
		if(!id||(reverse_scan?l>q:r<q)) return reverse_scan?Base-1LL:(ll)n+1;
		if(reverse_scan?r<=q:q<=l){
			info t=reverse_scan?tree[id]+s:s+tree[id];
			if(f(t)){
				s=move(t);
				return reverse_scan?Base-1LL:(ll)n+1;
			}
			if(l==r) return l;
		}
		int mid=l+((ll)r-l)/2;
		ll p=reverse_scan?search(q,reverse_scan,f,s,right[id],mid+1,r)
		                    :search(q,reverse_scan,f,s,left[id],l,mid);
		if(p!=(reverse_scan?Base-1LL:(ll)n+1)) return p;
		return reverse_scan?search(q,reverse_scan,f,s,left[id],l,mid)
		                    :search(q,reverse_scan,f,s,right[id],mid+1,r);
	}

public:
	void reserve(size_t nodes){
		assert(nodes<INT_MAX);
		tree.reserve(nodes+1);
		left.reserve(nodes+1);
		right.reserve(nodes+1);
	}

	// 按原约定传入最大下标，闭区间为 [Base,n]。树根编号 0 仍表示空树。
	void setN(int _n){
		assert(_n>=0);
		n=_n;
		tot=0;
		tree.assign(1,info());
		left.assign(1,0);
		right.assign(1,0);
	}

	// 给叶子 x 加 v，仅此接口要求 info 支持 +=，耗时 O(log n)。
	void add(int &id,int x,const info &v){
		assert(Base<=x&&x<=n);
		assert(0<=id&&id<=tot);
		id=add(x,v,id,Base,n);
	}

	// 查询 [l,r] 的聚合值，空节点贡献 info()，耗时 O(log n)。
	info ask(int rt,int l,int r) const{
		assert(0<=rt&&rt<=tot&&Base<=l&&l<=r&&r<=n);
		return query(l,r,rt,Base,n);
	}

	info ask(int rt,int x) const{return ask(rt,x,x);}

	// 将 y 并入 x，重合的叶子用 f(info &a,const info &b,int p) 合并。
	// 一侧为空时直接移入另一侧子树，总耗时与被合并的节点数成正比。
	template<class F>
	void merge(int &x,int &y,F f){
		assert(0<=x&&x<=tot&&0<=y&&y<=tot&&(&x!=&y)&&(!x||x!=y));
		merge(x,y,Base,n,f);
		y=0;
	}

	// 默认用 a+=b 合并叶子。
	void merge(int &x,int &y){
		merge(x,y,[](info &a,const info &b,int){a+=b;});
	}

	// 求区间信息满足 f 的最大 r，返回 {r,info}，空区间取 r=l-1。
	// O(log n)。空区间满足 f，区间延长时 f 只能由真变假。
	template<class F>
	pair<ll,info> max_right(int rt,ll l,F f) const{
		assert(0<=rt&&rt<=tot&&Base<=l&&l<=(ll)n+1);
		info s=info();
		bool ok=f(s);
		assert(ok);
		(void)ok;
		if(l==(ll)n+1) return {l-1,s};
		ll p=search((int)l,false,f,s,rt,Base,n);
		return {p-1,s};
	}

	// 求区间信息满足 f 的最小 l，返回 {l,info}，空区间取 l=r+1。
	// 谓词要求同上，合并顺序仍为从左到右。
	template<class F>
	pair<ll,info> min_left(int rt,ll r,F f) const{
		assert(0<=rt&&rt<=tot&&Base-1LL<=r&&r<=n);
		info s=info();
		bool ok=f(s);
		assert(ok);
		(void)ok;
		if(r==Base-1LL) return {r+1,s};
		ll p=search((int)r,true,f,s,rt,Base,n);
		return {p+1,s};
	}
};

// 模板结束 data-structure/segment-tree/merge.cpp
/////////////////////////
// 合并后只保留新的树根，请勿继续使用原来的两棵树。
// 谓词必须单调，且对单位元返回真。

#endif
