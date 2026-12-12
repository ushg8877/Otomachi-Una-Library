#ifndef OTOMACHI_DATA_STRUCTURE_SEGMENT_TREE_LAZY_CPP
#define OTOMACHI_DATA_STRUCTURE_SEGMENT_TREE_LAZY_CPP

////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/data-structure/segment-tree/lazy.cpp
//
////////////////////////////////////////////////////////////////
// info() 为空区间的单位元，a+b 合并相邻区间。
// info+=lazt 将标记作用于信息，old+=new 按时间顺序复合标记。
// lazt() 为单位标记，用 empty() 判断是否为空，用 set() 清空。
template<typename info,typename lazt>
struct lazy_segt{
private:
	int first=1,last=0;
	vector<info> tree;
	vector<lazt> pending;

	inline void push(int id,const lazt &x,int len){
		tree[id]+=x;
		if(len>1) pending[id]+=x;
	}

	inline void pushdown(int id,int l,int r){
		// 下传时必须先执行孩子已有的标记，再执行当前节点的标记。
		if(pending[id].empty()) return;
		int mid=l+(r-l)/2;
		push(id<<1,pending[id],mid-l+1);
		push(id<<1|1,pending[id],r-mid);
		pending[id].set();
	}

	inline void pushup(int id){tree[id]=tree[id<<1]+tree[id<<1|1];}

	template<class F>
	void build(int id,int l,int r,F &f){
		if(l==r){
			tree[id]=f(l);
			return;
		}
		int mid=l+(r-l)/2;
		build(id<<1,l,mid,f);
		build(id<<1|1,mid+1,r,f);
		pushup(id);
	}

	template<class F>
	void modify(int x,F &f,int id,int l,int r){
		while(l<r){
			pushdown(id,l,r);
			int mid=l+(r-l)/2;
			id=2*id+(x>mid);
			if(x<=mid)
				r=mid;
			else
				l=mid+1;
		}
		f(tree[id]);
		for(id/=2;id;id/=2) pushup(id);
	}

	// 区间跨过中点后，分别修改左子树的后缀、右子树的前缀。
	// 每层只沿一个边界向下，另一侧若被完全覆盖就直接挂标记。
	template<bool Suffix>
	void modify_side(int p,const lazt &x,int id,int l,int r){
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

	void modify(int ql,int qr,const lazt &x,int id,int l,int r){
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

	info query(int query_left,int query_right,int id,int l,int r){
		if(query_left<=l&&r<=query_right) return tree[id];
		int mid=l+(r-l)/2;
		pushdown(id,l,r);
		if(query_right<=mid) return query(query_left,query_right,id<<1,l,mid);
		if(mid<query_left) return query(query_left,query_right,id<<1|1,mid+1,r);
		return query(query_left,query_right,id<<1,l,mid)+
		       query(query_left,query_right,id<<1|1,mid+1,r);
	}

	int find_first(info x,int id,int l,int r){
		if(l==r) return l;
		int mid=l+(r-l)/2;
		pushdown(id,l,r);
		return x<=tree[id<<1]?find_first(x,id<<1,l,mid)
		                          :find_first(x-tree[id<<1],id<<1|1,mid+1,r);
	}

	int find_last(info x,int id,int l,int r){
		if(l==r) return l;
		int mid=l+(r-l)/2;
		pushdown(id,l,r);
		return x<=tree[id<<1|1]?find_last(x,id<<1|1,mid+1,r)
		                              :find_last(x-tree[id<<1|1],id<<1,l,mid);
	}

	template<class F>
	ll search(int q,bool reverse_scan,F &f,info &s,int id,int l,int r){
		if(reverse_scan?l>q:r<q) return reverse_scan?(ll)first-1:(ll)last+1;
		if(reverse_scan?r<=q:q<=l){
			info t=reverse_scan?tree[id]+s:s+tree[id];
			if(f(t)){
				s=t;
				return reverse_scan?(ll)first-1:(ll)last+1;
			}
			if(l==r) return l;
		}
		int mid=l+(r-l)/2;
		pushdown(id,l,r);
		ll p=reverse_scan?search(q,reverse_scan,f,s,id<<1|1,mid+1,r)
		                    :search(q,reverse_scan,f,s,id<<1,l,mid);
		if(p!=(reverse_scan?(ll)first-1:(ll)last+1)) return p;
		return reverse_scan?search(q,reverse_scan,f,s,id<<1,l,mid)
		                    :search(q,reverse_scan,f,s,id<<1|1,mid+1,r);
	}

public:
	void set(){
		first=1;
		last=0;
		tree.clear();
		pending.clear();
	}

	// 用 f(i) 初始化 [l,r]，省略 f 时叶子取 info()，耗时 O(n)。
	template<class F>
	void set(int l,int r,F f){
		ll n=(ll)r-l+1;
		assert(0<=n&&n<=INT_MAX/4);
		int m=n?2<<__lg(2*n-1):0;
		first=l;
		last=r;
		tree.assign(m,info());
		// 只在非叶节点存储懒标记。
		pending.assign(m/2,lazt());
		if(n) build(1,first,last,f);
	}

	void set(int l,int r){
		set(l,r,[](int){return info();});
	}

	template<class F>
	void setN(int n,F f){
		set(1,n,move(f));
	}

	void setN(int n){set(1,n);}

	// 单点赋值，x 为叶子的完整信息。
	void upd(int p,const info &x){
		apply(p,[&](info &v){v=x;});
	}

	// 单点加，仅此接口要求 info 支持 +=。
	void add(int p,const info &x){
		apply(p,[&](info &v){v+=x;});
	}

	// 对一个叶子执行 f(info&)，再更新祖先，耗时 O(log n)。
	template<class F>
	void apply(int p,F f){
		assert(first<=p&&p<=last);
		modify(p,f,1,first,last);
	}

	// 对 [l,r] 施加标记 x，先执行旧标记再执行 x，耗时 O(log n)。
	void add(int l,int r,const lazt &x){
		assert(first<=l&&(ll)l<=1ll+r&&r<=last);
		if(l<=r) modify(l,r,x,1,first,last);
	}

	// 从左到右合并 [l,r] 内的信息，耗时 O(log n)。
	info ask(int l,int r){
		assert(first<=l&&(ll)l<=1ll+r&&r<=last);
		return l<=r?query(l,r,1,first,last):info();
	}

	info ask(int x){return ask(x,x);}

	info ask() const{return tree.empty()?info():tree[1];}

	// 查找最早达到 x 的前缀或最晚达到 x 的后缀，要求支持单调的 <= 比较和减法。
	// x 必须可以达到，且严格大于空区间的聚合值。
	int find_first(info x){
		assert(!tree.empty()&&x<=tree[1]);
		return find_first(x,1,first,last);
	}

	int find_last(info x){
		assert(!tree.empty()&&x<=tree[1]);
		return find_last(x,1,first,last);
	}

	// 求区间信息满足 f 的最大 r，返回 {r,info}，空区间取 r=l-1。
	// O(log n)。空区间满足 f，区间延长时 f 只能由真变假。
	template<class F>
	pair<ll,info> max_right(ll l,F f){
		assert(first<=l&&l<=(ll)last+1);
		info s=info();
		bool ok=f(s);
		assert(ok);
		(void)ok;
		if(l==(ll)last+1) return {l-1,s};
		ll p=search((int)l,false,f,s,1,first,last);
		return {p-1,s};
	}

	// 求区间信息满足 f 的最小 l，返回 {l,info}，空区间取 l=r+1。
	// 谓词要求同上，合并顺序仍为从左到右。
	template<class F>
	pair<ll,info> min_left(ll r,F f){
		assert((ll)first-1<=r&&r<=last);
		info s=info();
		bool ok=f(s);
		assert(ok);
		(void)ok;
		if(r==(ll)first-1) return {r+1,s};
		ll p=search((int)r,true,f,s,1,first,last);
		return {p+1,s};
	}
};

// 兼容旧写法。segt<Info> 是单点修改，segt<Info,Tag> 是区间修改。
#ifndef OTOMACHI_SEGT_ALIAS
#define OTOMACHI_SEGT_ALIAS
template<class Info>
struct point_segt;
template<class Info=ll,class Tag=void>
using segt=conditional_t<is_void_v<Tag>,point_segt<Info>,lazy_segt<Info,Tag>>;
#endif

// 模板结束 data-structure/segment-tree/lazy.cpp
/////////////////////////
// 谓词必须单调，且对单位元返回真。

#endif
