// 已内嵌 data-structure/linear-rmq.cpp

#ifndef OTOMACHI_DATA_STRUCTURE_LINEAR_RMQ_CPP
#define OTOMACHI_DATA_STRUCTURE_LINEAR_RMQ_CPP

////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/data-structure/linear-rmq.cpp
//
////////////////////////////////////////////////////////////////
template<typename T,bool MAX=false,int Base=0>
struct Linear_RMQ{
	static_assert(Base==0||Base==1);

private:
	// 单个 unsigned 存 32 个候选，下标不超过 31 位，块间 ST 表的总项数小于 n+32。
	static constexpr int block_size=32,block_shift=5;
	int n=0;
	vector<T> a;
	vector<unsigned> candidates;
	vector<vector<int>> st;

	bool better(int x,int y) const{
		if constexpr(MAX)
			return a[y]<a[x];
		else
			return a[x]<a[y];
	}

	int best_index(int x,int y) const{return better(y,x)?y:x;}

	int within_block(int l,int r) const{
		// 每个右端点存单调栈下标的位图。屏蔽 l 之前的候选后，最低位即最左最优位置。
		unsigned s=candidates[r]&(~0u<<(l&(block_size-1)));
		return (r&-block_size)+__builtin_ctz(s);
	}

public:
	void set(){
		n=0;
		a.clear();
		candidates.clear();
		st.clear();
	}

	// 预处理时间和空间均为 O(n)，MAX=true 时求最大值，否则求最小值。
	void build(vector<T> v){
		assert(v.size()<(size_t)INT_MAX);
		a=move(v);
		n=a.size();
		candidates.resize(n);
		st.clear();
		if(!n) return;
		int m=((n-1)>>block_shift)+1;
		st.resize(32-__builtin_clz((unsigned)m));
		st[0].resize(m);
		for(int b=0;b<m;b++){
			int l=b<<block_shift,len=min(block_size,n-l);
			unsigned s=0;
			for(int i=0;i<len;i++){
				while(s){
					int j=31-__builtin_clz(s);
					if(!better(l+i,l+j)) break;
					s^=1u<<j;
				}
				s|=1u<<i;
				candidates[l+i]=s;
			}
			st[0][b]=l+__builtin_ctz(s);
		}
		for(int k=1;k<(int)st.size();k++){
			st[k].resize(m-(1<<k)+1);
			for(int i=0;i<(int)st[k].size();i++)
				st[k][i]=best_index(st[k-1][i],st[k-1][i+(1<<(k-1))]);
		}
	}

	// build 紧凑传入 n 项，位置从 Base 开始。O(1) 返回闭区间 [l,r] 中最靠左的最优位置。
	int pos(int l,int r) const{
		l-=Base;
		r-=Base;
		assert(0<=l&&l<=r&&r<n);
		int x=l>>block_shift,y=r>>block_shift;
		if(x==y) return Base+within_block(l,r);
		int ans=within_block(l,((x+1)<<block_shift)-1);
		if(x+1<y){
			int k=31-__builtin_clz((unsigned)(y-x-1));
			ans=best_index(ans,best_index(st[k][x+1],st[k][y-(1<<k)]));
		}
		return Base+best_index(ans,(y<<block_shift)+__builtin_ctz(candidates[r]));
	}

	decltype(auto) get(int l,int r) const{return a[pos(l,r)-Base];}

	T ask(int l,int r) const{return get(l,r);}
};

// 模板结束 data-structure/linear-rmq.cpp
/////////////////////////

#endif

#ifndef OTOMACHI_TREE_DIVIDE_COMBINE_TREE_CPP
#define OTOMACHI_TREE_DIVIDE_COMBINE_TREE_CPP

////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/tree/divide-combine-tree.cpp
//
////////////////////////////////////////////////////////////////
struct xihe_tree{
	enum Type{LEAF,INC,DEC,PRIME};

	struct result{
		int n=0,rt=0,cnt=0;
		vector<vector<int>> son;
		vector<Type> typ;
		vector<int> L,R,mn,mx,id;
	};

	int n=0,base=1;
	vector<int> a;

	void set(){
		n=0;
		a.clear();
	}

	void setN(int _n,int first=1){
		assert(first==0||first==1);
		base=first;
		assert(0<=_n&&_n<=INT_MAX/4);
		n=_n;
		a.assign(n+base,0);
	}

private:
	struct segt{
		int n,base;
		vector<int> val,laz;

		segt(int _n,int first):n(_n),base(first),val(4*n),laz(4*n){}

		void push(int id,int x){
			val[id]+=x;
			laz[id]+=x;
		}

		void pushdown(int id){
			if(laz[id]){
				push(id<<1,laz[id]);
				push(id<<1|1,laz[id]);
				laz[id]=0;
			}
		}

		void add(int ql,int qr,int x,int id,int l,int r){
			if(ql<=l&&r<=qr){
				push(id,x);
				return;
			}
			int mid=(l+r)>>1;
			pushdown(id);
			if(ql<=mid) add(ql,qr,x,id<<1,l,mid);
			if(mid<qr) add(ql,qr,x,id<<1|1,mid+1,r);
			val[id]=min(val[id<<1],val[id<<1|1]);
		}

		void add(int l,int r,int x){add(l,r,x,1,base,n+base-1);}

		int first(){
			int id=1,l=base,r=n+base-1;
			assert(val[1]<=0);
			while(l<r){
				int mid=(l+r)>>1;
				pushdown(id);
				if(val[id<<1]<=0){
					id<<=1;
					r=mid;
				} else{
					id=id<<1|1;
					l=mid+1;
				}
			}
			return l;
		}
	};

public:
	// a[base..base+n-1] 是同一范围内的排列，节点编号也从 base 开始。
	// 返回根 rt、按位置排列的孩子 son、节点类型 typ、区间 L/R、值域 mn/mx 和叶子编号 id。
	// 时间 O(n log n)，空间 O(n)。
	result build() const{
		assert(a.size()==(size_t)n+base||!n);
		result res;
		res.n=n;
		res.rt=base-1;
		auto &son=res.son;
		auto &typ=res.typ;
		auto &L=res.L;
		auto &R=res.R;
		auto &id=res.id;
		int cnt=base-1; // 当前最大节点编号
		son.resize(2*n+base);
		typ.resize(2*n+base,LEAF);
		L.resize(2*n+base);
		R.resize(2*n+base);
		id.resize(n+base);
		if(!n){
			res.mn.resize(base);
			res.mx.resize(base);
			return res;
		}
		vector<char> vis(n+base);
		for(int i=base;i<n+base;i++){
			assert(base<=a[i]&&a[i]<n+base&&!vis[a[i]]);
			vis[a[i]]=true;
		}
		vector<int> v(a.begin()+base,a.end());
		Linear_RMQ<int> mn;
		Linear_RMQ<int,true> mx;
		mn.build(v);
		mx.build(v);
		auto judge=[&](int l,int r){
			return mx.ask(l-base,r-base)-mn.ask(l-base,r-base)==r-l;
		};
		vector<int> M(2*n+base),st1(n+1),st2(n+1),st(n+1);
		st1[0]=st2[0]=base-1;
		int tp1=0,tp2=0,tp=0;
		segt T(n,base);
		for(int i=base;i<n+base;i++){
			while(tp1&&a[i]<=a[st1[tp1]]) T.add(st1[tp1-1]+1,st1[tp1],a[st1[tp1]]),tp1--;
			while(tp2&&a[i]>=a[st2[tp2]]) T.add(st2[tp2-1]+1,st2[tp2],-a[st2[tp2]]),tp2--;
			int p=st1[tp1],q=st2[tp2];
			if(p<q) T.add(p+1,q,-a[i]);
			if(q<p) T.add(q+1,p,a[i]);
			st1[++tp1]=st2[++tp2]=i;
			id[i]=++cnt;
			L[cnt]=R[cnt]=M[cnt]=i;
			typ[cnt]=LEAF;
			int le=T.first(),now=cnt;
			while(tp&&L[st[tp]]>=le){
				if((typ[st[tp]]==INC||typ[st[tp]]==DEC)&&judge(M[st[tp]],i)){
					// 当儿子
					R[st[tp]]=i;
					M[st[tp]]=L[now];
					son[st[tp]].push_back(now);
					now=st[tp--];
				} else if(judge(L[st[tp]],i)){
					// 新合点
					++cnt;
					if(a[L[st[tp]]]<a[i])
						typ[cnt]=INC;
					else
						typ[cnt]=DEC;
					L[cnt]=L[st[tp]];
					R[cnt]=i;
					M[cnt]=L[now];
					son[cnt]={st[tp],now};
					now=cnt;
					tp--;
				} else{
					// 新析点
					++cnt;
					typ[cnt]=PRIME;
					son[cnt].reserve(4);
					son[cnt].push_back(now);
					do son[cnt].push_back(st[tp--]);
					while(tp&&!judge(L[st[tp]],i));
					L[cnt]=(tp?L[st[tp]]:L[now]);
					R[cnt]=i;
					if(tp) son[cnt].push_back(st[tp--]);
					reverse(son[cnt].begin(),son[cnt].end());
					now=cnt;
				}
			}
			st[++tp]=now;
			T.add(base,i,-1);
		}
		assert(tp==1);
		res.rt=st[1];
		res.cnt=cnt-base+1;
		son.resize(cnt+1);
		typ.resize(cnt+1);
		L.resize(cnt+1);
		R.resize(cnt+1);
		res.mn.resize(cnt+1);
		res.mx.resize(cnt+1);
		for(int i=base;i<=cnt;i++){
			res.mn[i]=mn.ask(L[i]-base,R[i]-base);
			res.mx[i]=mx.ask(L[i]-base,R[i]-base);
		}
		return res;
	}

	// 紧凑输入 v 不补空位。off 指输入值起点，first 指结果的下标、排列值和节点编号起点。
	// build(v,0) 保留旧版从 1 输出的行为，build(v,0,0) 从 0 输入和输出。
	result build(const vector<int> &v,int off=1,int first=1){
		assert(v.size()<=(size_t)INT_MAX/4);
		setN(v.size(),first);
		for(int i=0;i<n;++i){
			ll x=(ll)v[i]-off+base;
			assert(base<=x&&x<n+base);
			a[i+base]=int(x);
		}
		return build();
	}
};

// tree/divide-combine-tree.cpp 结束
/////////////////////////

#endif
