#ifndef OTOMACHI_DATA_STRUCTURE_FHQ_TREAP_CPP
#define OTOMACHI_DATA_STRUCTURE_FHQ_TREAP_CPP

////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/data-structure/fhq-treap.cpp
//
////////////////////////////////////////////////////////////////
template<typename type=int>
struct FHQ{
	mt19937_64 rnd{ull(chrono::steady_clock::now().time_since_epoch().count())};

	void seed(ull value){rnd.seed(value);}

	int tot=0;
	vector<int> ls{0},rs{0},siz{0};
	vector<type> key{type()},tag{type()};
	vector<ll> val{0};

	inline void push(const int &id,const type &x){
		assert(1<=id&&id<=tot);
		key[id]+=x;
		tag[id]+=x;
	}

	inline void pushup(const int &id){siz[id]=siz[ls[id]]+siz[rs[id]]+1;}

	inline void pushdown(const int &id){
		if(!(tag[id]==type())){
			if(ls[id]) push(ls[id],tag[id]);
			if(rs[id]) push(rs[id],tag[id]);
			tag[id]=type();
		}
	}

	void set(){setN(0);}

	void setN(int _n){
		assert(0<=_n&&_n<INT_MAX);
		tot=_n;
		ls.assign(tot+1,0);
		rs.assign(tot+1,0);
		tag.assign(tot+1,type());
		key.assign(tot+1,type());
		siz.assign(tot+1,1);
		siz[0]=0;
		val.resize(tot+1);
		for(int i=1;i<=tot;i++) val[i]=rnd();
	}

	inline int newnode(type x){
		assert(tot<INT_MAX-1);
		++tot;
		ls.push_back(0);
		rs.push_back(0);
		tag.push_back(type());
		siz.push_back(1);
		key.push_back(move_if_noexcept(x));
		val.push_back(rnd());
		return tot;
	}

	int leftmost(int x){
		while(ls[x]) pushdown(x),x=ls[x];
		return x;
	}

	int rightmost(int x){
		while(rs[x]) pushdown(x),x=rs[x];
		return x;
	}

	int merge(int p,int q){
		if(!p||!q) return p?p:q;
		if(val[p]>val[q]){
			pushdown(p);
			rs[p]=merge(rs[p],q);
			pushup(p);
			return p;
		} else{
			pushdown(q);
			ls[q]=merge(p,ls[q]);
			pushup(q);
			return q;
		}
	}

	void split_by_key(int rt,type k,int &p,int &q){split_key(rt,k,p,q);}

private:
	template<bool IncludeEqual=true>
	void split_key(int rt,const type &k,int &p,int &q){
		if(!rt){
			p=q=0;
			return;
		}
		pushdown(rt);
		if(IncludeEqual?k<key[rt]:!(key[rt]<k)){
			q=rt;
			split_key<IncludeEqual>(ls[rt],k,p,ls[rt]);
		} else{
			p=rt;
			split_key<IncludeEqual>(rs[rt],k,rs[rt],q);
		}
		pushup(rt);
	}

	// 整棵树与一个新键合并时，只沿搜索路径更新。新键第一次胜出时再分裂。
	int insert_one(int rt,int x){
		if(!rt) return x;
		if(val[rt]<=val[x]){
			pushdown(x);
			split_key(rt,key[x],ls[x],rs[x]);
			pushup(x);
			return x;
		}
		pushdown(rt);
		int &child=key[x]<key[rt]?ls[rt]:rs[rt];
		child=insert_one(child,x);
		pushup(rt);
		return rt;
	}

public:
	void split_by_size(int rt,int k,int &p,int &q){
		assert(0<=k&&k<=siz[rt]);
		if(k==0){
			p=0;
			q=rt;
			return;
		}
		if(k==siz[rt]){
			p=rt;
			q=0;
			return;
		}
		pushdown(rt);
		if(k<=siz[ls[rt]]){
			q=rt;
			split_by_size(ls[rt],k,p,ls[rt]);
		} else{
			p=rt;
			split_by_size(rs[rt],k-1-siz[ls[rt]],rs[rt],q);
		}
		pushup(rt);
	}

	int merge_it(int p,int q){
		// 允许键域交叠。优先级较大的根保留，另一棵树按该根的键值分裂。
		if(!p||!q) return p?p:q;
		if(siz[q]==1) return insert_one(p,q);
		// 相同键按 p 在 q 前的次序处理，避免大量重复键都被分到同一侧。
		int l,r;
		if(val[p]>val[q]){
			pushdown(p);
			split_key<false>(q,key[p],l,r);
			ls[p]=merge_it(ls[p],l);
			rs[p]=merge_it(rs[p],r);
			pushup(p);
			return p;
		} else{
			pushdown(q);
			split_key(p,key[q],l,r);
			ls[q]=merge_it(l,ls[q]);
			rs[q]=merge_it(r,rs[q]);
			pushup(q);
			return q;
		}
	}

	void alldown(int id){
		vector<int> stack;
		if(id) stack.push_back(id);
		while(!stack.empty()){
			int u=stack.back();
			stack.pop_back();
			pushdown(u);
			if(ls[u]) stack.push_back(ls[u]);
			if(rs[u]) stack.push_back(rs[u]);
		}
	}
};

// 模板结束 data-structure/fhq-treap.cpp
/////////////////////////

#endif
