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
