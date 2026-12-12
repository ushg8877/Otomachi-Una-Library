// 已内嵌 data-structure/rollback-int.cpp

#ifndef OTOMACHI_DATA_STRUCTURE_ROLLBACK_INT_CPP
#define OTOMACHI_DATA_STRUCTURE_ROLLBACK_INT_CPP

////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/data-structure/rollback-int.cpp
//
////////////////////////////////////////////////////////////////
template<typename type=int>
struct Rollback{
	vector<pair<type *,type>> buf;

	void set(){buf.clear();}

	void save(type &x){buf.emplace_back(&x,x);}

	int version() const{
		assert(buf.size()<=INT_MAX);
		return int(buf.size());
	}

	void roll_back(int t){
		assert(0<=t&&t<=version());
		while(buf.size()>size_t(t)){
			auto &[address,old]=buf.back();
			*address=move(old);
			buf.pop_back();
		}
	}
};

// 回滚前，已保存的元素必须保持地址不变。
namespace rollback_int{
inline Rollback<int> rollback;

inline void set(){rollback.set();}

inline void save(int &x){rollback.save(x);}

inline int version(){return rollback.version();}

inline void roll_back(int t){rollback.roll_back(t);}
} // 命名空间 rollback_int

// 旧接口指向先引入的版本。清空时用 rollback.set()，避免与 std::set 重名。
#ifndef OTOMACHI_ROLLBACK_ALIAS
#define OTOMACHI_ROLLBACK_ALIAS
using rollback_int::roll_back;
using rollback_int::rollback;
using rollback_int::save;
using rollback_int::version;
#endif

// 模板结束 data-structure/rollback-int.cpp
/////////////////////////

#endif

#ifndef OTOMACHI_DATA_STRUCTURE_DISJOINT_SET_ROLLBACK_CPP
#define OTOMACHI_DATA_STRUCTURE_DISJOINT_SET_ROLLBACK_CPP

////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/data-structure/disjoint-set-rollback.cpp
//
////////////////////////////////////////////////////////////////
// 用 rollback_int::version() 记录版本，用 rollback_int::roll_back(t) 撤销合并。
struct unionfind{
	int n=0;
	int first=1;
	vector<int> fa,siz;

	inline void setN(int _n,int base=1){
		assert(base==0||base==1);
		first=base;
		// 调用 setN() 前须先回滚所有已保存的地址。
		assert(rollback_int::version()==0);
		assert(0<=_n&&_n<INT_MAX);
		n=_n;
		fa.resize(n+first);
		iota(fa.begin(),fa.end(),0);
		siz.assign(n+first,1);
		if(first) siz[0]=0;
	}

	int find(int x) const{
		assert(first<=x&&x<n+first);
		while(x!=fa[x]) x=fa[x];
		return x;
	}

	bool same(int u,int v) const{
		assert(first<=min(u,v)&&max(u,v)<n+first);
		return fa[u]==fa[v]||find(u)==find(v);
	}

	int size(int u) const{return siz[find(u)];}

	// 成功返回新代表元；已连通返回 first-1（从 0 编号时为 -1）。
	inline int merge(int x,int y){
		assert(first<=min(x,y)&&max(x,y)<n+first);
		if(fa[x]==fa[y]) return first-1;
		x=find(x),y=find(y);
		if(x==y) return first-1;
		if(siz[x]<siz[y]) swap(x,y);
		rollback_int::save(siz[x]);
		rollback_int::save(fa[y]);
		siz[x]+=siz[y];
		fa[y]=x;
		return x;
	}
};

// 模板结束 data-structure/disjoint-set-rollback.cpp
/////////////////////////

#endif
