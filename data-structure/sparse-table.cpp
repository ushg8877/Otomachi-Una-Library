#ifndef OTOMACHI_DATA_STRUCTURE_SPARSE_TABLE_CPP
#define OTOMACHI_DATA_STRUCTURE_SPARSE_TABLE_CPP

////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/data-structure/sparse-table.cpp
//
////////////////////////////////////////////////////////////////
// 构造时传入比较器，cmp(x,y) 为真表示 y 更优。
template<typename T=int,typename F=less<T>>
struct ST_table{
	F cmp;

	ST_table(F f=F()):cmp(move(f)){}

	int n=0;
	vector<vector<T>> a;

	void setN(int _n){
		assert(1<=_n&&_n<INT_MAX);
		n=_n;
		a.resize(__lg(n)+1);
		for(int k=0;k<(int)a.size();k++) a[k].assign(n-(1<<k)+2,T());
	}

	T chk(const T &x,const T &y) const{return cmp(x,y)?y:x;}

	// 读入下标从 0 开始的数组，原有 ask(l,r) 接口仍从 1 开始。
	void build(const vector<T> &values){
		assert(!values.empty()&&values.size()<INT_MAX);
		setN(int(values.size()));
		copy(values.begin(),values.end(),a[0].begin()+1);
		build();
	}

	T query(int l,int r) const{return ask(l+1,r+1);}

	// 由 a[0][1..n] 建表，时间和空间均为 O(n log n)。
	void build(){
		assert(n>0);
		for(int i=1;i<(int)a.size();i++){
			const auto &previous=a[i-1];
			auto &row=a[i];
			int half=1<<(i-1);
			for(int j=1;j<=n-2*half+1;j++) row[j]=chk(previous[j],previous[j+half]);
		}
	}

	// 查询非空闭区间 [l,r]，耗时 O(1)。
	T ask(int l,int r) const{
		assert(1<=l&&l<=r&&r<=n);
		int k=__lg(r-l+1);
		return chk(a[k][l],a[k][r-(1<<k)+1]);
	}
};

// 模板结束 data-structure/sparse-table.cpp
/////////////////////////

#endif
