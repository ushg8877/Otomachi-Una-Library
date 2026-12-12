#ifndef OTOMACHI_MATH_XOR_EQUATIONS_CPP
#define OTOMACHI_MATH_XOR_EQUATIONS_CPP

////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/math/xor-equations.cpp
//
////////////////////////////////////////////////////////////////
template<size_t N,int Base=0>
struct Xor_Gauss{
	static_assert(Base==0||Base==1);
	static_assert(N<INT_MAX);
	int n=N,rank=0;
	bool ok=true;
	vector<bitset<N>> a=vector<bitset<N>>(N);
	vector<ll> b=vector<ll>(N),x;

	// 清空方程，保留 n。setN(n) 同时修改变量数。
	void set(){
		rank=0;
		ok=true;
		x.clear();
		for(auto &v:a) v.reset();
		fill(b.begin(),b.end(),0);
	}

	void setN(int _n){
		assert(0<=_n&&(size_t)_n<=N);
		n=_n;
		rank=0;
		ok=true;
		a.assign(n,{});
		b.assign(n,0);
		x.clear();
	}

	// v 选中的变量异或和等于 w。变量和等式右端均为 ll。
	// 返回整个方程组是否相容。记 W=ceil(N/64)。
	// 每次插入含消元耗时 O((n+1)*(W+1))。
	bool add(bitset<N> v,ll w){
		assert((size_t)n==N||(n?v._Find_next(n-1)==N:v.none()));
		x.clear();
		if(!ok) return false;
		for(size_t i=v._Find_first();i<(size_t)n;i=v._Find_next(i)){
			if(a[i][i])
				v^=a[i],w^=b[i];
			else{
				a[i]=v;
				b[i]=w;
				++rank;
				return true;
			}
		}
		return ok=(w==0);
	}

	// add_indices 的变量从 Base 编号，原始位号和解向量仍从 0 开始。
	// 变量下标可重复，重复两次会相消。例：g.add_indices({0,2},5)。
	template<class Range>
	bool add_indices(const Range &variables,ll w){
		bitset<N> row;
		for(int i:variables){
			assert(Base<=i&&i-Base<n);
			row.flip(i-Base);
		}
		return add(row,w);
	}

	bool add_indices(initializer_list<int> variables,ll w){return add_indices<initializer_list<int>>(variables,w);}

	// 无解、多解、唯一解分别返回 -1、0、1。有解时 x[0..n-1] 存放一组解。
	// 自由变量取零。时间 O(n*(n+W+1))，其中 W=ceil(N/64)。
	int solve(){
		x.clear();
		if(!ok) return -1;
		x.assign(n,0);
		for(int i=n-1;i>=0;i--)
			if(a[i][i]){
				ll value=b[i];
				for(size_t j=a[i]._Find_next(i);j<(size_t)n;j=a[i]._Find_next(j)) value^=x[j];
				x[i]=value;
			}
		return rank==n?1:0;
	}
};

// 需要 GNU libstdc++ 的 bitset 扩展。

#endif
