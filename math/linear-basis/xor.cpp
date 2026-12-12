#ifndef OTOMACHI_MATH_LINEAR_BASIS_XOR_CPP
#define OTOMACHI_MATH_LINEAR_BASIS_XOR_CPP

////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/math/linear-basis/xor.cpp
//
////////////////////////////////////////////////////////////////
struct Xor_Basis{
	int m=64,rank=0;
	vector<ull> a=vector<ull>(64);

	// 设置位宽 0..64 并清空，默认 64 位。set() 保留位宽。
	void setM(int _m){
		assert(0<=_m&&_m<=64);
		m=_m;
		rank=0;
		a.assign(m,0);
	}

	void set(){
		rank=0;
		fill(a.begin(),a.end(),0);
	}

	bool insert(ull x){
		assert(m==64||!(x>>m));
		if(rank==m) return false;
		while(x){
			int i=63-__builtin_clzll(x);
			if(a[i])
				x^=a[i];
			else{
				a[i]=x;
				rank++;
				return true;
			}
		}
		return false;
	}

	bool contains(ull x) const{
		if(rank==m) return m==64||!(x>>m);
		while(x){
			int i=63-__builtin_clzll(x);
			if(i>=m||!a[i]) return false;
			x^=a[i];
		}
		return true;
	}

	// 最大化 x 与线性空间中元素的异或值。x 中高于 m 位的部分保持不变。
	ull ask(ull x=0) const{
		if(rank==m) return m==64?ULLONG_MAX:x|((1ULL<<m)-1);
		for(int i=m-1;i>=0;i--) x=max(x,x^a[i]);
		return x;
	}

	// 合并后返回新增的秩，要求位宽相同。
	int merge(const Xor_Basis &other){
		assert(m==other.m);
		int old=rank;
		for(ull x:other.a)
			if(rank==m)
				break;
			else if(x)
				insert(x);
		return rank-old;
	}

	// 第 k 小的不同异或结果，包含空集 0，k 从 0 开始。例：插入 2 和 3 后 kth(1)==1。
	optional<ull> kth(ull k) const{
		if(rank<64&&(k>>rank)) return nullopt;
		if(rank==m) return k;
		int remaining=rank;
		ull result=0;
		for(int i=m-1;i>=0;--i)
			if(a[i]){
				// 不必预先消成最简基。主元位为 0/1 的剩余结果各占一半。
				--remaining;
				if(((result>>i)^(k>>remaining))&1) result^=a[i];
			}
		return result;
	}
};

// 插入的数不能超过 m 位。

#endif
