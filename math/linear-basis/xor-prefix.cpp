#ifndef OTOMACHI_MATH_LINEAR_BASIS_XOR_PREFIX_CPP
#define OTOMACHI_MATH_LINEAR_BASIS_XOR_PREFIX_CPP

////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/math/linear-basis/xor-prefix.cpp
//
////////////////////////////////////////////////////////////////
template<int Base=1>
struct PrefixXorBasis{
	static_assert(Base==0||Base==1);
	int m=64,rank=0,last=Base-1;
	vector<ull> a=vector<ull>(64);
	vector<int> pos=vector<int>(64,Base-1);

	// 设置位宽 0..64 并清空，默认 64 位。set() 保留位宽。
	void setM(int _m){
		assert(0<=_m&&_m<=64);
		m=_m;
		rank=0;
		last=Base-1;
		a.assign(m,0);
		pos.assign(m,Base-1);
	}

	void set(){
		rank=0;
		last=Base-1;
		fill(a.begin(),a.end(),0);
		fill(pos.begin(),pos.end(),Base-1);
	}

	// 插入编号从 Base 起且严格递增。秩增加时返回 Base-1，
	// 否则返回被移除的编号，可能是本次插入的编号。
	int insert(ull x,int id){
		assert(m==64||!(x>>m));
		assert(id>last);
		last=id;
		while(x){
			int i=63-__builtin_clzll(x);
			if(!a[i]){
				a[i]=x;
				pos[i]=id;
				rank++;
				return Base-1;
			}
			if(pos[i]<id){
				swap(a[i],x);
				swap(pos[i],id);
			}
			x^=a[i];
		}
		return id;
	}

	int get_rank(int l=Base) const{
		assert(l>=Base);
		if(l>last) return 0;
		if(l==Base) return rank;
		int ans=0;
		for(int i=0;i<m;i++) ans+=pos[i]>=l;
		return ans;
	}

	bool contains(ull x,int l=Base) const{
		assert(l>=Base);
		if(l==Base&&rank==m) return m==64||!(x>>m);
		while(x){
			int i=63-__builtin_clzll(x);
			if(i>=m||pos[i]<l) return false;
			x^=a[i];
		}
		return true;
	}

	ull ask(ull x=0,int l=Base) const{
		assert(l>=Base);
		if(l>last) return x;
		if(l==Base&&rank==m) return m==64?ULLONG_MAX:x|((1ULL<<m)-1);
		for(int i=m-1;i>=0;i--)
			if(pos[i]>=l) x=max(x,x^a[i]);
		return x;
	}

	// 所有异或结果按无符号数值去重升序，k 从 0 开始。O(m)，越界返回 nullopt。
	// 例：先依次插入 2 和 3，kth(1) 得到 1，kth(1,2) 得到 3。
	optional<ull> kth(ull k,int l=Base) const{
		int remaining=get_rank(l);
		if(remaining<64&&(k>>remaining)) return nullopt;
		if(remaining==m) return k;
		ull result=0;
		for(int i=m-1;i>=0;--i)
			if(pos[i]>=l){
				// 当前主元位恰好将剩余结果分成等大的两半。
				--remaining;
				if(((result>>i)^(k>>remaining))&1) result^=a[i];
			}
		return result;
	}
};

// 插入的数不能超过 m 位。旧接口的插入编号从 1 开始，改用 PrefixXorBasis<0> 时从 0 开始。
using Prefix_Xor_Basis=PrefixXorBasis<1>;

#endif
