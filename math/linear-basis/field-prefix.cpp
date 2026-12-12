#ifndef OTOMACHI_MATH_LINEAR_BASIS_FIELD_PREFIX_CPP
#define OTOMACHI_MATH_LINEAR_BASIS_FIELD_PREFIX_CPP

////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/math/linear-basis/field-prefix.cpp
//
////////////////////////////////////////////////////////////////
template<typename T,int Base=1>
struct Prefix_Linear_Basis{
	static_assert(Base==0||Base==1);
	static_assert(!is_integral_v<T>&&!is_floating_point_v<T>,"use an exact field type");
	int n=0,rank=0,last=Base-1;
	vector<vector<T>> a;
	vector<int> pos;

	void setN(int _n){
		assert(_n>=0);
		n=_n;
		rank=0;
		last=Base-1;
		a.assign(n,{});
		pos.assign(n,Base-1);
	}

	// 每个主元都归一化，查询时只保留下标 >=l 的行。
	static void normalize(vector<T> &row,int pivot){
		if(!pivot){
			row[0]=T(1);
			return;
		}
		T scale=T(1)/row[pivot];
		for(int j=0;j<pivot;++j) row[j]*=scale;
		row[pivot]=T(1);
	}

	// 插入编号从 Base 起且严格递增。秩增加时返回 Base-1，
	// 否则返回被移除的编号，可能是本次插入的编号。
	int insert(vector<T> x,int id){
		assert(x.size()==(size_t)n&&id>last);
		last=id;
		for(int i=n-1;i>=0;i--)
			if(x[i]){
				if(a[i].empty()){
					normalize(x,i);
					x.resize(i+1);
					a[i]=move(x);
					pos[i]=id;
					rank++;
					return Base-1;
				}
				if(pos[i]<id){
					x.resize(i+1);
					swap(a[i],x);
					swap(pos[i],id);
					normalize(a[i],i);
				}
				T v=x[i];
				for(int j=0;j<i;j++) x[j]-=v*a[i][j];
				x[i]=T(0);
			}
		return id;
	}

	int get_rank(int l=Base) const{
		assert(l>=Base);
		if(l>last) return 0;
		if(l==Base) return rank;
		int ans=0;
		for(int p:pos) ans+=p>=l;
		return ans;
	}

	bool contains(vector<T> x,int l=Base) const{
		assert(x.size()==(size_t)n&&l>=Base);
		if(l==Base&&rank==n) return true;
		for(int i=n-1;i>=0;i--)
			if(x[i]){
				if(pos[i]<l) return false;
				T v=x[i];
				for(int j=0;j<i;j++) x[j]-=v*a[i][j];
				x[i]=T(0);
			}
		return true;
	}
};

// T 必须是精确域类型，输入向量紧凑存放。

#endif
