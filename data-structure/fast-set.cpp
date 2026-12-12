#ifndef OTOMACHI_DATA_STRUCTURE_FAST_SET_CPP
#define OTOMACHI_DATA_STRUCTURE_FAST_SET_CPP

////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/data-structure/fast-set.cpp
//
////////////////////////////////////////////////////////////////
// setN(limit) 给出含两端的值域 [Base,limit]，无解时一律返回 -1。
template<int Base=0>
struct FastSetBase{
	static_assert(Base==0||Base==1);
	vector<vector<ull>> a;
	int V=0,B=0;

	void setN(int _V){
		assert(0<=_V&&_V<INT_MAX);
		V=_V+1;
		a.clear();
		for(int n=V;;){
			n=(n-1)/64+1;
			a.emplace_back(n,0);
			if(n==1) break;
		}
		B=(int)a.size()-1;
	}

	// O(limit) 逐层构造 [Base,limit]，省去逐点插入。
	template<class Pred>
	void setN(int limit,Pred &&present){
		setN(limit);
		for(int block=0;block<int(a[0].size());++block){
			ull word=0;
			int first=block*64,len=min(64,V-first);
			for(int j=block?0:Base;j<len;++j) word|=ull(bool(present(first+j)))<<j;
			a[0][block]=word;
		}
		for(int h=1;h<=B;++h)
			for(size_t i=0;i<a[h-1].size();++i)
				if(a[h-1][i]) a[h][i>>6]|=1ULL<<(i&63);
	}

	bool empty() const{return a.empty()||!a.back()[0];}

	inline bool operator[](int x) const{
		assert(Base<=x&&x<V);
		return a[0][x>>6]>>(x&63)&1;
	}

	vector<int> to_vector() const{
		vector<int> I;
		if(a.empty()) return I;
		for(int i=0;i<(int)a[0].size();i++)
			for(ull x=a[0][i];x;x&=x-1) I.push_back(i*64+first_bit(x));
		return I;
	}

	void insert(int x){
		assert(Base<=x&&x<V);
		for(int i=0;i<=B;i++){
			ull &word=a[i][x>>6],old=word;
			word|=1ull<<(x&63);
			if(old) break;
			x>>=6;
		}
	}

	void erase(int x){
		assert(Base<=x&&x<V);
		for(int i=0;i<=B;i++){
			ull &word=a[i][x>>6];
			if(!word) break;
			word&=~(1ull<<(x&63));
			if(word) break;
			x>>=6;
		}
	}

	int prev(int x) const{
		// 求不超过 x 的最大元素，无解返回 -1。
		if(x<0||a.empty()) return -1;
		chkmin(x,V-1);
		for(int h=0;h<=B;h++){
			if(x<0) break;
			ull f=a[h][x>>6]<<(63-(x&63));
			if(!f){
				x=(x>>6)-1;
				continue;
			}
			x-=63-last_bit(f);
			for(int g=h-1;g>=0;g--){
				x<<=6;
				x+=last_bit(a[g][x>>6]);
			}
			return x;
		}
		return -1;
	}

	int next(int x) const{
		// 求不小于 x 的最小元素，无解返回 -1。
		if(x>=V||a.empty()) return -1;
		chkmax(x,0);
		for(int h=0;h<=B;h++){
			if((x>>6)>=(int)a[h].size()) break;
			ull f=a[h][x>>6]>>(x&63);
			if(!f){
				x=(x>>6)+1;
				continue;
			}
			x+=first_bit(f);
			for(int g=h-1;g>=0;g--){
				x<<=6;
				x+=first_bit(a[g][x>>6]);
			}
			return x;
		}
		return -1;
	}

	inline int front() const{return next(Base);}

	inline int back() const{return prev(V-1);}
};

using FastSet=FastSetBase<0>;

// 模板结束 data-structure/fast-set.cpp
/////////////////////////
// 用到底稿 basic/template.cpp 中的 chkmin、chkmax、first_bit 和 last_bit。

#endif
