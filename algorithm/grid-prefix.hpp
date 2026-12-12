#pragma once
#include "basic.hpp"

template<class T>
template<class S>
struct Grid<T>::Prefix{
	vector<vector<S>> p;

	S query_rect(int r1,int c1,int r2,int c2) const{
		assert(0<=r1&&r1<=r2&&r2<(int)p.size()&&0<=c1&&c1<=c2&&c2<(int)p[0].size());
		return p[r2][c2]-p[r1][c2]-p[r2][c1]+p[r1][c1];
	}
};

// 默认整型网格以 long long 累加。需要更宽时用 g.prefix_sum_2d<__int128>()。
template<class T>
template<class S>
auto Grid<T>::prefix_sum_2d() const -> Prefix<S>{
	Prefix<S> res{vector<vector<S>>(h+1,vector<S>(w+1))};
	for(int r=0;r<h;++r){
		S row{};
		for(int c=0;c<w;++c){
			row+=S(a[r][c]);
			res.p[r+1][c+1]=row+res.p[r][c+1];
		}
	}
	return res;
}

template<class T>
template<class S>
struct Grid<T>::Diff{
	int h,w;
	vector<vector<S>> d;

	void add_rect(int r1,int c1,int r2,int c2,S x){
		assert(0<=r1&&r1<=r2&&r2<=h&&0<=c1&&c1<=c2&&c2<=w);
		if(r1==r2||c1==c2) return;
		d[r1][c1]+=x;
		d[r2][c1]-=x;
		d[r1][c2]-=x;
		d[r2][c2]+=x;
	}

	// 恢复当前网格，可重复调用，随后还能继续加矩形。
	vector<vector<S>> values() const{
		vector<vector<S>> out(h,vector<S>(w));
		for(int r=0;r<h;++r){
			S row{};
			for(int c=0;c<w;++c){
				row+=d[r][c];
				out[r][c]=r?row+out[r-1][c]:row;
			}
		}
		return out;
	}
};

template<class T>
template<class S>
auto Grid<T>::diff_2d() const -> Diff<S>{
	Diff<S> res{h,w,vector<vector<S>>(h+1,vector<S>(w+1))};
	for(int r=0;r<h;++r)
		for(int c=0;c<w;++c) res.add_rect(r,c,r+1,c+1,S(a[r][c]));
	return res;
}
