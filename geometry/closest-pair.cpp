#pragma once
#include "basic.hpp"

// 平面最近点对。O(n log n) 时间，O(n) 额外空间。
// 返回原数组中的两个下标，少于两个点时返回 {-1,-1}。平方距离应能用 Point<T>::calc 表示。
// vector<Point<int>> p{{0,0},{5,1},{4,1}}; auto [i,j]=closest_pair(p);
template<class T>
pair<int,int> closest_pair(const vector<Point<T>> &points){
	using Wide=typename Point<T>::calc;
	const int n=int(points.size());
	if(n<2) return {-1,-1};
	vector<int> order(n),buffer(n);
	iota(order.begin(),order.end(),0);
	auto by_x=[&](int i,int j){
		return points[i]<points[j];
	};
	if(!is_sorted(order.begin(),order.end(),by_x)) sort(order.begin(),order.end(),by_x);
	auto square=[](Wide x){
		return x*x;
	};
	auto distance2=[&](int i,int j){
		return square(Wide(points[i].x)-points[j].x)+square(Wide(points[i].y)-points[j].y);
	};
	pair<int,int> answer{order[0],order[1]};
	Wide best=distance2(order[0],order[1]);
	auto by_y=[&](int i,int j){
		return points[i].y<points[j].y;
	};
	// 进入时按 x 有序，返回时按 y 有序。归并缓冲区随后复用为中间条带。
	auto solve=[&](auto &&self,int l,int r) -> void{
		if(r-l<=1||best==0) return;
		// 小块直接枚举，按横坐标剪枝，同时省掉底部几层的归并。
		if(r-l<=16){
			for(int a=l;a<r;++a){
				int i=order[a];
				for(int b=a+1;b<r;++b){
					int j=order[b];
					Wide dx2=square(Wide(points[j].x)-points[i].x);
					if(dx2>=best) break;
					Wide d=dx2+square(Wide(points[j].y)-points[i].y);
					if(d<best){
						best=d;
						answer={i,j};
					}
				}
			}
			sort(order.begin()+l,order.begin()+r,by_y);
			return;
		}
		int mid=l+(r-l)/2;
		Wide cut=points[order[mid]].x;
		self(self,l,mid);
		self(self,mid,r);
		if(best==0) return;
		merge(order.begin()+l,order.begin()+mid,order.begin()+mid,order.begin()+r,buffer.begin()+l,by_y);
		copy(buffer.begin()+l,buffer.begin()+r,order.begin()+l);
		int count=0;
		for(int k=l;k<r;++k){
			int i=order[k];
			if(square(Wide(points[i].x)-cut)>=best) continue;
			for(int t=count-1;t>=0;--t){
				int j=buffer[t];
				Wide dy2=square(Wide(points[i].y)-points[j].y);
				if(dy2>=best) break;
				Wide d=dy2+square(Wide(points[i].x)-points[j].x);
				if(d<best){
					best=d;
					answer={i,j};
				}
			}
			buffer[count++]=i;
		}
	};
	solve(solve,0,n);
	return answer;
}

template<class T>
pair<int,int> PointSet<T>::closest_pair() const{
	return ::closest_pair(p);
}
