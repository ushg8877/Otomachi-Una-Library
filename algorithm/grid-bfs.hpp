#pragma once
#include "basic.hpp"

// 四邻 BFS，距离按步数计，墙与不可达位置均为 -1。多源中被墙占据的起点跳过。
template<class T>
auto Grid<T>::multi_bfs(const vector<Cell> &sources,T wall) const -> vector<vector<int>>{
	return bfs_if(sources,[&](int r,int c){return a[r][c]!=wall;});
}

// 可传任意可通行谓词，dirs=8 时允许对角步。每个格子至多入队一次。
template<class T>
template<class Passable>
auto Grid<T>::bfs_if(const vector<Cell> &sources,Passable &&passable,int dirs) const -> vector<vector<int>>{
	vector<vector<int>> d(h,vector<int>(w,-1));
	queue<Cell> q;
	for(auto [r,c]:sources){
		assert(in(r,c));
		if(d[r][c]<0&&passable(r,c)){
			d[r][c]=0;
			q.emplace(r,c);
		}
	}
	while(!q.empty()){
		auto [r,c]=q.front();
		q.pop();
		int next_dist=d[r][c]+1;
		each_neighbor(r,c,dirs,[&](int i,int j){
			if(d[i][j]<0&&passable(i,j)){
				d[i][j]=next_dist;
				q.emplace(i,j);
			}
		});
	}
	return d;
}

// 值为 0/1 的边权由 cost(from,to) 给出，负数表示禁行。不可达为 -1。
template<class T>
template<class Cost>
auto Grid<T>::bfs01(Cell start,Cost &&cost,int dirs) const -> vector<vector<int>>{
	assert(in(start.first,start.second));
	vector<vector<int>> d(h,vector<int>(w,-1));
	deque<pair<int,Cell>> q;
	d[start.first][start.second]=0;
	q.emplace_back(0,start);
	while(!q.empty()){
		auto [distance,u]=q.front();
		q.pop_front();
		if(distance!=d[u.first][u.second]) continue;
		each_neighbor(u.first,u.second,dirs,[&](int i,int j){
			Cell v{i,j};
			int w=cost(u,v);
			if(w<0) return;
			assert(w<=1);
			int nd=distance+w;
			if(d[i][j]>=0&&nd>=d[i][j]) return;
			d[i][j]=nd;
			if(w)
				q.emplace_back(nd,v);
			else
				q.emplace_front(nd,v);
		});
	}
	return d;
}

template<class T>
auto Grid<T>::grid_bfs(Cell start,T wall) const -> vector<vector<int>>{
	return multi_bfs({start},wall);
}
