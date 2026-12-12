#pragma once
#include "../basic.hpp"

// 欧拉迹和哈密顿路径。
// Hierholzer，返回经过的点序列（回路首尾相同），不计孤点。无解或零点图返回空。
// 有点无边时返回 {0}。is_semi_eulerian 表示存在欧拉迹，包含欧拉回路。
template<bool Directed>
auto Graph<Directed>::euler_path(bool circuit) const -> vector<int>{
	if(!n) return {};
	int s=0,start=-1,finish=-1,odd=0;
	for(int u=0;u<n;++u){
		if(out_deg(u)) s=u;
		if constexpr(Directed){
			int d=out_deg(u)-in_deg(u);
			if(!d) continue;
			if(d==1&&start==-1)
				start=u;
			else if(d==-1&&finish==-1)
				finish=u;
			else
				return {};
		} else if(deg(u)&1){
			start=u;
			++odd;
		}
	}
	if constexpr(Directed){
		if((start==-1)!=(finish==-1)||(circuit&&start!=-1)) return {};
	} else if(odd&&(circuit||odd!=2))
		return {};
	if(start!=-1) s=start;
	vector<int> pos(n),st{s},path;
	st.reserve(edges.size()+1);
	path.reserve(edges.size()+1);
	vector<char> used(Directed?0:edges.size());
	while(!st.empty()){
		int u=st.back(), &i=pos[u];
		if constexpr(!Directed)
			while(i<(int)adj[u].size()&&used[adj[u][i].id]) ++i;
		if(i==(int)adj[u].size()){
			path.push_back(u);
			st.pop_back();
		} else{
			auto a=adj[u][i++];
			if constexpr(!Directed) used[a.id]=true;
			st.push_back(a.to);
		}
	}
	if(path.size()!=edges.size()+1) return {};
	std::reverse(path.begin(),path.end());
	return path;
}

template<bool Directed>
auto Graph<Directed>::euler_circuit() const -> vector<int>{
	return euler_path(true);
}

template<bool Directed>
auto Graph<Directed>::is_eulerian() const -> bool{
	return !euler_circuit().empty();
}

template<bool Directed>
auto Graph<Directed>::is_semi_eulerian() const -> bool{
	return !euler_path().empty();
}

// 哈密顿路径。circuit=true 求从 0 出发的回路（末项再列 0）；无解为空。
// 状压记录每个子集可行的终点，O(n*2^n) 时间、O(2^n) 空间，限定 n<=24。
template<bool Directed>
auto Graph<Directed>::hamilton_path(bool circuit) const -> vector<int>{
	if(n==0) return {};
	if(n>24) throw length_error("hamilton_path requires n <= 24");
	vector<unsigned> pred(n);
	int cross=0;
	for(int u=0;u<n;++u)
		for(auto a:adj[u]) pred[a.to]|=1u<<u;
	if(circuit&&!Directed&&n==2){
		for(auto e:edges)
			if(e.u!=e.v) ++cross;
		if(cross<2) return {};
	}
	unsigned full=(1u<<n)-1;
	vector<unsigned> ends(full+1);
	for(unsigned mask=1;mask<=full;++mask){
		if(circuit&&!(mask&1)) continue;
		for(unsigned rem=mask;rem;rem&=rem-1){
			int u=__builtin_ctz(rem);
			unsigned bit=1u<<u,sub=mask^bit;
			if(!sub||(ends[sub]&pred[u])) ends[mask]|=bit;
		}
	}
	unsigned candidates=ends[full]&(circuit?pred[0]:full);
	if(!candidates) return {};
	int u=__builtin_ctz(candidates);
	vector<int> result;
	for(unsigned mask=full;mask;){
		result.push_back(u);
		mask^=1u<<u;
		if(mask) u=__builtin_ctz(ends[mask]&pred[u]);
	}
	std::reverse(result.begin(),result.end());
	if(circuit) result.push_back(0);
	return result;
}
