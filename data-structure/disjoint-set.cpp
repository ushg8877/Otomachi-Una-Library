#pragma once
#include "basic.hpp"

// 返回所有连通块，块内顶点升序排列，耗时 O(n α(n))。
inline vector<vector<int>> DSU::groups(){
	vector<int> id(n+1,-1);
	vector<vector<int>> ans;
	ans.reserve(parts);
	for(int i=1;i<=n;i++)
		if(fa[i]==i){
			id[i]=ans.size();
			ans.push_back({});
			ans.back().reserve(siz[i]);
		}
	for(int i=1;i<=n;i++) ans[id[find(i)]].push_back(i);
	return ans;
}
