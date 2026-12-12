////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/tree/cartesian-tree.cpp
//
////////////////////////////////////////////////////////////////
// 时间 O(n)，孩子下标从 0 开始，不存在记为 -1。相等时靠左的点在上方。
// 默认根为第一个最小值的位置，允许空数组。
// cartesian(a, greater<>{}) 建大根笛卡尔树，相等时仍优先靠左的点。
template<typename T,class Compare=less<>>
pair<vector<int>,vector<int>> cartesian(const vector<T> &a,Compare before={}){
	assert(a.size()<(size_t)INT_MAX);
	int n=a.size();
	vector<int> ls(n,-1),rs(n,-1),st;
	st.reserve(n);
	for(int i=0;i<n;i++){
		int last=-1;
		while(!st.empty()&&before(a[i],a[st.back()])){
			last=st.back();
			st.pop_back();
		}
		ls[i]=last;
		if(!st.empty()) rs[st.back()]=i;
		st.push_back(i);
	}
	return {move(ls),move(rs)};
}

// tree/cartesian-tree.cpp 结束
/////////////////////////
