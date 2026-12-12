#ifndef OTOMACHI_TREE_CARTESIAN_TREE_CPP
#define OTOMACHI_TREE_CARTESIAN_TREE_CPP

////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/tree/cartesian-tree.cpp
//
////////////////////////////////////////////////////////////////
// 时间 O(n)，输入 a 不补空位，返回数组和孩子点号均从 base 开始，不存在记为 -1。相等时靠左的点在上方。
// 默认根为第一个最小值的位置，允许空数组。
// cartesian(a, greater<>{}) 建大根笛卡尔树，相等时仍优先靠左的点。
template<typename T,class Compare=less<>>
pair<vector<int>,vector<int>> cartesian(const vector<T> &a,Compare before={},int base=0){
	assert(base==0||base==1);
	assert(a.size()<(size_t)INT_MAX);
	int n=a.size();
	vector<int> ls(n+base,-1),rs(n+base,-1),st;
	st.reserve(n);
	for(int i=0;i<n;i++){
		int last=-1;
		while(!st.empty()&&before(a[i],a[st.back()])){
			last=st.back();
			st.pop_back();
		}
		ls[i+base]=last<0?-1:last+base;
		if(!st.empty()) rs[st.back()+base]=i+base;
		st.push_back(i);
	}
	return {move(ls),move(rs)};
}

template<class T>
auto cartesian(const vector<T> &a,int base){
	return cartesian(a,less<>{},base);
}

// tree/cartesian-tree.cpp 结束
/////////////////////////

#endif
