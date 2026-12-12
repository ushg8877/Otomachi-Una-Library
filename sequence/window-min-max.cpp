#ifndef OTOMACHI_SEQUENCE_WINDOW_MIN_MAX_CPP
#define OTOMACHI_SEQUENCE_WINDOW_MIN_MAX_CPP

////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/sequence/window-min-max.cpp
//
////////////////////////////////////////////////////////////////
// 求所有长为 k 的窗口的极值，窗口放不下时返回空数组，时间 O(n)。
// Project 在队首下标上执行，等值时保留最右下标。
template<class T,class F,class Project>
auto window_project(const vector<T> &a,int k,F cmp,Project project){
	using R=decay_t<decltype(project(0))>;
	assert(k>0&&a.size()<=INT_MAX);
	if(k>(int)a.size()) return vector<R>{};
	vector<int> q(k);
	int head=0,tail=0,count=0;
	vector<R> b;
	b.reserve(a.size()-k+1);
	for(int i=0;i<(int)a.size();i++){
		if(count&&q[head]<=i-k){
			if(++head==k) head=0;
			--count;
		}
		while(count){
			int last=tail?tail-1:k-1;
			if(cmp(a[q[last]],a[i])) break;
			tail=last;
			--count;
		}
		q[tail]=i;
		if(++tail==k) tail=0;
		++count;
		if(i>=k-1) b.push_back(project(q[head]));
	}
	return b;
}

template<class T,class F>
vector<int> window_arg_extreme(const vector<T> &a,int k,F cmp,int base=0){
	return window_project(a,k,cmp,[base](int i){return i+base;});
}

template<class T,class F>
vector<T> window_extreme(const vector<T> &a,int k,F cmp){
	return window_project(a,k,cmp,[&](int i) -> decltype(auto){return a[i];});
}

template<typename T>
vector<T> window_min(const vector<T> &a,int k){
	return window_extreme(a,k,less<T>());
}

template<typename T>
vector<T> window_max(const vector<T> &a,int k){
	return window_extreme(a,k,greater<T>());
}

#endif
