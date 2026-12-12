#ifndef OTOMACHI_DATA_STRUCTURE_ORDERED_DISJOINT_INTERVAL_TREE_CPP
#define OTOMACHI_DATA_STRUCTURE_ORDERED_DISJOINT_INTERVAL_TREE_CPP

////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/data-structure/ordered-disjoint-interval-tree.cpp
//
////////////////////////////////////////////////////////////////
template<typename type=int>
struct seg{
	int l,r;
	type c;

	seg():l(0),r(0),c(){}

	seg(int _l,int _r,const type &_c=type()):l(_l),r(_r),c(_c){}

	inline bool operator<(const seg &x) const{return l<x.l;}
};

template<typename type=int>
struct ODT{
	using node=seg<type>;

private:
	std::set<node> intervals;
	long long covered=0;

	auto cut(int y){
		auto it=intervals.lower_bound(node(y,0));
		if(it==intervals.begin()||(it!=intervals.end()&&it->l==y)) return it;
		auto left=prev(it);
		if(left->r<y) return it;
		auto part=intervals.extract(left);
		node right(y,part.value().r,part.value().c);
		part.value().r=y-1;
		intervals.insert(it,move(part));
		return intervals.insert(it,move(right));
	}

public:
	void set(){
		intervals.clear();
		covered=0;
	}

	// 维护整数闭区间，允许空隙。在空隙处切分时返回下一个区间。
	auto split(int x){return cut(x);}

	std::optional<type> get(int x) const{
		auto it=intervals.upper_bound(node(x,0));
		if(it==intervals.begin()||std::prev(it)->r<x) return std::nullopt;
		return std::prev(it)->c;
	}

	// 返回已覆盖的整数点数，颜色 0 也计入。
	long long union_length() const{return covered;}

private:
	vector<node> replace(int l,int r,const type *value){
		assert(l<=r);
		// 一次定位最左侧相交的段。只保留两端在 [l,r] 之外的部分。
		auto it=intervals.lower_bound(node(l,0));
		if(it!=intervals.begin()&&prev(it)->r>=l) --it;
		vector<node> pieces;
		while(it!=intervals.end()&&it->l<=r){
			auto segment=intervals.extract(it++);
			auto &part=segment.value();
			int from=max(part.l,l),to=min(part.r,r);
			pieces.emplace_back(from,to,part.c);
			covered-=(long long)to-from+1;
			if(part.l<from){
				if(part.r>to)
					intervals.emplace_hint(it,part.l,from-1,part.c);
				else{
					part.r=from-1;
					intervals.insert(it,move(segment));
					continue;
				}
			}
			if(part.r>to){
				part.l=to+1;
				it=intervals.insert(it,move(segment));
				break;
			}
		}
		if(value){
			intervals.emplace_hint(it,l,r, *value);
			covered+=(long long)r-l+1;
		}
		return pieces;
	}

public:
	vector<node> erase(int l,int r){return replace(l,r,nullptr);}

	// 查询时不切分，多次读取也不会增加区间数。
	template<class Visit>
	void visit(int l,int r,Visit &&f) const{
		assert(l<=r);
		auto it=intervals.lower_bound(node(l,0));
		if(it!=intervals.begin()&&prev(it)->r>=l) --it;
		for(;it!=intervals.end()&&it->l<=r;++it) f(max(l,it->l),min(r,it->r),it->c);
	}

	vector<node> extract(int l,int r) const{
		vector<node> result;
		visit(l,r,[&](int a,int b,const type &c){result.emplace_back(a,b,c);});
		return result;
	}

	void add(int l,int r,const type &c){
		assert(l<=r);
		if(intervals.insert(node(l,r,c)).second) covered+=(long long)r-l+1;
	}

	// 覆盖 [l,r]，返回旧区间与 [l,r] 相交的部分。
	vector<node> assign(int l,int r,const type &c){
		type value=c; // c 可能引用将被覆盖的段。
		return replace(l,r, &value);
	}
};

// 模板结束 data-structure/ordered-disjoint-interval-tree.cpp
/////////////////////////
// 用 add 插入前，请先清除目标区间内的旧段。

#endif
