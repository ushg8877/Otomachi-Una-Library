#ifndef OTOMACHI_DATA_STRUCTURE_SEGMENT_TREE_POINT_CPP
#define OTOMACHI_DATA_STRUCTURE_SEGMENT_TREE_POINT_CPP

////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/data-structure/segment-tree/point.cpp
//
////////////////////////////////////////////////////////////////
// info() 为空区间的单位元，a+b 合并相邻区间。
template<typename info=ll>
struct point_segt{
private:
	int first=1,last=0,base=1;
	vector<info> tree;

	// 补齐的叶子取 info()，反向扫描时也要保证左右合并次序。
	template<bool Reverse,class Pred>
	pair<ll,info> boundary(ll start,Pred &accept) const{
		info sum{};
		assert(accept(sum));
		if(Reverse?start<first:start>last) return {start+(Reverse?1:-1),sum};
		int p=base+int(start-first);
		do{
			// 上跳到以当前端点为边界的最大完整块，反向扫描时交换左右顺序。
			if constexpr(Reverse)
				p=((p+1)>>__builtin_ctz(p+1))-1;
			else
				p>>=__builtin_ctz(p);
			if(!p) p=1;
			info next=Reverse?tree[p]+sum:sum+tree[p];
			if(!accept(next)){
				// 当前块首次越界。下探时只跳过仍满足谓词的整棵子树。
				while(p<base){
					p=2*p+Reverse;
					info part=Reverse?tree[p]+sum:sum+tree[p];
					if(accept(part)){
						sum=move(part);
						p^=1;
					}
				}
				return {(ll)first+p-base+(Reverse?1:-1),sum};
			}
			sum=move(next);
			if constexpr(Reverse){
				if((p&(p-1))==0) break;
				--p;
			} else{
				++p;
				if((p&(p-1))==0) break;
			}
		} while(true);
		return {Reverse?first:last,sum};
	}

	int locate(info x,bool reverse) const{
		assert(!tree.empty()&&x<=tree[1]);
		int i=1;
		while(i<base){
			i=2*i+reverse;
			if(!(x<=tree[i])){
				x=x-tree[i];
				i^=1;
			}
		}
		return first+(i-base);
	}

public:
	void set(){
		first=1;
		last=0;
		base=1;
		tree.clear();
	}

	// 迭代建树 O(n)，setN(n) 沿用 1..n 的下标。
	template<class F>
	void set(int l,int r,F f){
		ll n=(ll)r-l+1;
		assert(0<=n&&n<=INT_MAX/4);
		first=l;
		last=r;
		base=1;
		while(base<n) base*=2;
		tree.assign(n?2*base:0,info());
		for(int i=0;i<n;++i) tree[base+i]=f(first+i);
		for(int i=base-1;i;--i) tree[i]=tree[2*i]+tree[2*i+1];
	}

	void set(int l,int r){
		set(l,r,[](int){return info();});
	}

	template<class F>
	void setN(int n,F f){
		set(1,n,move(f));
	}

	void setN(int n){set(1,n);}

	template<class F>
	void apply(int p,F f){
		assert(first<=p&&p<=last);
		int i=base+(p-first);
		f(tree[i]);
		while(i>1){
			i/=2;
			tree[i]=tree[2*i]+tree[2*i+1];
		}
	}

	void upd(int p,const info &x){
		apply(p,[&](info &v){v=x;});
	}

	void add(int p,const info &x){
		apply(p,[&](info &v){v+=x;});
	}

	info ask(int l,int r) const{
		assert(first<=l&&(ll)l<=1ll+r&&r<=last);
		if(l>r) return info();
		if(l==r) return ask(l);
		if(l==first&&r==last) return tree[1];
		// 以最高差异位为界，左右分别沿对齐块跳跃。右端取出的块要前插。
		unsigned i=base+(l-first),j=base+(r-first)+1;
		int h=__lg((i-1)^j);
		unsigned mid=j>>h<<h;
		info left{},right{};
		for(;i<mid;i+=i&-i) left=left+tree[i>>__builtin_ctz(i)];
		for(;j>mid;j&=j-1) right=tree[(j>>__builtin_ctz(j))-1]+right;
		return left+right;
	}

	info ask(int p) const{
		assert(first<=p&&p<=last);
		return tree[base+(p-first)];
	}

	info ask() const{return tree.empty()?info():tree[1];}

	// 二分前缀或后缀时，叶子值须非负，目标值须为可达到的正数。
	int find_first(info x) const{return locate(x,false);}

	int find_last(info x) const{return locate(x,true);}

	// 求满足 f([l,r]) 的最大 r 或最小 l，同时返回该区间的聚合值。
	template<class F>
	pair<ll,info> max_right(ll l,F f) const{
		assert(first<=l&&l<=(ll)last+1);
		return boundary<false>(l,f);
	}

	template<class F>
	pair<ll,info> min_left(ll r,F f) const{
		assert((ll)first-1<=r&&r<=last);
		return boundary<true>(r,f);
	}
};

// 兼容旧写法。segt<Info> 是单点修改，segt<Info,Tag> 是区间修改。
#ifndef OTOMACHI_SEGT_ALIAS
#define OTOMACHI_SEGT_ALIAS
template<class Info,class Tag>
struct lazy_segt;
template<class Info=ll,class Tag=void>
using segt=conditional_t<is_void_v<Tag>,point_segt<Info>,lazy_segt<Info,Tag>>;
#endif

// 模板结束 data-structure/segment-tree/point.cpp
/////////////////////////
// 谓词必须单调，且对单位元返回真。

#endif
