#pragma once
#include "basic.hpp"
#include "../generic/range.hpp"
#include "../generic/group-range.hpp"

namespace cp{
namespace seq{
// 以下区间均为 从 0 编号的闭区间。op 是可保存状态的结合运算，接收两个 const T&。
// auto st=build_st(a,[](int x,int y){return std::min(x,y);}); int mn=st.query(2,5);
// auto fw=build_fenwick(a); fw.add(3,2); auto s=fw.query(1,3);
// auto tr=build_segtree(a,std::plus<int>{},0); tr.set(0,5); auto s=tr.query(0,3);
// auto lazy=build_lazy_segtree<cp::RangeSumInfo<int>,cp::AffineTag<int>>(leaves);
// lazy.apply(0,2,{1,7}); auto s=lazy.query(0,2).sum;
template<class T,class Op>
auto build_st(const std::vector<T> &a,Op op){
	return cp::SparseTable<T,Op>(a,std::move(op));
}

template<class T>
auto build_fenwick(const std::vector<T> &a){
	return cp::Fenwick<T>(a);
}

template<class T,class Op>
auto build_segtree(const std::vector<T> &a,Op op,T e){
	return cp::SegTree<T,Op>(a,std::move(op),std::move(e));
}

template<class Info,class Tag,class T>
auto build_lazy_segtree(const std::vector<T> &a){
	if constexpr(std::is_same_v<T,Info>)
		return cp::LazySegTree<Info,Tag>(a);
	else
		return cp::LazySegTree<Info,Tag>(int(a.size()),[&](int i){return Info(a[i]);});
}

namespace range_index_detail{
template<class T>
struct Alphabet{
	std::vector<T> values;

	explicit Alphabet(const std::vector<T> &a):values(a){
		std::sort(values.begin(),values.end());
		auto ends=
		    std::unique(values.begin(),values.end(),[](const T &a,const T &b){return !(a<b)&&!(b<a);});
		values.erase(ends,values.end());
	}

	// 值域足够小时，临时用直接寻址替代 n 次二分。用无符号差处理跨零和极值。
	std::vector<int> codes(const std::vector<T> &a) const{
		std::vector<int> result(a.size());
		if(a.empty()) return result;
		if constexpr(std::is_integral_v<T>&&sizeof(T)<=sizeof(std::uint64_t)){
			auto offset=[&](T x){
				return std::uint64_t(x)-std::uint64_t(values.front());
			};
			std::uint64_t span=offset(values.back());
			if(span<=2ULL*a.size()){
				std::vector<int> id(span+1);
				for(int i=0;i<int(values.size());++i) id[offset(values[i])]=i;
				for(std::size_t i=0;i<a.size();++i) result[i]=id[offset(a[i])];
				return result;
			}
		}
		for(std::size_t i=0;i<a.size();++i) result[i]=lower(a[i]);
		return result;
	}

	int lower(const T &x) const{
		return static_cast<int>(std::lower_bound(values.begin(),values.end(),x)-values.begin());
	}

	int upper(const T &x) const{
		return static_cast<int>(std::upper_bound(values.begin(),values.end(),x)-values.begin());
	}
};

inline void bounds(int l,int r,int n){
	assert(0<=l&&l<=n&&l-1<=r&&r<n);
	(void)l;
	(void)r;
	(void)n;
}
} // 命名空间 range_index_detail

// 静态主席树。kth(l,r,k) 的 k 从 0 数；distinct(l,r) 为不同值个数。
// 对值序及“上次出现位置”分别建前缀版本。O(n log n) 时间与空间，查询 O(log n)。
// auto p=build_persistent_segtree(std::vector<int>{3,1,3}); p.kth(0,2,1)==3，p.distinct(0,2)==2。
template<class T>
class PersistentRanges{
	int n;
	range_index_detail::Alphabet<T> alphabet;

	struct Node{
		int child[2]={0,0};
		int count=0;
	};

	std::vector<Node> pool{{}};
	std::vector<int> by_value{0},by_previous{0};

	// 值域树存左子树计数，前驱树存右子树计数。查询时无需再随机访问孩子的计数。
	template<int CountSide>
	int insert(int old,int hi,int pos){
		int lo=0,root=static_cast<int>(pool.size());
		while(true){
			if(pool.size()>=INT_MAX) throw std::length_error("persistent node pool too large");
			Node node=pool[old];
			if(lo==hi){
				++node.count;
				pool.push_back(node);
				return root;
			}
			int mid=lo+(hi-lo)/2,side=pos>mid;
			old=node.child[side];
			node.child[side]=static_cast<int>(pool.size())+1;
			node.count+=side==CountSide;
			pool.push_back(node);
			if(side)
				lo=mid+1;
			else
				hi=mid;
		}
	}

public:
	explicit PersistentRanges(const std::vector<T> &a):n(static_cast<int>(a.size())),alphabet(a){
		assert(a.size()<=INT_MAX);
		int sigma=static_cast<int>(alphabet.values.size());
		// 每次插入仅复制根到叶的路径。预留两棵树的路径总上界，避免节点池倍增。
		auto depth=[](int width){
			int d=1;
			while(width>1){
				width-=width/2;
				++d;
			}
			return d;
		};
		std::size_t nodes=1+a.size()*depth(sigma)+(a.size()-sigma)*depth(n);
		if(nodes<=INT_MAX) pool.reserve(nodes);
		by_value.reserve(a.size()+1);
		by_previous.reserve(a.size()+1);
		auto codes=alphabet.codes(a);
		std::vector<int> last(sigma,-1);
		for(int i=0;i<n;++i){
			int x=codes[i];
			by_value.push_back(insert<0>(by_value.back(),sigma-1,x));
			int prev=by_previous.back();
			if(last[x]>=0) prev=insert<1>(prev,n-1,last[x]);
			by_previous.push_back(prev);
			last[x]=i;
		}
	}

	T kth(int l,int r,int k) const{
		range_index_detail::bounds(l,r,n);
		assert(0<=k&&k<=r-l);
		int a=by_value[l],b=by_value[r+1],lo=0,hi=static_cast<int>(alphabet.values.size())-1;
		while(lo<hi){
			int mid=lo+(hi-lo)/2,count=pool[b].count-pool[a].count,side=k>=count;
			if(side){
				k-=count;
				lo=mid+1;
			} else
				hi=mid;
			a=pool[a].child[side];
			b=pool[b].child[side];
		}
		return alphabet.values[lo];
	}

	int distinct(int l,int r) const{
		range_index_detail::bounds(l,r,n);
		if(l>r) return 0;
		// 只看前 r+1 个位置。上次出现位置 >= l 的恰好是区间中重复的那些项。
		int u=by_previous[r+1],lo=0,hi=n-1,answer=r-l+1;
		while(u&&lo<hi){
			int mid=lo+(hi-lo)/2;
			if(l<=mid){
				answer-=pool[u].count;
				hi=mid;
				u=pool[u].child[0];
			} else{
				lo=mid+1;
				u=pool[u].child[1];
			}
		}
		return answer-pool[u].count;
	}
};

template<class T>
auto build_persistent_segtree(const std::vector<T> &a){
	return PersistentRanges<T>(a);
}

// 静态小波矩阵。k 从 0 数，rank 统计等于 x 的个数；前驱/后继为严格小于/大于 x 的最近值。
// 建立 O(n log n)，每层仅用约 1.5n 位保存位图和块前缀；查询 O(log(sigma+1))。
// auto w=build_wavelet_matrix(std::vector<int>{3,1,3}); w.rank(0,2,3)==2，*w.predecessor(0,2,3)==1。
template<class T>
class WaveletMatrix{
	int n,levels=0;
	range_index_detail::Alphabet<T> alphabet;

	struct Layer{
		// 位图和计数放在一起。两个字共 24 字节，避免单字结构尾部的填充。
		struct Block{
			std::uint64_t bits[2]{};
			int prefix[2]{};
		};

		std::vector<Block> blocks;
		int zeros;

		int ones(int p) const{
			const auto &b=blocks[p>>7];
			int j=(p>>6)&1;
			return b.prefix[j]+__builtin_popcountll(b.bits[j]&((1ULL<<(p&63))-1));
		}
	};

	std::vector<Layer> layer;

	int count_below(int l,int r,int code) const{
		range_index_detail::bounds(l,r,n);
		if(code==0) return 0;
		if(code>=static_cast<int>(alphabet.values.size())) return r-l+1;
		++r;
		int total=0;
		for(int i=0;i<levels;++i){
			const auto &row=layer[i];
			int x=row.ones(l),y=row.ones(r);
			if(code>>(levels-1-i)&1){
				total+=(r-l)-(y-x);
				l=row.zeros+x;
				r=row.zeros+y;
			} else{
				l-=x;
				r-=y;
			}
		}
		return total;
	}

public:
	explicit WaveletMatrix(const std::vector<T> &a):n(static_cast<int>(a.size())),alphabet(a){
		assert(a.size()<=INT_MAX);
		while((1ULL<<levels)<alphabet.values.size()) ++levels;
		layer.reserve(levels);
		auto data=alphabet.codes(a);
		std::vector<int> next(n);
		for(int bit=levels-1;bit>=0;--bit){
			auto &row=layer.emplace_back();
			row.blocks.resize(a.size()/128+1); // 允许 ones(n) 正好位于块边界
			int ones=0;
			for(std::size_t i=0;i<=a.size();i+=64){
				auto &block=row.blocks[i>>7];
				int j=(i>>6)&1;
				std::uint64_t word=0;
				int len=int(std::min<std::size_t>(64,a.size()-i));
				for(int k=0;k<len;++k) word|=std::uint64_t((data[i+k]>>bit)&1)<<k;
				block.bits[j]=word;
				block.prefix[j]=ones;
				ones+=__builtin_popcountll(word);
			}
			row.zeros=n-ones;
			if(!bit) break;
			int cursor[2]={0,row.zeros};
			for(int x:data) next[cursor[(x>>bit)&1]++]=x;
			data.swap(next);
		}
	}

	T kth(int l,int r,int k) const{
		range_index_detail::bounds(l,r,n);
		assert(0<=k&&k<=r-l);
		++r;
		int code=0;
		for(const auto &row:layer){
			int x=row.ones(l),y=row.ones(r),count=(r-l)-(y-x);
			code*=2;
			if(k<count){
				l-=x;
				r-=y;
			} else{
				++code;
				k-=count;
				l=row.zeros+x;
				r=row.zeros+y;
			}
		}
		return alphabet.values[code];
	}

	int count_less(int l,int r,const T &x) const{return count_below(l,r,alphabet.lower(x));}

	int rank(int l,int r,const T &x) const{
		range_index_detail::bounds(l,r,n);
		int code=alphabet.lower(x);
		if(code==int(alphabet.values.size())||x<alphabet.values[code]) return 0;
		++r;
		// 只沿目标编码的一条路径下降，区间长度就是出现次数。
		for(int i=0;i<levels&&l<r;++i){
			const auto &row=layer[i];
			int before=row.ones(l),through=row.ones(r);
			if(code>>(levels-1-i)&1){
				l=row.zeros+before;
				r=row.zeros+through;
			} else{
				l-=before;
				r-=through;
			}
		}
		return r-l;
	}

	// 闭区间 [l,r] 内值属于 [lo,hi) 的元素个数。
	int count_range(int l,int r,const T &lo,const T &hi) const{
		return lo<hi?count_less(l,r,hi)-count_less(l,r,lo):0;
	}

	std::optional<T> predecessor(int l,int r,const T &x) const{
		int k=count_less(l,r,x);
		if(!k) return std::nullopt;
		return kth(l,r,k-1);
	}

	std::optional<T> successor(int l,int r,const T &x) const{
		int k=count_below(l,r,alphabet.upper(x));
		if(k==r-l+1) return std::nullopt;
		return kth(l,r,k);
	}
};

template<class T>
auto build_wavelet_matrix(const std::vector<T> &a){
	return WaveletMatrix<T>(a);
}

namespace range_index_detail{
template<class Add,class Remove>
void move_window(int &left,int &right,int l,int r,Add &add,Remove &remove){
	while(left>l) add(--left);
	while(right<r) add(right++);
	while(left<l) remove(left++);
	while(right>r) remove(--right);
}
} // 命名空间 range_index_detail

// 普通莫队。初态为空；加入/删除调用 f(index,value)，report(id) 按原询问编号记录答案。
// 回调可以顺序无关地插入/删除任一位置；结束时维护的是最后访问的窗口。
// std::vector<int> ans(q.size()); int sum=0; mo(a,q,[&](int,int x){sum+=x;},
//     [&](int,int x){sum-=x;},[&](int id){ans[id]=sum;});
template<class T,class Add,class Remove,class Report>
void mo(const std::vector<T> &a,const std::vector<std::pair<int,int>> &q,Add add,Remove remove,Report report){
	if(q.empty()) return;
	int n=static_cast<int>(a.size()),block=std::max(1,int(n/std::sqrt(q.size())));
	// 预先计算块号和蛇形顺序，比较器中无需再做除法。
	std::vector<std::array<int,3>> order;
	order.reserve(q.size());
	for(int id=0;id<int(q.size());++id){
		auto [l,r]=q[id];
		range_index_detail::bounds(l,r,n);
		int x=l/block;
		order.push_back({x,(x&1)?-r:r,id});
	}
	std::sort(order.begin(),order.end());
	auto insert=[&](int i){
		add(i,a[i]);
	};
	auto erase=[&](int i){
		remove(i,a[i]);
	};
	int left=0,right=0;
	for(const auto &key:order){
		int id=key[2];
		range_index_detail::move_window(left,right,q[id].first,q[id].second+1,insert,erase);
		report(id);
	}
}

// 带单点赋值的莫队。updates[t]={下标,新值}，询问 {l,r,t} 看前 t 次修改后的序列。
// 例：mo_updates(a,{{1,7}},{{0,2,0},{0,2,1}},add,remove,report);
template<class T,class Add,class Remove,class Report>
void mo_updates(std::vector<T> a,std::vector<std::pair<int,T>> updates,const std::vector<std::array<int,3>> &q,
    Add add,Remove remove,Report report){
	int n=static_cast<int>(a.size()),block=std::max(1,static_cast<int>(std::pow(n,2.0/3)));
	std::vector<std::array<int,4>> order;
	order.reserve(q.size());
	for(const auto &u:updates){
		assert(0<=u.first&&u.first<n);
		(void)u;
	}
	for(int id=0;id<int(q.size());++id){
		auto [l,r,t]=q[id];
		range_index_detail::bounds(l,r,n);
		assert(0<=t&&static_cast<std::size_t>(t)<=updates.size());
		int x=l/block,y=r<0?-1:r/block;
		order.push_back({x,(x&1)?-y:y,((x^y)&1)?-t:t,id});
	}
	std::sort(order.begin(),order.end());
	int left=0,right=0,time=0;
	auto insert=[&](int i){
		add(i,std::as_const(a)[i]);
	};
	auto erase=[&](int i){
		remove(i,std::as_const(a)[i]);
	};
	auto toggle=[&](int t){
		auto &change=updates[t];
		int p=change.first;
		bool active=left<=p&&p<right;
		if(active) erase(p);
		T old=std::move(a[p]);
		a[p]=std::move(change.second);
		change.second=std::move(old);
		if(active) insert(p);
	};
	for(const auto &key:order){
		int id=key[3];
		auto [l,r,t]=q[id];
		while(time<t) toggle(time++);
		while(time>t) toggle(--time);
		range_index_detail::move_window(left,right,l,r+1,insert,erase);
		report(id);
	}
}
} // 命名空间 seq
} // 命名空间 cp

namespace cp{
template<class T>
template<class Op>
auto Sequence<T>::build_st(Op op) const{
	return seq::build_st(a,std::move(op));
}

template<class T>
auto Sequence<T>::build_fenwick() const{
	return seq::build_fenwick(a);
}

template<class T>
template<class Op>
auto Sequence<T>::build_segtree(Op op,T identity) const{
	return seq::build_segtree(a,std::move(op),std::move(identity));
}

template<class T>
template<class Tag>
auto Sequence<T>::build_lazy_segtree() const{
	return seq::build_lazy_segtree<T,Tag>(a);
}

template<class T>
template<class Info,class Tag>
auto Sequence<T>::build_lazy_segtree() const{
	return seq::build_lazy_segtree<Info,Tag>(a);
}

template<class T>
auto Sequence<T>::build_persistent_segtree() const{
	return seq::build_persistent_segtree(a);
}

template<class T>
auto Sequence<T>::build_wavelet_matrix() const{
	return seq::build_wavelet_matrix(a);
}

template<class T>
template<class Add,class Remove,class Report>
void Sequence<T>::mo_query(const std::vector<std::pair<int,int>> &qs,Add add,Remove remove,Report report) const{
	seq::mo(a,qs,add,remove,report);
}

template<class T>
template<class Add,class Remove,class Report>
void Sequence<T>::mo_query(const std::vector<std::pair<int,T>> &updates,const std::vector<std::array<int,3>> &qs,
    Add add,Remove remove,Report report) const{
	seq::mo_updates(a,updates,qs,add,remove,report);
}

template<class T>
auto Sequence<T>::build_range_fenwick() const{
	return RangeFenwick<T>(a);
}
} // 命名空间 cp
