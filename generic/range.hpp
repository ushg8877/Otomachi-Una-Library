#ifndef OTOMACHI_GENERIC_RANGE_HPP
#define OTOMACHI_GENERIC_RANGE_HPP

namespace cp{
// 模板末参 Base 可取 0 或 1。数组紧凑传入，建树回调和查询下标从 Base 起算，查找失败仍为 -1。
namespace range_detail{
// 内部统一用满二叉树；实际数组之外的叶子为单位元。
template<class Info,class Op=std::plus<Info>,int Base=0>
class RangeStorage{
	static_assert(Base==0||Base==1);

protected:
	int n;
	Op combine;
	Info identity;
	std::size_t base=1;
	std::vector<Info> a;

	explicit RangeStorage(int size,Op op=Op{},Info e=Info{})
	    :n(size),combine(std::move(op)),identity(std::move(e)){
		assert(size>=0);
		while(base<static_cast<std::size_t>(n)) base*=2;
		a.assign(2*base,identity);
	}

	explicit RangeStorage(const std::vector<Info> &data,Op op=Op{},Info e=Info{})
	    :RangeStorage(static_cast<int>(data.size()),std::move(op),std::move(e)){
		assert(data.size()<=INT_MAX);
		std::copy(data.begin(),data.end(),a.begin()+base);
		for(std::size_t i=base-1;i>0;--i) pull(i);
	}

	void pull(std::size_t i){a[i]=combine(a[2*i],a[2*i+1]);}

	template<class Leaf>
	void build(Leaf &&leaf){
		for(int i=0;i<n;++i) a[base+i]=leaf(i+Base);
		for(std::size_t i=base-1;i>0;--i) pull(i);
	}

	void assign_leaf(int pos,const Info &x){
		assert(0<=pos&&pos<n);
		std::size_t i=base+pos;
		a[i]=x;
		while(i>1){
			i/=2;
			pull(i);
		}
	}

	void check(int l,int r) const{
		assert(0<=l&&l<=n&&l-1<=r&&r<n);
		(void)l;
		(void)r;
	}

	Info fold(int l,int r) const{
		if(l>r) return identity;
		if(l==r) return a[base+l];
		if(l==0&&r==n-1) return a[1];
		Info left=identity,right=identity;
		// 两端按最大对齐块跳到分界点，不逐层判断是否取块。
		std::size_t i=base+l,j=base+r+1;
		int h=63-__builtin_clzll((i-1)^j);
		std::size_t mid=(j>>h)<<h;
		for(;i<mid;i+=i&-i) left=combine(left,a[i>>__builtin_ctzll(i)]);
		for(;j>mid;j&=j-1) right=combine(a[(j>>__builtin_ctzll(j))-1],right);
		return combine(left,right);
	}

	// 从指定端点起，跳过不会使谓词成立的最大完整块。只在首个命中的块中下探。
	template<bool FromRight,class Pred,class Push>
	int search(int l,int r,Pred &pred,Push push) const{
		check(l,r);
		if(l>r) return -1;
		Info acc=identity;
		auto test=[&](std::size_t i){
			Info next=FromRight?combine(a[i],acc):combine(acc,a[i]);
			if(pred(std::as_const(next))) return true;
			acc=std::move(next);
			return false;
		};
		std::size_t left=base+l,right=base+r+1;
		while(left<right){
			std::size_t p=FromRight?right:left;
			int h=std::min(__builtin_ctzll(p),63-__builtin_clzll(right-left));
			std::size_t i=(p>>h)-FromRight;
			if(test(i)){
				while(i<base){
					push(i);
					i=2*i+FromRight;
					if(!test(i)) i^=1;
				}
				return static_cast<int>(i-base)+Base;
			}
			if constexpr(FromRight)
				right-=std::size_t(1)<<h;
			else
				left+=std::size_t(1)<<h;
		}
		return -1;
	}
};
} // 命名空间 range_detail

// 闭区间 [l,r]，空区间 [l,l-1]。Info{} 为单位元，a+b 按从左到右合并。
// 建树 O(n)，单点赋值、区间查询、二分 O(log n)。例：
// cp::SegTree<long long> st(std::vector<long long>{2,1,4});
// st.set(1,3);                     // 当前序列 2,3,4
// int i=st.find_first(0,2,[](long long sum){return sum>=5;}); // 1
template<class Info,class Op=std::plus<Info>,int Base=0>
class SegTree:private range_detail::RangeStorage<Info,Op,Base>{
	using Storage=range_detail::RangeStorage<Info,Op,Base>;

public:
	explicit SegTree(int n=0):Storage(n){}

	template<class Leaf>
	SegTree(int n,Leaf &&leaf,Op op=Op{},Info e=Info{}):Storage(n,std::move(op),std::move(e)){
		this->build(leaf);
	}

	explicit SegTree(const std::vector<Info> &data):Storage(data){}

	SegTree(const std::vector<Info> &data,Op op,Info e):Storage(data,std::move(op),std::move(e)){}

	int size() const{return this->n;}

	Info all() const{return this->a[1];}

	Info get(int p) const{
		p-=Base;
		assert(0<=p&&p<size());
		return this->a[this->base+p];
	}

	void set(int p,const Info &x){this->assign_leaf(p-Base,x);}

	Info query(int l,int r) const{
		l-=Base;
		r-=Base;
		this->check(l,r);
		return this->fold(l,r);
	}

	// find_first 用前缀 [l,i]，find_last 用后缀 [i,r]。区间延长时 pred 只能由假变真。
	// 无解返回 -1。pred 可以对空聚合为真；查找目标仍是非空前缀或后缀。
	template<class Pred>
	int find_first(int l,int r,Pred &&pred) const{
		return this->template search<false>(l-Base,r-Base,pred,[](std::size_t){});
	}

	template<class Pred>
	int find_last(int l,int r,Pred &&pred) const{
		return this->template search<true>(l-Base,r-Base,pred,[](std::size_t){});
	}
};

// Tag{} 表示不操作。old.apply(t) 表示依次执行 old、t；info.apply(t) 作用于整个聚合值。
// 建树 O(n)，set/apply/query/find_* 均 O(log n)，全部使用迭代。
// 最小例（区间加、求和）：
// struct Add { long long d=0; void apply(const Add& t){ d+=t.d; } };
// struct Sum { long long s=0,len=0; Sum operator+(const Sum& b) const { return {s+b.s,len+b.len}; }
//              void apply(const Add& t){ s+=len*t.d; } };
// cp::LazySegTree<Sum,Add> st(std::vector<Sum>{{2,1},{3,1}});
// st.apply(0,1,Add{4}); auto sum=st.query(0,1).s; // 13
template<class Info,class Tag,int Base=0>
class LazySegTree:private range_detail::RangeStorage<Info,std::plus<Info>,Base>{
	using Storage=range_detail::RangeStorage<Info,std::plus<Info>,Base>;
	std::vector<Tag> lazy;
	std::vector<unsigned char> pending;

	void attach(std::size_t i,const Tag &t){
		this->a[i].apply(t);
		if(i<this->base){
			lazy[i].apply(t);
			pending[i]=1;
		}
	}

	void push(std::size_t i){
		if(pending[i]){
			attach(2*i,lazy[i]);
			attach(2*i+1,lazy[i]);
			lazy[i]=Tag{};
			pending[i]=0;
		}
	}

	int height=__builtin_ctzll(this->base);

	// 两条边界上，只有被部分覆盖的祖先需要下传和回收。
	void expose(std::size_t l,std::size_t r){
		int a=__builtin_ctzll(l),b=__builtin_ctzll(r);
		for(int h=height;h>std::min(a,b);--h){
			std::size_t x=l>>h,y=(r-1)>>h;
			if(h>a) push(x);
			if(h>b&&(x!=y||h<=a)) push(y);
		}
	}

	void expose(int p){
		std::size_t i=this->base+p;
		for(int h=height;h;--h) push(i>>h);
	}

	template<bool FromRight,class Pred>
	int find(int l,int r,Pred &pred){
		this->check(l,r);
		if(l>r) return -1;
		expose(this->base+l,this->base+r+1);
		return this->template search<FromRight>(l,r,pred,[this](std::size_t i){push(i);});
	}

public:
	// 只传 n 时每个叶子为 Info{}；需要长度的应用应传入 len=1 的实际叶子。
	explicit LazySegTree(int n=0):Storage(n),lazy(this->base),pending(this->base){}

	// 例：LazySegTree<Sum,Add> t(n,[](int){return Sum{0,1};});
	template<class Leaf>
	LazySegTree(int n,Leaf &&leaf):LazySegTree(n){
		this->build(leaf);
	}

	explicit LazySegTree(const std::vector<Info> &data):Storage(data),lazy(this->base),pending(this->base){}

	int size() const{return this->n;}

	Info all() const{return this->a[1];}

	Info get(int p){
		p-=Base;
		assert(0<=p&&p<size());
		expose(p);
		return this->a[this->base+p];
	}

	void set(int p,const Info &x){
		p-=Base;
		assert(0<=p&&p<size());
		expose(p);
		this->assign_leaf(p,x);
	}

	void apply(int l,int r,const Tag &t){
		l-=Base;
		r-=Base;
		this->check(l,r);
		if(l>r) return;
		std::size_t left=this->base+l,right=this->base+r+1;
		expose(left,right);
		for(std::size_t i=left,j=right;i<j;i/=2,j/=2){
			if(i&1) attach(i++,t);
			if(j&1) attach(--j,t);
		}
		int a=__builtin_ctzll(left),b=__builtin_ctzll(right);
		for(int h=std::min(a,b)+1;h<=height;++h){
			std::size_t x=left>>h,y=(right-1)>>h;
			if(h>a) this->pull(x);
			if(h>b&&(x!=y||h<=a)) this->pull(y);
		}
	}

	Info query(int l,int r){
		l-=Base;
		r-=Base;
		this->check(l,r);
		if(l>r) return Info{};
		if(l==0&&r==size()-1) return all();
		if(l==r) return get(l+Base);
		expose(this->base+l,this->base+r+1);
		return this->fold(l,r);
	}

	template<class Pred>
	int find_first(int l,int r,Pred &&pred){
		return find<false>(l-Base,r-Base,pred);
	}

	template<class Pred>
	int find_last(int l,int r,Pred &&pred){
		return find<true>(l-Base,r-Base,pred);
	}
};

// 分治 ST 表。每层预存左半的后缀和右半的前缀，支持任意含单位元的结合运算。
// O(n log n) 预处理和空间，O(1) 查询；支持单点和空区间。
// cp::SparseTable<int> st(std::vector<int>{2,3,5}); auto s=st.query(0,2); // 10
template<class Info,class Op=std::plus<Info>,int Base=0>
class SparseTable{
	static_assert(Base==0||Base==1);
	std::vector<Info> values;
	std::vector<std::vector<Info>> folds;
	Op combine;
	std::optional<Info> identity;

public:
	explicit SparseTable(std::vector<Info> data={}):SparseTable(std::move(data),Op{},Info{}){}

	// 未给单位元时，仅允许查询非空区间，op 只需结合。
	SparseTable(std::vector<Info> data,Op op,std::optional<Info> e=std::nullopt)
	    :values(std::move(data)),combine(std::move(op)),identity(std::move(e)){
		assert(values.size()<=INT_MAX);
		const std::size_t n=values.size();
		// 相邻叶子的查询直接读 values，不另存一份零层。
		for(std::size_t half=2;half<n;half*=2){
			auto &row=folds.emplace_back(values);
			for(std::size_t lo=0;lo+half<n;lo+=2*half){
				std::size_t mid=lo+half,hi=std::min(n,mid+half);
				for(std::size_t i=mid-1;i>lo;--i) row[i-1]=combine(values[i-1],row[i]);
				for(std::size_t i=mid+1;i<hi;++i) row[i]=combine(row[i-1],values[i]);
			}
		}
	}

	int size() const{return static_cast<int>(values.size());}

	Info query(int l,int r) const{
		l-=Base;
		r-=Base;
		assert(0<=l&&l<=size()&&l-1<=r&&r<size());
		if(l>r){
			if(!identity) throw std::invalid_argument("empty range requires an identity");
			return *identity;
		}
		if(l==r) return values[l];
		unsigned different=static_cast<unsigned>(l^r);
		int k=static_cast<int>(sizeof(unsigned)*CHAR_BIT)-1-__builtin_clz(different);
		const auto &row=k?folds[k-1]:values;
		return combine(row[l],row[r]);
	}
};
} // 命名空间 cp

#endif
