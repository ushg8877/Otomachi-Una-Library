#ifndef OTOMACHI_DATA_STRUCTURE_HASH_MAP_CPP
#define OTOMACHI_DATA_STRUCTURE_HASH_MAP_CPP

////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/data-structure/hash-map.cpp
//
////////////////////////////////////////////////////////////////
// umap<ll,int> mp(n);                 // 预留 n 个不同键，超过后自动扩容
// FixedUMap<ll,int,300000> cnt;        // 最多同时存在 30 万个键，空间一次开在堆上
// ++mp[x]; for(auto &o:mp) o.second+=1; for(auto &[k,v]:mp) v+=k;
// for(auto it=mp.begin();it!=mp.end();) if(!it->second) it=mp.erase(it); else ++it;
// 查询、插入、删除期望 O(1)，整表遍历 O(size)。不占用特殊键，删除后可复用位置。
// 开放寻址只存指纹和 32 位编号，真正的 pair 分块存放。扩容不移动已有元素。
// extract 和 merge 通过复制键、移动值转移节点，转移后的元素须重新取引用。
// 线性探测思路可参考 https://github.com/maspypy/library/blob/main/ds/hashmap.hpp
// 桶号从 0 开始。定长表达到上限仍可修改已有键，插入新键会抛出 length_error。
namespace umap_detail{
#ifdef OTOMACHI_HASH_SEED
inline constexpr ull salt=OTOMACHI_HASH_SEED;
#else
inline const ull salt=chrono::steady_clock::now().time_since_epoch().count();
#endif
} // 命名空间 umap_detail

template<class Key,class T,class Hash=hash<Key>,class Equal=equal_to<Key>,size_t Limit=SIZE_MAX>
class FastHashMap{
public:
	using key_type=Key;
	using mapped_type=T;
	using value_type=pair<const Key,T>;
	using size_type=size_t;
	using difference_type=ptrdiff_t;
	using hasher=Hash;
	using key_equal=Equal;
	using allocator_type=allocator<value_type>;
	using reference=value_type &;
	using const_reference=const value_type &;
	using pointer=value_type *;
	using const_pointer=const value_type *;
	using node_type=typename unordered_map<Key,T,Hash,Equal>::node_type;

private:
	using Id=uint32_t;
	static constexpr Id nil=UINT32_MAX;
	static constexpr bool fixed=Limit!=SIZE_MAX;
	static constexpr size_t max_slots=size_t(1)<<31;
	static constexpr size_t max_keys=max_slots*7ULL/8;
	static_assert(!fixed||Limit<=max_slots*7ULL/10);
	static constexpr size_t capacity_for(size_t n){
		size_t m=8;
		while(m*7ULL<n*10ULL) m*=2;
		return m;
	}
	static constexpr size_t fixed_cap=capacity_for(fixed?Limit:0);

	// 一行正好 64 字节。指纹为 0 表示空槽，实际键值没有限制。
	struct alignas(64) Line{
		Id tag[8]{},id[8]{};

		unsigned match(Id x) const{
#ifdef __SSE2__
			auto v=_mm_set1_epi32(int(x));
			auto a=_mm_cmpeq_epi32(v,_mm_load_si128((const __m128i *)tag));
			auto b=_mm_cmpeq_epi32(v,_mm_load_si128((const __m128i *)(tag+4)));
			return _mm_movemask_epi8(_mm_packs_epi32(a,b));
#else
			unsigned bits=0;
			for(int j=0;j<8;++j) bits|=unsigned(tag[j]==x)<<(2*j);
			return bits;
#endif
		}
		void set(int j,Id h,Id v){
			tag[j]=h;
			id[j]=v;
		}
	};

	// 只构造真正插入的键值。每 64 项共用一个占用掩码，优先复用删除留下的空位。
	union Cell{
		value_type item;
		Cell(){}
		~Cell(){}
	};
	struct Group{
		Cell a[64];
		ull live=0;
		Group *prev=nullptr, *next=nullptr, *spare=nullptr;
		Id start=0;

		void destroy(){
			if constexpr(!is_trivially_destructible_v<value_type>)
				for(ull b=live;b;b&=b-1) a[__builtin_ctzll(b)].item.~value_type();
			live=0;
		}
		~Group(){destroy();}
	};

	unique_ptr<Line[]> slots;
	unique_ptr<Group[]> pool;
	vector<unique_ptr<Group[]>> extra;
	vector<Group *> groups;
	Group *head=nullptr, *tail=nullptr, *available=nullptr;
	Id mask=0,limit=0,n=0,primary=0;
	float load=0.7f;
	Hash hash_fn;
	Equal eq;

	template<class K,class H=Hash,class E=Equal>
	using Transparent=void_t<typename H::is_transparent,typename E::is_transparent,
	    enable_if_t<is_invocable_v<const H &,const K &>&&is_invocable_v<const E &,const Key &,const K &>>>;

	// 每次运行换一个扰动值，再取乘法混合后的高低位。自定义哈希也会做这一步。
	template<class K>
	Id fingerprint(const K &key) const{
		ull x=ull(hash_fn(key))+umap_detail::salt;
		x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL;
		return Id(x^(x>>32))|0x80000000U;
	}
	Id bitmask() const{
		if constexpr(fixed) return fixed_cap-1;
		return mask;
	}
	Group *group(Id id) const{
		if(fixed||id<primary) return pool.get()+(id>>6);
		return groups[id>>6];
	}

	// 每次比较八个指纹。组内从左往右填，最后一个位置为空就不必看下一组。
	struct Match{
		Id index,id;
	};
	template<bool Insert=false,class K>
	__attribute__((always_inline)) inline Match locate(const K &key,Id tag) const{
		Id m=bitmask(),i=tag&m&~7U;
		for(;;i=(i+8)&m){
			const Line &line=slots[i>>3];
			unsigned bits=line.match(tag);
			while(bits){
				Id j=__builtin_ctz(bits)/2,id=line.id[j];
				if(eq(group(id)->a[id&63].item.first,key)) return {i+j,id};
				bits&=~(3U<<(j*2));
			}
			if(!line.tag[7]){
				if constexpr(Insert) return {i+Id(__builtin_ctz(line.match(0))/2),nil};
				return {nil,nil};
			}
		}
	}
	template<class K>
	Id find_id(const K &key) const{
		if(!n) return nil;
		return locate(key,fingerprint(key)).id;
	}
	static Id vacancy(Line *a,Id mask,Id tag){
		Id i=tag&mask&~7U;
		while(a[i>>3].tag[7]) i=(i+8)&mask;
		return i+__builtin_ctz(a[i>>3].match(0))/2;
	}

	void allocate_groups(size_t count){
		size_t old=fixed?0:groups.size();
		if(count<=old) return;
		if constexpr(!fixed) groups.reserve(count);
		unique_ptr<Group[]> block(new Group[count-old]);
		Group *p=block.get();
		if(!old){
			pool=move(block);
			primary=Id(count*64);
		} else
			extra.push_back(move(block));
		if constexpr(!fixed)
			for(size_t i=0;i<count-old;++i) groups.push_back(p+i);
		for(size_t i=count;i-->old;){
			auto *g=p+(i-old);
			g->start=Id(i*64);
			g->spare=available;
			available=g;
		}
	}

	// 分配数量由最大同时在表中的键数决定。给探测留空位，保证总能找到空桶。
	size_t threshold(size_t cap) const{return size_t(cap*min(double(load),0.875));}
	void rebuild(size_t cap){
		unique_ptr<Line[]> fresh(new Line[cap/8]);
		if(n)
			for(Id i=0;i<=mask/8;++i){
				const auto &line=slots[i];
				for(int k=0;k<8&&line.tag[k];++k){
					Id j=vacancy(fresh.get(),Id(cap-1),line.tag[k]);
					fresh[j>>3].set(j&7,line.tag[k],line.id[k]);
				}
			}
		allocate_groups((threshold(cap)+63)/64);
		slots=move(fresh);
		mask=Id(cap-1);
		limit=Id(threshold(cap));
	}
	__attribute__((noinline)) void prepare(size_t keys,size_t buckets){
		if(keys>max_size()||buckets>max_bucket_count()) throw length_error("umap capacity");
		if constexpr(fixed){
			if(!slots){
				unique_ptr<Line[]> fresh(new Line[fixed_cap/8]);
				allocate_groups((Limit+63)/64);
				slots=move(fresh);
			}
		} else{
			size_t cap=8;
			while(cap<buckets||threshold(cap)<keys){
				if(cap==max_slots) throw length_error("umap capacity");
				cap*=2;
			}
			if(cap!=bucket_count()||!slots)
				rebuild(cap);
			else{
				allocate_groups((threshold(cap)+63)/64);
				limit=Id(threshold(cap));
			}
		}
	}

	// 活跃块双向相连。整块删空后，遍历不再经过它。
	template<class K,class... Args>
	Id create(K &&key,Args &&...args){
		Group *g=available;
		Id pos=__builtin_ctzll(~g->live);
		::new((void *)addressof(g->a[pos].item)) value_type(
		    piecewise_construct,forward_as_tuple(std::forward<K>(key)),forward_as_tuple(std::forward<Args>(args)...));
		if(!g->live){
			g->prev=tail;
			g->next=nullptr;
			if(tail)
				tail->next=g;
			else
				head=g;
			tail=g;
		}
		g->live|=1ULL<<pos;
		if(g->live==~0ULL) available=g->spare;
		++n;
		return g->start+pos;
	}

	// 删除后将探测路径穿过空位的项前移，避免墓碑积累。只移动索引。
	void remove_at(Id i){
		Id id=slots[i>>3].id[i&7],m=bitmask();
		Group *g=group(id);
		g->a[id&63].item.~value_type();
		if(g->live==~0ULL){
			g->spare=available;
			available=g;
		}
		g->live^=1ULL<<(id&63);
		if(!g->live){
			if(g->prev)
				g->prev->next=g->next;
			else
				head=g->next;
			if(g->next)
				g->next->prev=g->prev;
			else
				tail=g->prev;
		}
		--n;
		for(Id j=(i+1)&m;slots[j>>3].tag[j&7];j=(j+1)&m){
			const Line &line=slots[j>>3];
			Id home=line.tag[j&7]&m&~7U;
			if(((i-home)&m)<((j-home)&m)){
				slots[i>>3].set(i&7,line.tag[j&7],line.id[j&7]);
				i=j;
			}
		}
		slots[i>>3].tag[i&7]=0;
	}

	template<bool ReadOnly>
	struct Cursor{
		using iterator_category=forward_iterator_tag;
		using value_type=typename FastHashMap::value_type;
		using difference_type=ptrdiff_t;
		using pointer=conditional_t<ReadOnly,const value_type *,value_type *>;
		using reference=conditional_t<ReadOnly,const value_type &,value_type &>;

		Group *g=nullptr;
		Id pos=0;
		Cursor()=default;
		Cursor(Group *p,Id i):g(p),pos(i){}
		template<bool B=ReadOnly,enable_if_t<B,int> = 0>
		Cursor(const Cursor<false> &o):g(o.g),pos(o.pos){}
		reference operator*() const{return g->a[pos].item;}
		pointer operator->() const{return addressof(**this);}
		Cursor &operator++(){
			if(g->live==~0ULL&&pos<63){
				++pos;
				return *this;
			}
			ull rest=g->live&((~1ULL)<<pos);
			if(rest)
				pos=__builtin_ctzll(rest);
			else{
				g=g->next;
				pos=g?__builtin_ctzll(g->live):0;
			}
			return *this;
		}
		Cursor operator++(int){
			auto old=*this;
			++*this;
			return old;
		}
		template<bool B>
		bool operator==(const Cursor<B> &o) const{
			return g==o.g&&pos==o.pos;
		}
		template<bool B>
		bool operator!=(const Cursor<B> &o) const{
			return !(*this==o);
		}
	};

public:
	using iterator=Cursor<false>;
	using const_iterator=Cursor<true>;
	struct insert_return_type{
		iterator position;
		bool inserted;
		node_type node;
	};

private:
	iterator cursor(Id id) const{return id==nil?iterator{}:iterator(group(id),id&63);}
	template<class K,class... Args>
	__attribute__((always_inline)) inline pair<iterator,bool> put(K &&key,Args &&...args){
		if(!slots) prepare(1,8);
		Id tag=fingerprint(key);
		auto [i,found]=locate<true>(key,tag);
		if(found!=nil) return {cursor(found),false};
		if constexpr(fixed){
			if(n==Limit) throw length_error("FixedUMap full");
		} else if(n>=limit){
			prepare(size_t(n)+1,bucket_count());
			i=vacancy(slots.get(),mask,tag);
		}
		Id id=create(std::forward<K>(key),std::forward<Args>(args)...);
		slots[i>>3].set(i&7,tag,id);
		return {cursor(id),true};
	}

public:
	// 构造参数表示预留的键数。已有容量够用时 reserve 不缩表。
	explicit FastHashMap(
	    size_t count=0,const Hash &h=Hash(),const Equal &e=Equal(),const allocator_type& ={})
	    :hash_fn(h),eq(e){
		if(fixed||count) prepare(count,0);
	}
	explicit FastHashMap(const allocator_type &):FastHashMap(){}
	FastHashMap(size_t n,const allocator_type &):FastHashMap(n){}
	FastHashMap(size_t n,const Hash &h,const allocator_type &):FastHashMap(n,h){}

	template<class It,enable_if_t<!is_integral_v<It>,int> = 0>
	FastHashMap(
	    It first,It last,size_t n=0,const Hash &h=Hash(),const Equal &e=Equal(),const allocator_type &a={})
	    :FastHashMap(n,h,e,a){
		insert(first,last);
	}
	FastHashMap(initializer_list<value_type> a,size_t n=0,const Hash &h=Hash(),const Equal &e=Equal(),
	    const allocator_type &alloc={})
	    :FastHashMap(fixed?n:max(n,a.size()),h,e,alloc){
		insert(a);
	}
	template<class It>
	FastHashMap(It l,It r,const allocator_type &a):FastHashMap(l,r,0,Hash(),Equal(),a){}
	template<class It>
	FastHashMap(It l,It r,size_t n,const allocator_type &a):FastHashMap(l,r,n,Hash(),Equal(),a){}
	template<class It>
	FastHashMap(It l,It r,size_t n,const Hash &h,const allocator_type &a):FastHashMap(l,r,n,h,Equal(),a){}
	FastHashMap(initializer_list<value_type> v,const allocator_type &a):FastHashMap(v,0,Hash(),Equal(),a){}
	FastHashMap(initializer_list<value_type> v,size_t n,const allocator_type &a)
	    :FastHashMap(v,n,Hash(),Equal(),a){}
	FastHashMap(initializer_list<value_type> v,size_t n,const Hash &h,const allocator_type &a)
	    :FastHashMap(v,n,h,Equal(),a){}
	FastHashMap(const FastHashMap &o):hash_fn(o.hash_fn),eq(o.eq){
		load=o.load;
		if(fixed||o.slots) prepare(o.n,o.bucket_count());
		insert(o.begin(),o.end());
	}
	FastHashMap(FastHashMap &&o) noexcept(
	    is_nothrow_move_constructible_v<Hash>&&is_nothrow_move_constructible_v<Equal>)
	    :hash_fn(move(o.hash_fn)),eq(move(o.eq)){
		swap_data(o);
	}
	FastHashMap(const FastHashMap &o,const allocator_type &):FastHashMap(o){}
	FastHashMap(FastHashMap &&o,const allocator_type &):FastHashMap(move(o)){}
	FastHashMap &operator=(FastHashMap o){
		swap(o);
		return *this;
	}
	FastHashMap &operator=(initializer_list<value_type> a){
		clear();
		insert(a);
		return *this;
	}

	iterator begin(){return head?iterator(head,__builtin_ctzll(head->live)):end();}
	const_iterator begin() const{return head?const_iterator(head,__builtin_ctzll(head->live)):end();}
	iterator end(){return {};}
	const_iterator end() const{return {};}
	const_iterator cbegin() const{return begin();}
	const_iterator cend() const{return end();}
	bool empty() const{return n==0;}
	size_t size() const{return n;}
	size_t max_size() const{return fixed?Limit:max_keys;}
	allocator_type get_allocator() const{return {};}
	Hash hash_function() const{return hash_fn;}
	Equal key_eq() const{return eq;}

	iterator find(const Key &key){return cursor(find_id(key));}
	const_iterator find(const Key &key) const{return cursor(find_id(key));}
	bool contains(const Key &key) const{return find_id(key)!=nil;}
	size_t count(const Key &key) const{return contains(key);}
	pair<iterator,iterator> equal_range(const Key &key){
		auto it=find(key);
		return {it,it==end()?it:std::next(it)};
	}
	pair<const_iterator,const_iterator> equal_range(const Key &key) const{
		auto it=find(key);
		return {it,it==end()?it:std::next(it)};
	}

	// 透明哈希和判等可传入不同类型的查询键，例如用 string_view 查 string。
	template<class K,class H=Hash,class E=Equal,class=Transparent<K,H,E>>
	iterator find(const K &key){
		return cursor(find_id(key));
	}
	template<class K,class H=Hash,class E=Equal,class=Transparent<K,H,E>>
	const_iterator find(const K &key) const{
		return cursor(find_id(key));
	}
	template<class K,class H=Hash,class E=Equal,class=Transparent<K,H,E>>
	bool contains(const K &key) const{
		return find_id(key)!=nil;
	}
	template<class K,class H=Hash,class E=Equal,class=Transparent<K,H,E>>
	size_t count(const K &key) const{
		return contains(key);
	}
	template<class K,class H=Hash,class E=Equal,class=Transparent<K,H,E>>
	pair<iterator,iterator> equal_range(const K &key){
		auto it=find(key);
		return {it,it==end()?it:std::next(it)};
	}
	template<class K,class H=Hash,class E=Equal,class=Transparent<K,H,E>>
	pair<const_iterator,const_iterator> equal_range(const K &key) const{
		auto it=find(key);
		return {it,it==end()?it:std::next(it)};
	}
	T &operator[](const Key &key){return put(key).first->second;}
	T &operator[](Key &&key){return put(move(key)).first->second;}
	T &at(const Key &key){
		auto it=find(key);
		if(it==end()) throw out_of_range("umap::at");
		return it->second;
	}
	const T &at(const Key &key) const{
		auto it=find(key);
		if(it==end()) throw out_of_range("umap::at");
		return it->second;
	}
	// 只查询，未命中时不插入。
	T get(const Key &key,T fallback=T{}) const{
		auto it=find(key);
		return it==end()?move(fallback):it->second;
	}

	template<class... Args>
	pair<iterator,bool> try_emplace(const Key &key,Args &&...args){
		return put(key,std::forward<Args>(args)...);
	}
	template<class... Args>
	pair<iterator,bool> try_emplace(Key &&key,Args &&...args){
		return put(move(key),std::forward<Args>(args)...);
	}
	template<class K,class... Args>
	iterator try_emplace(const_iterator,K &&key,Args &&...args){
		return try_emplace(std::forward<K>(key),std::forward<Args>(args)...).first;
	}
	template<class V>
	pair<iterator,bool> insert_or_assign(const Key &key,V &&x){
		auto r=put(key,std::forward<V>(x));
		if(!r.second) r.first->second=std::forward<V>(x);
		return r;
	}
	template<class V>
	pair<iterator,bool> insert_or_assign(Key &&key,V &&x){
		auto r=put(move(key),std::forward<V>(x));
		if(!r.second) r.first->second=std::forward<V>(x);
		return r;
	}
	template<class K,class V>
	iterator insert_or_assign(const_iterator,K &&key,V &&x){
		return insert_or_assign(std::forward<K>(key),std::forward<V>(x)).first;
	}
	pair<iterator,bool> insert(const value_type &v){return put(v.first,v.second);}
	pair<iterator,bool> insert(value_type &&v){return put(v.first,move(v.second));}
	template<class P,enable_if_t<is_constructible_v<value_type,P &&>,int> = 0>
	pair<iterator,bool> insert(P &&v){
		return insert(value_type(std::forward<P>(v)));
	}
	iterator insert(const_iterator,const value_type &v){return insert(v).first;}
	iterator insert(const_iterator,value_type &&v){return insert(move(v)).first;}
	template<class P,enable_if_t<is_constructible_v<value_type,P &&>,int> = 0>
	iterator insert(const_iterator,P &&v){
		return insert(std::forward<P>(v)).first;
	}
	template<class It>
	void insert(It l,It r){
		for(;l!=r;++l) insert(*l);
	}
	void insert(initializer_list<value_type> a){insert(a.begin(),a.end());}
	template<class Range>
	void insert_range(Range &&a){
		for(auto &&v:a) insert(std::forward<decltype(v)>(v));
	}
	template<class K,class V,enable_if_t<is_convertible_v<K &&,Key>,int> = 0>
	pair<iterator,bool> emplace(K &&k,V &&v){
		return try_emplace(std::forward<K>(k),std::forward<V>(v));
	}
	template<class... Args>
	pair<iterator,bool> emplace(Args &&...args){
		return insert(value_type(std::forward<Args>(args)...));
	}
	template<class... Args>
	iterator emplace_hint(const_iterator,Args &&...args){
		return emplace(std::forward<Args>(args)...).first;
	}

private:
	template<class K>
	size_t erase_key(const K &key){
		if(!n) return 0;
		Id i=locate(key,fingerprint(key)).index;
		if(i==nil) return 0;
		remove_at(i);
		return 1;
	}

public:
	size_t erase(const Key &key){return erase_key(key);}
	template<class K,class H=Hash,class E=Equal,class=Transparent<K,H,E>,
	    enable_if_t<!is_convertible_v<K,const_iterator>,int> = 0>
	size_t erase(const K &key){
		return erase_key(key);
	}
	iterator erase(const_iterator it){
		auto after=std::next(it);
		remove_at(locate(it->first,fingerprint(it->first)).index);
		return {after.g,after.pos};
	}
	iterator erase(iterator it){return erase(const_iterator(it));}
	iterator erase(const_iterator l,const_iterator r){
		while(l!=r) l=erase(l);
		return {r.g,r.pos};
	}
	template<class Pred>
	friend size_t erase_if(FastHashMap &a,Pred pred){
		size_t old=a.size();
		for(auto it=a.begin();it!=a.end();)
			if(pred(*it))
				it=a.erase(it);
			else
				++it;
		return old-a.size();
	}
	void clear() noexcept{
		if(!n) return;
		for(Group *g=head;g;g=g->next){
			if(g->live==~0ULL){
				g->spare=available;
				available=g;
			}
			g->destroy();
		}
		head=tail=nullptr;
		n=0;
		fill_n(slots.get(),bucket_count()/8,Line{});
	}

private:
	void swap_data(FastHashMap &o) noexcept{
		slots.swap(o.slots);
		pool.swap(o.pool);
		extra.swap(o.extra);
		groups.swap(o.groups);
		std::swap(head,o.head);
		std::swap(tail,o.tail);
		std::swap(available,o.available);
		std::swap(mask,o.mask);
		std::swap(primary,o.primary);
		std::swap(limit,o.limit);
		std::swap(n,o.n);
		std::swap(load,o.load);
	}

public:
	void swap(FastHashMap &o) noexcept(is_nothrow_swappable_v<Hash>&&is_nothrow_swappable_v<Equal>){
		using std::swap;
		swap(hash_fn,o.hash_fn);
		swap(eq,o.eq);
		swap_data(o);
	}
	friend void swap(FastHashMap &a,FastHashMap &b) noexcept(noexcept(a.swap(b))){a.swap(b);}
	friend bool operator==(const FastHashMap &a,const FastHashMap &b){
		if(a.size()!=b.size()) return false;
		for(const auto &v:a){
			auto it=b.find(v.first);
			if(it==b.end()||!(*it==v)) return false;
		}
		return true;
	}
	friend bool operator!=(const FastHashMap &a,const FastHashMap &b){return !(a==b);}

	// 复用标准库的节点句柄，常规插入、查询和删除不分配单独节点。
	node_type extract(const_iterator it){
		unordered_map<Key,T,Hash,Equal> tmp(1,hash_fn,eq);
		tmp.try_emplace(it->first,move(it.g->a[it.pos].item.second));
		erase(it);
		return tmp.extract(tmp.begin());
	}
	node_type extract(const Key &key){
		auto it=find(key);
		return it==end()?node_type{}:extract(it);
	}
	template<class K,class H=Hash,class E=Equal,class=Transparent<K,H,E>,
	    enable_if_t<!is_convertible_v<K,const_iterator>,int> = 0>
	node_type extract(const K &key){
		auto it=find(key);
		return it==end()?node_type{}:extract(it);
	}
	insert_return_type insert(node_type &&v){
		if(!v) return {end(),false,{}};
		auto r=put(move(v.key()),move(v.mapped()));
		if(r.second) v=node_type{};
		return {r.first,r.second,move(v)};
	}
	iterator insert(const_iterator,node_type &&v){
		if(!v) return end();
		auto r=put(move(v.key()),move(v.mapped()));
		if(r.second) v=node_type{};
		return r.first;
	}
	template<class Map>
	void merge(Map &&other){
		if((const void *)this==(const void *)addressof(other)) return;
		for(auto it=other.begin();it!=other.end();){
			if(put(it->first,move(it->second)).second)
				it=other.erase(it);
			else
				++it;
		}
	}

	// 桶号按探测起点定义，冲突项在同一段内；局部迭代过滤其他起点的项。
	template<bool ReadOnly>
	struct LocalCursor:Cursor<ReadOnly>{
		using Base=Cursor<ReadOnly>;
		const FastHashMap *owner=nullptr;
		Id home=0,index=0;
		LocalCursor()=default;
		LocalCursor(const FastHashMap *p,Id i):owner(p),home(i),index(i&~7U){seek();}
		template<bool B=ReadOnly,enable_if_t<B,int> = 0>
		LocalCursor(const LocalCursor<false> &o):Base(o),owner(o.owner),home(o.home),index(o.index){}
		void seek(){
			Id m=owner->bitmask();
			for(;;index=(index+1)&m){
				const auto &line=owner->slots[index>>3];
				Id tag=line.tag[index&7];
				if(!tag){
					this->g=nullptr;
					this->pos=0;
					return;
				}
				if((tag&m)==home){
					Id id=line.id[index&7];
					this->g=owner->group(id);
					this->pos=id&63;
					return;
				}
			}
		}
		LocalCursor &operator++(){
			index=(index+1)&owner->bitmask();
			seek();
			return *this;
		}
		LocalCursor operator++(int){
			auto old=*this;
			++*this;
			return old;
		}
	};

	using local_iterator=LocalCursor<false>;
	using const_local_iterator=LocalCursor<true>;
	local_iterator begin(size_t i){return n?local_iterator(this,Id(i)):end(i);}
	const_local_iterator begin(size_t i) const{return n?const_local_iterator(this,Id(i)):end(i);}
	local_iterator end(size_t){return {};}
	const_local_iterator end(size_t) const{return {};}
	const_local_iterator cbegin(size_t i) const{return begin(i);}
	const_local_iterator cend(size_t i) const{return end(i);}
	size_t bucket_count() const{return size_t(bitmask())+1;}
	size_t max_bucket_count() const{return fixed?fixed_cap:max_slots;}
	size_t bucket(const Key &key) const{return fingerprint(key)&bitmask();}
	size_t bucket_size(size_t i) const{return std::distance(begin(i),end(i));}
	float load_factor() const{return float(n)/bucket_count();}
	float max_load_factor() const{return load;}
	void max_load_factor(float f){
		if(!(f>0)) throw invalid_argument("umap load");
		if constexpr(fixed){
			if(double(f)*fixed_cap<Limit) throw length_error("FixedUMap load");
		}
		load=f;
		if(!fixed&&slots) limit=min<size_t>(threshold(bucket_count()),groups.size()*64);
	}
	void rehash(size_t buckets){prepare(n,buckets);}
	void reserve(size_t keys){
		if constexpr(fixed){
			if(keys>Limit) throw length_error("FixedUMap reserve");
		} else if(keys>limit)
			prepare(max<size_t>(keys,n),bucket_count());
	}
};

// 标准分配器和可转移的键值走分块表。特殊分配器、不可复制键或不可移动值沿用标准库节点。
template<class Key,class T,class Hash=hash<Key>,class Equal=equal_to<Key>,
    class Alloc=allocator<pair<const Key,T>>>
using umap=conditional_t<is_same_v<Alloc,allocator<pair<const Key,T>>>&&is_copy_constructible_v<Key> &&
                               is_move_constructible_v<T>,
    FastHashMap<Key,T,Hash,Equal>,unordered_map<Key,T,Hash,Equal,Alloc>>;

template<class Key,class T,size_t N,class Hash=hash<Key>,class Equal=equal_to<Key>>
using FixedUMap=FastHashMap<Key,T,Hash,Equal,N>;

#endif
