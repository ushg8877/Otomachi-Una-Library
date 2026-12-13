#ifndef OTOMACHI_DATA_STRUCTURE_ADJ_LIST_CPP
#define OTOMACHI_DATA_STRUCTURE_ADJ_LIST_CPP

////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/data-structure/adj-list.cpp
//
////////////////////////////////////////////////////////////////
// AdjList<int> a(n,m); a[u].push_back(v); for(auto &x:a[u]) ++x;
// n 组共用 m 个位置，默认从 1 编号，头插倒序。AdjList<int,0,true> 从 0 编号，按插入顺序遍历。
// 插完后 auto b=move(a).pack(); 每组连续，b[u][j] 常数时间读写，可直接 sort(b[u].begin(),b[u].end())。
// 行内默认从 0 开始。auto b=move(a).pack<1>(); 则从 1 开始，外层组号不变。
template<class T,int Base=1,bool Ordered=false>
struct AdjList{
	static_assert(Base==0||Base==1);

private:
	// 一次分配，按插入顺序构造，bool 也能取到真引用。
	struct Release{
		int limit=0,used=0;
		void operator()(T *p) const{
			destroy_n(p,used);
			allocator<T>().deallocate(p,limit);
		}
	};
	using Buffer=unique_ptr<T[],Release>;

	vector<int> head;
	unique_ptr<int[]> nxt;
	Buffer data;

	template<class List>
	struct View{
		List *a;
		int i;

		struct Iterator{
			List *a;
			int p,last;
			conditional_t<is_const_v<List>,const T,T> &operator*() const{return a->data[p];}
			Iterator &operator++(){
				if constexpr(Ordered)
					p=p==last?-1:a->nxt[p];
				else
					p=a->nxt[p];
				return *this;
			}
			bool operator!=(const Iterator &b) const{return p!=b.p;}
		};

		Iterator begin() const{
			int p=a->head[i];
			if constexpr(Ordered)
				if(p>=0) return {a,a->nxt[p],p};
			return {a,p,-1};
		}
		Iterator end() const{return {a,-1,-1};}
		bool empty() const{return a->head[i]<0;}
	};

	struct Row:View<AdjList>{
		template<class... A>
		T &emplace_back(A &&...args) const{
			auto &a=*this->a;
			auto &pool=a.data.get_deleter();
			int p=pool.used;
			if(p==pool.limit) throw length_error("AdjList");
			::new(a.data.get()+p) T(forward<A>(args)...);
			++pool.used;
			int &h=a.head[this->i];
			// 要求顺序时存环尾，首元是尾的后继，无需额外保存尾指针。
			if constexpr(Ordered)
				a.nxt[p]=h<0?p:exchange(a.nxt[h],p);
			else
				a.nxt[p]=h;
			h=p;
			return a.data[p];
		}
		void push_back(const T &x) const{emplace_back(x);}
		void push_back(T &&x) const{emplace_back(move(x));}
	};

public:
	// 只为每组分配一个 int。元素与后继分开存，避免对齐填充。
	AdjList(int n,int m){
		assert(n>=0&&m>=0);
		head.assign(size_t(n)+1,-1);
		nxt.reset(new int[m]);
		data=Buffer(allocator<T>().allocate(m),Release{m,0});
	}
	int size() const{return int(head.size()-1);}
	int total() const{return data.get_deleter().used;}
	void clear(){
		fill(head.begin(),head.end(),-1);
		destroy_n(data.get(),total());
		data.get_deleter().used=0;
	}
	auto operator[](int u){
		assert(Base<=u&&u-Base<size());
		return Row{{this,u-Base}};
	}
	auto operator[](int u) const{
		assert(Base<=u&&u-Base<size());
		return View<const AdjList>{this,u-Base};
	}

	template<int Offset>
	struct PackedBase{
		static_assert(Offset==0||Offset==1);
		template<class U>
		struct Range{
			U *p;
			int n;
			U *begin() const{return p;}
			U *end() const{return p+n;}
			U *data() const{return p;}
			int size() const{return n;}
			bool empty() const{return !n;}
			U &front() const{return (*this)[Offset];}
			U &back() const{return (*this)[n-1+Offset];}
			U &operator[](int j) const{
				assert(Offset<=j&&j-Offset<n);
				return p[j-Offset];
			}
		};

		vector<int> head;
		Buffer data;
		int size() const{return int(head.size()-1);}
		int total() const{return head.back();}
		auto operator[](int u){
			assert(Base<=u&&u-Base<size());
			int i=u-Base;
			return Range<T>{data.get()+head[i],head[i+1]-head[i]};
		}
		auto operator[](int u) const{
			assert(Base<=u&&u-Base<size());
			int i=u-Base;
			return Range<const T>{data.get()+head[i],head[i+1]-head[i]};
		}
	};
	using Packed=PackedBase<0>;

	// O(n+total()) 原地转为压缩行存储，保持当前遍历顺序。原表及其引用失效。
	template<int Offset=0>
	PackedBase<Offset> pack()&&{
		int k=0;
		for(int i=0;i<size();++i){
			int p=exchange(head[i],k);
			if constexpr(Ordered)
				if(p>=0) p=exchange(nxt[p],-1);
			while(p>=0) p=exchange(nxt[p],k++);
		}
		head.back()=k;
		// 后继数组现在记录每个元素的目标位置，沿置换环依次归位。
		for(int i=0;i<k;++i)
			while(nxt[i]!=i){
				int j=nxt[i];
				swap(data[i],data[j]);
				swap(nxt[i],nxt[j]);
			}
		nxt.reset();
		return {move(head),move(data)};
	}
};

#endif
