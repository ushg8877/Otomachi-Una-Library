#ifndef OTOMACHI_DATA_STRUCTURE_STATIC_LISTS_CPP
#define OTOMACHI_DATA_STRUCTURE_STATIC_LISTS_CPP

////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/data-structure/static-lists.cpp
//
////////////////////////////////////////////////////////////////
// StaticLists<int> a(n,m); a[u].push_back(v); a.build(); for(auto &x:a[u]) ++x;
// 组号从 Base 开始，组内下标从 Offset 开始。build 保持插入顺序，之后每组都是连续数组。
// 已知各组长度时用 StaticLists<int> a(lengths)，可交错填各组，恰好填满后 build。
template<class T,int Base=1,int Offset=0>
struct StaticLists{
	static_assert((Base==0||Base==1)&&(Offset==0||Offset==1));

private:
	enum Stage{Collect,Direct,Ready};
	Stage stage=Collect;
	vector<int> pos;
	unique_ptr<int[]> work;
	T *buf=nullptr;
	int cap=0,used=0;

	// 预留未构造的连续空间，元素不必有默认构造函数。
	static T *alloc(int n){return n?allocator<T>{}.allocate(n):nullptr;}
	void release(){
		if(!buf) return;
		if constexpr(!is_trivially_destructible_v<T>){
			if(stage==Direct){
				for(int i=0;i<size();++i) destroy(buf+pos[i],buf+work[i]);
			} else
				destroy_n(buf,used);
		}
		allocator<T>{}.deallocate(buf,cap);
	}

	template<class List>
	struct View{
		using E=conditional_t<is_const_v<List>,const T,T>;
		List *a;
		int i;
		E *begin() const{
			assert(a->stage==Ready);
			return a->buf+a->pos[i];
		}
		E *end() const{
			assert(a->stage==Ready);
			return a->buf+a->pos[i+1];
		}
		E *data() const{return begin();}
		int size() const{
			assert(a->stage==Ready);
			return a->pos[i+1]-a->pos[i];
		}
		bool empty() const{return !size();}
		E &operator[](int j) const{
			assert(j>=Offset&&j-Offset<size());
			return begin()[j-Offset];
		}
		E &front() const{return (*this)[Offset];}
		E &back() const{return (*this)[Offset+size()-1];}
	};

	struct Row:View<StaticLists>{
		template<class... A>
		T &emplace_back(A &&...args) const{
			auto &a=*this->a;
			int i=this->i;
			if(a.stage==Ready) throw logic_error("StaticLists: already built");
			if(a.used==a.cap) throw length_error("StaticLists: full");
			int p=a.stage==Direct?a.work[i]:a.used;
			if(a.stage==Direct&&p==a.pos[i+1]) throw length_error("StaticLists: row full");
			::new((void *)(a.buf+p)) T(forward<A>(args)...);
			if(a.stage==Direct)
				++a.work[i];
			else{
				a.work[p]=i;
				++a.pos[i];
			}
			++a.used;
			return a.buf[p];
		}
		void push_back(const T &x) const{emplace_back(x);}
		void push_back(T &&x) const{emplace_back(move(x));}
	};

public:
	// 共 n 组，最多 m 项。收集时 work 存每项的组号。
	StaticLists(int n,int m):cap(m){
		if(n<0||m<0) throw length_error("StaticLists");
		pos.resize(size_t(n)+1);
		work.reset(new int[m]);
		buf=alloc(m);
	}
	// 长度数组不补占位。直接在最终位置构造，work 只存 n 个写指针。
	explicit StaticLists(const vector<int> &lengths):stage(Direct){
		if(lengths.size()>INT_MAX) throw length_error("StaticLists");
		pos.resize(lengths.size()+1);
		work.reset(new int[lengths.size()]);
		for(int i=0;i<size();++i){
			if(lengths[i]<0||lengths[i]>INT_MAX-cap) throw length_error("StaticLists");
			work[i]=cap;
			pos[i+1]=cap+=lengths[i];
		}
		buf=alloc(cap);
	}
	~StaticLists(){release();}
	StaticLists(StaticLists &&b) noexcept{ *this=move(b);}
	StaticLists &operator=(StaticLists &&b) noexcept{
		swap(stage,b.stage);
		pos.swap(b.pos);
		work.swap(b.work);
		swap(buf,b.buf);
		swap(cap,b.cap);
		swap(used,b.used);
		return *this;
	}

	int size() const{return pos.empty()?0:int(pos.size()-1);}
	int total() const{return used;}
	auto operator[](int i){
		assert(i>=Base&&i-Base<size());
		return Row{{this,i-Base}};
	}
	auto operator[](int i) const{
		assert(i>=Base&&i-Base<size());
		return View<const StaticLists>{this,i-Base};
	}

	// 收集模式用一次稳定计数排序。倒序填入，组尾恰好变为组首。
	// 建好后只留 n+1 个 int 和 used 个 T。建表前取得的引用不再有效。
	void build(){
		if(stage==Ready) return;
		if(stage==Direct){
			if(used!=cap) throw length_error("StaticLists: incomplete");
		} else{
			T *out=alloc(used);
			partial_sum(pos.begin(),pos.end(),pos.begin());
			int j=used;
			try{
				while(j){
					int &p=pos[work[j-1]];
					::new((void *)(out+p-1)) T(move_if_noexcept(buf[j-1]));
					--p;
					--j;
				}
			} catch(...){
				while(j<used) destroy_at(out+pos[work[j++]]++);
				allocator<T>{}.deallocate(out,used);
				for(int i=size();i>0;--i) pos[i]-=pos[i-1];
				throw;
			}
			release();
			buf=out;
			cap=used;
		}
		work.reset();
		stage=Ready;
	}
};

#endif
