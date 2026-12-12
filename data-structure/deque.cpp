#ifndef OTOMACHI_DATA_STRUCTURE_DEQUE_CPP
#define OTOMACHI_DATA_STRUCTURE_DEQUE_CPP

////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/data-structure/deque.cpp
//
////////////////////////////////////////////////////////////////
template<typename T,int Base=0>
struct Deque{
	static_assert(Base==0||Base==1);

private:
	vector<T> a;
	int l=0,n=0;

	int id(int i) const{
		size_t p=(size_t)l+i;
		return p<a.size()?p:p-a.size();
	}

	void rebuild(int m){
		int k=min(n,capacity()-l);
		vector<T> b;
		if constexpr(is_trivial_v<T>||!is_nothrow_move_constructible_v<T>){
			b.resize(m);
			move(a.begin()+l,a.begin()+l+k,b.begin());
			move(a.begin(),a.begin()+n-k,b.begin()+k);
		} else{
			// 直接移动构造有效元素，只对剩下的空位做默认构造。
			b.reserve(m);
			for(int i=0;i<k;++i) b.push_back(move(a[l+i]));
			for(int i=0;i<n-k;++i) b.push_back(move(a[i]));
			b.resize(m);
		}
		a.swap(b);
		l=0;
	}

	void grow(){
		if(n<capacity()) return;
		assert(n<INT_MAX);
		reserve((int)min(1ll*n+n/2+1,(long long)INT_MAX));
	}

	void erase(int i){
		if constexpr(!is_trivially_destructible_v<T>){
			T x{};
			std::swap(a[i],x);
		}
	}

public:
	Deque()=default;

	// 构造空队列，预留 m 个位置。
	explicit Deque(int m){set(m);}

	Deque(const Deque &)=default;

	Deque(Deque &&b) noexcept:a(move(b.a)),l(b.l),n(b.n){b.l=b.n=0;}

	Deque &operator=(Deque b) noexcept{
		swap(b);
		return *this;
	}

	void swap(Deque &b) noexcept{
		a.swap(b.a);
		std::swap(l,b.l);
		std::swap(n,b.n);
	}

	// 清空并预留恰好 m 个位置，set() 释放存储。
	void set(int m=0){
		assert(m>=0);
		if constexpr(is_trivial_v<T>){
			if(m==capacity()){
				l=n=0;
				return;
			}
		}
		vector<T>(m).swap(a);
		l=n=0;
	}

	int size() const{return n;}

	int capacity() const{return a.size();}

	bool empty() const{return n==0;}

	// 保留原有元素，容量不足时扩容至 m，耗时 O(m)。
	void reserve(int m){
		assert(m>=0);
		if(m>capacity()) rebuild(m);
	}

	// 保留元素顺序并回收空余位置，耗时 O(原容量)。
	void shrink(){
		if(n<capacity()) rebuild(n);
	}

	// 清空并保留容量，平凡类型无需逐个析构。
	void clear(){
		if constexpr(!is_trivially_destructible_v<T>)
			while(n) pop_back();
		l=n=0;
	}

	// 下标从 Base 开始，随机访问 O(1)。
	decltype(auto) operator[](int i){
		assert(Base<=i&&i-Base<n);
		return a[id(i-Base)];
	}

	decltype(auto) operator[](int i) const{
		assert(Base<=i&&i-Base<n);
		return a[id(i-Base)];
	}

	decltype(auto) front(){return (*this)[Base];}

	decltype(auto) front() const{return (*this)[Base];}

	decltype(auto) back(){return (*this)[n-1+Base];}

	decltype(auto) back() const{return (*this)[n-1+Base];}

	// 均摊 O(1)，按值传参支持 q.push_back(q.front())。
	void push_back(T x){
		grow();
		a[id(n)]=move(x);
		n++;
	}

	template<class... Args>
	decltype(auto) emplace_back(Args &&...args){
		push_back(T(std::forward<Args>(args)...));
		return back();
	}

	template<class... Args>
	decltype(auto) emplace_front(Args &&...args){
		push_front(T(std::forward<Args>(args)...));
		return front();
	}

	void push_front(T x){
		grow();
		int p=l?l-1:capacity()-1;
		a[p]=move(x);
		l=p;
		n++;
	}

	// O(1) 释放弹出元素占用的资源，保留队列容量。
	void pop_front(){
		assert(n);
		erase(l);
		if(++l==capacity()) l=0;
		if(!--n) l=0;
	}

	void pop_back(){
		assert(n);
		erase(id(n-1));
		if(!--n) l=0;
	}

	// 按队列顺序复制元素，耗时 O(size())，要求 T 可复制。
	vector<T> to_vector() const{
		vector<T> b;
		b.reserve(n);
		int k=min(n,capacity()-l);
		b.insert(b.end(),a.begin()+l,a.begin()+l+k);
		b.insert(b.end(),a.begin(),a.begin()+n-k);
		return b;
	}
};

// 模板结束 data-structure/deque.cpp
/////////////////////////
// T 需支持默认构造和移动操作。
// 扩容后原有引用失效，弹出元素时不缩容。

#endif
