////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/number-theory/stern-brocot.cpp
//
////////////////////////////////////////////////////////////////
struct SBT{
	// 最终边界 {p,q}。{-1,0} 和 {1,0} 分别表示没有下界和上界候选。
	pair<ll,ll> l,r;

private:
	ll M=0,lo=0,hi=0,k=0,cap=0;
	int phase=-1,dir=0;
	bool stop=true;
	Rat cur;

	pair<ll,ll> at(ll v) const{
		auto a=dir<0?l:r,b=dir<0?r:l;
		return {a.first+v*b.first,a.second+v*b.second};
	}

	void next(){
		// 左右界的行列式为 1，因此每次询问的分数都已约分。
		if(phase==0){
			if(l.first>M-r.first||l.second>M-r.second){
				stop=true;
				return;
			}
			cur.p=l.first+r.first;
			cur.q=l.second+r.second;
		} else{
			auto [p,q]=at(k);
			cur.p=p;
			cur.q=q;
		}
	}

	void split(){
		if(hi-lo>1){
			k=lo+(hi-lo)/2;
			next();
			return;
		}
		auto a=at(lo);
		// hi=lo+1，后一端直接加上不变的界。
		auto step=dir<0?r:l;
		auto b=make_pair(a.first+step.first,a.second+step.second);
		if(dir<0)
			l=a,r=b;
		else
			r=a,l=b;
		phase=0;
		next();
	}

public:
	// 在 0<=p<=M、1<=q<=M 内搜索，清空此前状态。
	// 询问次数和本地耗时均为 O(log(M+1))，额外空间 O(1)。
	void setM(ll m){
		assert(m>=1);
		M=m;
		l={0,1};
		r={1,0};
		phase=-1;
		stop=false;
		cur=Rat();
	}

	bool done() const{return stop;}

	// 返回真表示找到答案 l==r，否则最终答案由 l 和 r 夹住。
	bool found() const{return stop&&M&&l==r;}

	Rat ask() const{
		assert(!stop);
		return cur;
	}

	// 单调比较器返回 -1 / 0 / 1。例：s.search(100,[&](Rat x){return (x>v)-(x<v);});
	template<class Compare>
	bool search(ll m,Compare &&compare){
		setM(m);
		while(!done()) tell(compare(ask()));
		return found();
	}

	// 反馈上次 ask() 的比较结果。-1 表示偏小，0 表示相等，1 表示偏大。
	// 反馈结果必须关于所询问的分数单调。
	void tell(int res){
		assert(!stop&&-1<=res&&res<=1);
		if(!res){
			l=r={cur.p,cur.q};
			stop=true;
			return;
		}
		if(phase==-1){
			if(res>0){
				l={-1,0};
				r={0,1};
				stop=true;
				return;
			}
			phase=0;
			next();
			return;
		}
		if(phase==0){
			dir=res;
			auto a=dir<0?l:r,b=dir<0?r:l;
			// 除初始区间外，相邻两界总在 1 的同一侧。
			if(b.first==b.second)
				cap=M-max(a.first,a.second); // b=1/1
			else if(b.first>b.second)
				cap=(M-a.first)/b.first;
			else
				cap=(M-a.second)/b.second;
			lo=k=1;
			phase=1;
		} else if(res==dir)
			lo=k;
		else{
			hi=k;
			phase=2;
		}
		if(phase==2){
			split();
			return;
		}
		if(lo==cap){
			if(dir<0)
				l=at(lo);
			else
				r=at(lo);
			stop=true;
			return;
		}
		k=lo>cap/2?cap:lo*2;
		next();
	}
};

// 先粘贴 math/rational.cpp。
