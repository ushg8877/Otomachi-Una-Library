// 已内嵌 algorithm/basic.hpp

#ifndef OTOMACHI_ALGORITHM_BASIC_HPP
#define OTOMACHI_ALGORITHM_BASIC_HPP

// Grid<char> g; g.read(h,w); auto d=g.grid_bfs({r,c});
// Grid<T,Base=0> 的行、列从 Base 开始。Grid<int,1> a(h,w) 直接用 a.a[1][1] 访问左上角。
// 格子数组和距离矩阵均为 (h+Base) × (w+Base)，读入和翻转不访问占位行列。
// Grid<long long> a; a.read(h,w); auto ps=a.prefix_sum_2d(); ps.query_rect(r1,c1,r2,c2);
// 所有矩形为半开区间 [r1,r2) × [c1,c2)。前缀、差分均是调用当时网格的独立快照。
template<class T,int Base=0>
struct Grid{
	static_assert(Base==0||Base==1);
	static constexpr int base=Base;
	using Cell=pair<int,int>;
	int h=0,w=0;
	vector<vector<T>> a;
	Grid():Grid(0,0){}

	Grid(int rows,int cols,T value=T{}):h(rows),w(cols){
		assert(0<=h&&h<INT_MAX-base&&0<=w&&w<INT_MAX-base);
		a.assign(h+base,vector<T>(w+base,value));
	}

	void read(int rows,int cols,istream &input=cin){
		*this=Grid(rows,cols);
		for(int r=base;r<h+base;++r)
			for(int c=base;c<w+base;++c){
				T value;
				input>>value;
				a[r][c]=value;
			}
	}

	bool in(int r,int c) const{return base<=r&&r<h+base&&base<=c&&c<w+base;}

	template<class Visit>
	void each_neighbor(int r,int c,int dirs,Visit &&visit) const{
		assert(dirs==4||dirs==8);
		if(dirs==4&&in(r,c)){
			if(r>base) visit(r-1,c);
			if(c+1<w+base) visit(r,c+1);
			if(r+1<h+base) visit(r+1,c);
			if(c>base) visit(r,c-1);
			return;
		}
		const int dr[]={-1,0,1,0,-1,-1,1,1},dc[]={0,1,0,-1,-1,1,-1,1};
		for(int i=0;i<dirs;++i)
			if(in(r+dr[i],c+dc[i])) visit(r+dr[i],c+dc[i]);
	}

	vector<Cell> adj4(int r,int c) const{
		vector<Cell> res;
		res.reserve(4);
		each_neighbor(r,c,4,[&](int i,int j){res.emplace_back(i,j);});
		return res;
	}

	vector<Cell> adj8(int r,int c) const{
		vector<Cell> res;
		res.reserve(8);
		each_neighbor(r,c,8,[&](int i,int j){res.emplace_back(i,j);});
		return res;
	}

	void rotate90(){
		Grid rotated(w,h);
		// 按小块转置，限制同时写入的目标行数。
		constexpr int block=32;
		for(int j=base;j<w+base;){
			int end=j+min(block,w+base-j);
			for(int r=base;r<h+base;++r)
				for(int c=j;c<end;++c) rotated.a[c][base+h-1-(r-base)]=move(a[r][c]);
			j=end;
		}
		*this=move(rotated);
	}

	void flip_h(){
		for(int r=base;r<h+base;++r) reverse(a[r].begin()+base,a[r].end());
	} // 左右镜像

	void flip_v(){reverse(a.begin()+base,a.end());} // 上下镜像

	// 扩展 algorithm/grid-prefix.hpp
	template<class S>
	struct Prefix;
	template<class S=conditional_t<is_integral_v<T>,long long,T>>
	Prefix<S> prefix_sum_2d() const;
	template<class S>
	struct Diff;
	template<class S=conditional_t<is_integral_v<T>,long long,T>>
	Diff<S> diff_2d() const;

	// 扩展 algorithm/grid-bfs.hpp
	vector<vector<int>> multi_bfs(const vector<Cell> &sources,T wall=T('#')) const;
	template<class Passable>
	vector<vector<int>> bfs_if(const vector<Cell> &sources,Passable &&passable,int dirs=4) const;
	template<class Cost>
	vector<vector<int>> bfs01(Cell start,Cost &&cost,int dirs=4) const;
	vector<vector<int>> grid_bfs(Cell start,T wall=T('#')) const;
	// 扩展结束
};

#endif

#ifndef OTOMACHI_ALGORITHM_GRID_PREFIX_HPP
#define OTOMACHI_ALGORITHM_GRID_PREFIX_HPP

template<class T,int Base>
template<class S>
struct Grid<T,Base>::Prefix{
	vector<vector<S>> p;

	S query_rect(int r1,int c1,int r2,int c2) const{
		assert(base<=r1&&r1<=r2&&r2<(int)p.size()&&base<=c1&&c1<=c2&&c2<(int)p[0].size());
		return p[r2][c2]-p[r1][c2]-p[r2][c1]+p[r1][c1];
	}
};

// 默认整型网格以 long long 累加。需要更宽时用 g.prefix_sum_2d<__int128>()。
template<class T,int Base>
template<class S>
auto Grid<T,Base>::prefix_sum_2d() const -> Prefix<S>{
	Prefix<S> res{vector<vector<S>>(h+base+1,vector<S>(w+base+1))};
	for(int r=base;r<h+base;++r){
		S row{};
		for(int c=base;c<w+base;++c){
			row+=S(a[r][c]);
			res.p[r+1][c+1]=row+res.p[r][c+1];
		}
	}
	return res;
}

template<class T,int Base>
template<class S>
struct Grid<T,Base>::Diff{
	int h,w;
	vector<vector<S>> d;

	void add_rect(int r1,int c1,int r2,int c2,S x){
		assert(base<=r1&&r1<=r2&&r2<=h+base&&base<=c1&&c1<=c2&&c2<=w+base);
		if(r1==r2||c1==c2) return;
		d[r1][c1]+=x;
		d[r2][c1]-=x;
		d[r1][c2]-=x;
		d[r2][c2]+=x;
	}

	// 恢复当前网格，可重复调用，随后还能继续加矩形。
	vector<vector<S>> values() const{
		vector<vector<S>> out(h+base,vector<S>(w+base));
		for(int r=base;r<h+base;++r){
			S row{};
			for(int c=base;c<w+base;++c){
				row+=d[r][c];
				out[r][c]=r>base?row+out[r-1][c]:row;
			}
		}
		return out;
	}
};

template<class T,int Base>
template<class S>
auto Grid<T,Base>::diff_2d() const -> Diff<S>{
	Diff<S> res{h,w,vector<vector<S>>(h+base+1,vector<S>(w+base+1))};
	for(int r=base;r<h+base;++r)
		for(int c=base;c<w+base;++c) res.add_rect(r,c,r+1,c+1,S(a[r][c]));
	return res;
}

#endif
