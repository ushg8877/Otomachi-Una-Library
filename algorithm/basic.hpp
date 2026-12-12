#pragma once
// 0-based 网格。Grid<char> g; g.read(h,w); auto d=g.grid_bfs({r,c});
// Grid<long long> a; a.read(h,w); auto ps=a.prefix_sum_2d(); ps.query_rect(r1,c1,r2,c2);
// 所有矩形为半开区间 [r1,r2) × [c1,c2)。前缀、差分均是调用当时网格的独立快照。
template<class T>
struct Grid{
	using Cell=pair<int,int>;
	int h=0,w=0;
	vector<vector<T>> a;
	Grid()=default;

	Grid(int rows,int cols,T value=T{}):h(rows),w(cols),a(h,vector<T>(w,value)){}

	void read(int rows,int cols,istream &input=cin){
		*this=Grid(rows,cols);
		for(auto &row:a)
			for(int c=0;c<w;++c){
				T value;
				input>>value;
				row[c]=value;
			}
	}

	bool in(int r,int c) const{return 0<=r&&r<h&&0<=c&&c<w;}

	template<class Visit>
	void each_neighbor(int r,int c,int dirs,Visit &&visit) const{
		assert(dirs==4||dirs==8);
		if(dirs==4&&in(r,c)){
			if(r) visit(r-1,c);
			if(c+1<w) visit(r,c+1);
			if(r+1<h) visit(r+1,c);
			if(c) visit(r,c-1);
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
		for(int j=0;j<w;j+=block)
			for(int r=0;r<h;++r)
				for(int c=j;c<min(j+block,w);++c) rotated.a[c][h-1-r]=move(a[r][c]);
		*this=move(rotated);
	}

	void flip_h(){
		for(auto &row:a) reverse(row.begin(),row.end());
	} // 左右镜像

	void flip_v(){reverse(a.begin(),a.end());} // 上下镜像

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
