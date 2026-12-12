#include "basic/fast-io.cpp"
#if __has_include("sequence/basic.hpp")
#include "sequence/stats-window.hpp"
#include "sequence/dp.hpp"
#include "sequence/string.hpp"
#include "sequence/lcs.cpp"
#include "sequence/lis.cpp"
#include "sequence/inversion-count.cpp"
#include "sequence/bit.hpp"
#else
#include "generic/seq-base.hpp"
#include "generic/seq-dp.hpp"
#include "generic/seq-string.hpp"
#include "algorithm/lcs.cpp"
#include "algorithm/lis.cpp"
#include "algorithm/inversion-count.cpp"
#include "generic/seq-bit.hpp"
#endif
#include "algorithm/grid.cpp"
#include "geometry/point.cpp"
#include "geometry/basic.cpp"
#include "geometry/closest-pair.cpp"
#include "gen/gen.cpp"

template<class F>
void measure(const char *name,F run){
	auto start=chrono::steady_clock::now();
	auto answer=run();
	auto stop=chrono::steady_clock::now();
	cout<<name<<' '<<chrono::duration<double,milli>(stop-start).count()<<' '<<answer<<'\n';
}

template<class Range>
ull checksum(const Range &a){
	ull h=0;
	for(auto x:a) h=h*1000003+x;
	return h;
}

int main(){
	mt19937 rng(8128);
	vector<int> a(300000);
	for(int &x:a) x=int(rng());
	cp::Sequence<int> s(a);
	measure("compress",[&]{
		auto [r,d]=s.compress();
		return checksum(r)^checksum(d);
	});
	measure("mode",[&]{return *s.mode();});
	measure("distinct",[&]{return s.count_distinct();});
	measure("inversions",[&]{return s.inversions();});
	measure("smaller",[&]{return checksum(s.prev_smaller());});
	measure("window",[&]{return checksum(s.sliding_min(250));});
	measure("lis",[&]{return checksum(s.lis().indices);});
	measure("lis_length",[&]{return lis_length(a);});
	measure("inv_count",[&]{return inv_count(a);});
	measure("max_xor",[&]{return *cp::seq::max_xor_pair(a);});
	sort(a.begin(),a.end());
	measure("lis_sorted",[&]{return cp::seq::lis(a).length;});

	string text(400000,'a');
	for(char &c:text) c+=rng()%4;
	measure("suffix",[&]{
		auto sa=cp::seq::suffix_array(text);
		return checksum(sa.sa)+checksum(sa.height);
	});
	string periodic(400000,'a');
	for(int i=0;i<int(periodic.size());++i) periodic[i]+=i%5;
	measure("suffix_periodic",[&]{return checksum(cp::seq::suffix_array(periodic).sa);});
	auto x=text.substr(0,6000),y=text.substr(20000,6000);
	measure("lcs_path",[&]{return checksum(cp::seq::lcs(x,y).left);});
	measure("edit",[&]{return cp::seq::edit_distance(x,y);});
	measure("lcs_length",[&]{return LCS(text.substr(0,40000),text.substr(50000,40000));});
	vector<Point<int>> pts(150000);
	for(auto &p:pts) p={int(rng()%100000000)-50000000,int(rng()%100000000)-50000000};
	measure("polar",[&]{return checksum(arg_sort(pts));});
	measure("closest",[&]{
		auto [i,j]=closest_pair(pts);
		return dist2(pts[i]-pts[j]);
	});
	Grid<int> grid(1600,1600,0);
	for(auto &row:grid.a)
		for(auto &v:row) v=rng()%7==0;
	grid.a[0][0]=0;
	measure("grid_bfs",[&]{
		auto d=grid.grid_bfs({0,0},1);
		ull h=0;
		for(auto &row:d) h+=checksum(row);
		return h;
	});
	measure("rotate",[&]{
		grid.rotate90();
		return checksum(grid.a[100]);
	});
	measure("sample",[&]{return checksum(Random(97).sample(300000,1ULL<<50));});

	// 与 QOJ 的读写测试使用同样的规模和整数范围。文件生成及输出校验均不计时。
	constexpr int n=10000000;
	FILE *f=fopen("numbers.txt","rb");
	if(!f) return 1;
	measure("read",[&]{
		Reader rd(f);
		ll sum=0;
		int count;
		if(!rd.read(count)||count!=n) abort();
		for(int i=0,v;i<n;++i){
			if(!rd.read(v)) abort();
			sum+=v;
		}
		return sum;
	});
	fclose(f);
	f=fopen("out.txt","wb");
	if(!f) return 1;
	measure("write",[&]{
		Writer wr(f);
		for(int i=0;i<n;++i) wr<<(100000000+i)<<(i+1==n?'\n':' ');
		wr.flush();
		if(fflush(f)) abort();
		return ftell(f);
	});
	fclose(f);
}
