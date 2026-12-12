#ifndef OTOMACHI_BASIC_FAST_IO_CPP
#define OTOMACHI_BASIC_FAST_IO_CPP

////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/basic/fast-io.cpp
//
////////////////////////////////////////////////////////////////
// 也为 cin 和 cout 提供有符号、无符号 128 位整数的读写。
using lll=__int128;

struct Reader{
	FILE *f=stdin;
	vector<char> buf;
	size_t p=0,n=0;
	bool ok=true;

	Reader(FILE *file=stdin,size_t sz=1<<16){set(file,sz);}

	void set(FILE *_f=stdin,size_t sz=1<<16){
		assert(_f&&sz);
		f=_f;
		buf.resize(sz);
		p=n=0;
		ok=true;
	}

	int get(){
		if(p==n){
			n=fread(buf.data(),1,buf.size(),f);
			p=0;
			if(!n) return EOF;
		}
		return (unsigned char)buf[p++];
	}

	int next(){
		int c;
		do{
			c=get();
		} while(c!=EOF&&c<=32);
		return c;
	}

	// 读入值须在 T 的范围内。到达文件末尾时返回 false，流转为假。
	template<typename T>
	bool read(T &x){
		int c=next();
		if(c==EOF) return ok=false;
		bool neg=c=='-';
		if(neg||c=='+') c=get();
		if(c<'0'||c>'9') return ok=false;
		// 先按无符号数累积，以便读入最小负数。
		using U=conditional_t<(sizeof(T)>8),__uint128_t,unsigned long long>;
		U v=0;
#if defined(__BYTE_ORDER__) && __BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__
		// 首字符已经读出。在缓冲区内一次识别八位十进制数，跨块时回到逐字节读法。
		if(n-p>=7){
			ull z;
			memcpy(&z,buf.data()+p-1,8);
			if(!(((z+0x4646464646464646ULL)|(z-0x3030303030303030ULL))&0x8080808080808080ULL)){
				z-=0x3030303030303030ULL;
				z=(z*10+(z>>8))&0x00ff00ff00ff00ffULL;
				z=(z*100+(z>>16))&0x0000ffff0000ffffULL;
				v=unsigned(z)*10000+(z>>32);
				p+=7;
				c=get();
			}
		}
#endif
		while(unsigned(c-'0')<10){
			v=v*10+c-'0';
			c=get();
		}
		x=neg?T(U(0)-v):T(v);
		return ok=true;
	}

	bool read(char &x){
		int c=next();
		if(c==EOF) return ok=false;
		x=c;
		return ok=true;
	}

	bool read(string &s){
		s.clear();
		int c=next();
		if(c==EOF) return ok=false;
		// 同一块内的字符一次追加，读到块尾后再续读。
		for(;;){
			size_t start=p-1;
			while(p<n&&(unsigned char)buf[p]>32) ++p;
			s.append(buf.data()+start,p-start);
			if(p<n){
				++p;
				break;
			}
			c=get();
			if(c<=32) break;
		}
		return ok=true;
	}

	template<typename T>
	Reader &operator>>(T &x){
		if(ok) read(x);
		return *this;
	}

	template<class T>
	bool read(vector<T> &a){
		if constexpr(is_same_v<T,bool>){
			for(auto bit:a){
				bool x;
				if(!read(x)) return false;
				bit=x;
			}
		} else
			for(auto &x:a)
				if(!read(x)) return false;
		return ok=true;
	}

	explicit operator bool() const{return ok;}
} input;

struct Writer{
	FILE *f=stdout;
	vector<char> buf;
	size_t p=0;

	Writer(FILE *file=stdout,size_t sz=1<<16){set(file,sz);}

	Writer(const Writer &)=delete;
	Writer &operator=(const Writer &)=delete;

	// 交互题读入前依次调用 output.flush() 和 fflush(stdout)。
	void flush(){
		if(p){
			fwrite(buf.data(),1,p,f);
			p=0;
		}
	}

	void set(FILE *_f=stdout,size_t sz=1<<16){
		assert(_f&&sz);
		flush();
		f=_f;
		buf.resize(sz);
	}

	void put(char c){
		if(p==buf.size()) flush();
		buf[p++]=c;
	}

	Writer &operator<<(char c){
		put(c);
		return *this;
	}

	void write(const char *s,size_t n){
		while(n){
			if(p==buf.size()) flush();
			size_t k=min(n,buf.size()-p);
			memcpy(buf.data()+p,s,k);
			p+=k;
			s+=k;
			n-=k;
		}
	}

	Writer &operator<<(const char *s){
		write(s,strlen(s));
		return *this;
	}

	Writer &operator<<(string_view s){
		write(s.data(),s.size());
		return *this;
	}

	Writer &operator<<(const string &s){return *this<<string_view(s);}

	template<class Range>
	void print(const Range &a,string_view sep=" "){
		bool first=true;
		for(const auto &x:a){
			if(!first) *this<<sep;
			*this<<x;
			first=false;
		}
		put('\n');
	}

	template<typename T>
	Writer &operator<<(T x){
		using U=conditional_t<(sizeof(T)>8),__uint128_t,unsigned long long>;
		U v=x;
		if(x<0){
			put('-');
			v=U(0)-v;
		}
		// 普通整数直接写入输出缓冲。尾部不足、超小缓冲或 128 位整数用临时数组。
		if constexpr(sizeof(T)<=8){
			if(buf.size()-p>=20){
				char *start=buf.data();
				p=to_chars(start+p,start+p+20,v).ptr-start;
				return *this;
			}
		}
		char s[40];
		char *first=s+sizeof(s);
		do{
			*--first=char('0'+v%10);
			v/=10;
		} while(v);
		write(first,s+sizeof(s)-first);
		return *this;
	}

	~Writer(){flush();}
} output;

istream &operator>>(istream &o,__uint128_t &x){
	string s;
	if(!(o>>s)) return o;
	size_t i=s[0]=='+';
	__uint128_t v=0,lim=~__uint128_t(0);
	if(i==s.size()){
		o.setstate(ios::failbit);
		return o;
	}
	for(;i<s.size();i++){
		unsigned d=s[i]-'0';
		if(d>9||v>lim/10||(v==lim/10&&d>lim%10)){
			o.setstate(ios::failbit);
			return o;
		}
		v=v*10+d;
	}
	x=v;
	return o;
}

istream &operator>>(istream &o,lll &x){
	string s;
	if(!(o>>s)) return o;
	bool neg=s[0]=='-';
	size_t i=neg||s[0]=='+';
	__uint128_t v=0,lim=(__uint128_t(1)<<127)-!neg;
	if(i==s.size()){
		o.setstate(ios::failbit);
		return o;
	}
	for(;i<s.size();i++){
		unsigned d=s[i]-'0';
		if(d>9||v>lim/10||(v==lim/10&&d>lim%10)){
			o.setstate(ios::failbit);
			return o;
		}
		v=v*10+d;
	}
	x=neg?lll(__uint128_t(0)-v):lll(v);
	return o;
}

ostream &operator<<(ostream &o,__uint128_t x){
	char s[40], *p=s+40;
	do{
		*--p=char('0'+x%10);
		x/=10;
	} while(x);
	o.write(p,s+40-p);
	return o;
}

ostream &operator<<(ostream &o,lll x){
	__uint128_t v=x;
	if(x<0){
		o.put('-');
		v=__uint128_t(0)-v;
	}
	return o<<v;
}

// 同一条流请勿混用 input/output 和 cin/cout。

#endif
