"""在 GNU/Linux 下检查每个片段、全库混贴和底稿的调试输出。"""
import os
import subprocess
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import assemble


def read(path):
    return path.read_text(encoding="utf-8")


def check(work):
    base = read(assemble.ROOT / assemble.BASE)
    prefix, main = base.split("int main(", 1)
    main = "int main(" + main
    files = {p.relative_to(assemble.ROOT).as_posix(): p for p in assemble.templates()}
    snippets = [name for name in files if name != assemble.BASE and name not in assemble.PROGRAMS]
    compiler = os.environ.get("CXX", "g++")
    subprocess.run([compiler, "--version"], check=True)
    flags = [compiler, "-std=gnu++17", "-pipe", "-fmax-errors=3"]

    # 每份模板均独立粘贴。只预编译不变的底稿部分，防止一个片段替另一个补上依赖。
    header = work / "prefix.h"
    header.write_text(prefix, encoding="utf-8")
    subprocess.run([*flags, "-x", "c++-header", header, "-o", str(header) + ".gch"], check=True)

    def compile_one(name):
        file = files[name]
        source = f'#include "prefix.h"\n#line 1 "{name}"\n{read(file)}\n{main}'
        subprocess.run([*flags, "-I", work, "-fsyntax-only", "-x", "c++", "-"],
                       input=source.encode(), check=True)

    with ThreadPoolExecutor(max_workers=3) as pool:
        list(pool.map(compile_one, snippets))
    print(f"{len(snippets)} 份片段独立检查通过", flush=True)

    for standard, order in [("gnu++17", snippets), ("gnu++20", reversed(snippets))]:
        body = "\n".join(read(files[name]) for name in order)
        subprocess.run([compiler, "-std=" + standard, "-DDEBUG", "-fsyntax-only", "-x", "c++", "-"],
                       input=(prefix + body + main).encode(), check=True)
        print(standard, "整库混贴通过", flush=True)

    source = work / "test.cpp"
    exe = work / "test"

    def run(code, args=(), opts=()):
        source.write_text(code, encoding="utf-8")
        subprocess.run([*flags, "-O2", *opts, source, "-o", exe], check=True)
        return subprocess.run([exe, *args], cwd=work, text=True, capture_output=True, check=True, timeout=30)

    run(base)
    run(read(files["generic/examples.cpp"]))
    assert run(read(files["gen/gen.cpp"]), ["42"]).stdout == run_generator(exe, work)
    sample = assemble.assemble(["data-structure/adj-list.cpp", "data-structure/hash-map.cpp"])
    body = r'''
	AdjList<int> a(1,53);
	for(int i=0;i<53;++i) a[1].push_back(i);
	deque<int> dq{1,2};
	priority_queue<int> pq;
	pq.push(7);
	int x=0;
	cerr<<++x;
	std::cerr<<++x;
	debug(a[1],dq,pq,',',"a,b");
	debugl("测试"<<x,make_pair(x,x));
	dbg(dq);
	assert(pq.size()==1);
	cout<<x<<'\n';
'''
    sample = sample.replace("\treturn 0;\n}", body + "\treturn 0;\n}")
    plain = run(sample)
    assert plain.stdout == "0\n" and not plain.stderr
    debug = run(sample, opts=["-DDEBUG"])
    assert debug.stdout == "2\n"
    for fragment in ["...(total 53 elements)", "dq=[1,2]", "pq=[7]", "<测试2>"]:
        assert fragment in debug.stderr, debug.stderr
    (work / "Otomachi_Una.in").touch()
    local = run(sample, opts=["-DLOCAL"])
    assert "dq=[1,2]" in local.stderr
    assert read(work / "Otomachi_Una.out") == "0\n"
    print("底稿、生成器、泛型示例、调试和本地文件测试通过")


def run_generator(exe, work):
    return subprocess.check_output([exe, "42"], cwd=work, text=True, timeout=30)


if __name__ == "__main__":
    assemble.sync(True)
    with tempfile.TemporaryDirectory() as tmp:
        check(Path(tmp))
