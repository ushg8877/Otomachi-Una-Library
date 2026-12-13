"""将容器原样粘贴到底稿，运行正确性测试。加 --bench 复测哈希表和分组数组。"""

import argparse
import os
from pathlib import Path
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[1]


def read(name):
    return (ROOT / name).read_text(encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bench", action="store_true", help="测试通过后再计时")
    parser.add_argument("--n", type=int, default=300000, help="哈希表键数，300000 或 1000000 时加测定长表")
    parser.add_argument("--repeat", type=int, default=6, help="哈希表计时轮数，不计预热")
    parser.add_argument("--compiler", default="g++")
    parser.add_argument("--work-dir", type=Path, help="新建目录，保留拼接源码和可执行文件")
    args = parser.parse_args()
    if args.n <= 0 or args.repeat <= 0:
        parser.error("键数和轮数应为正数")
    if args.work_dir:
        args.work_dir.mkdir(parents=True)
        run(args, args.work_dir.resolve())
    else:
        with tempfile.TemporaryDirectory() as tmp:
            run(args, Path(tmp))


def run(args, directory):
    print(subprocess.check_output([args.compiler, "--version"], text=True).splitlines()[0], flush=True)
    base = read("basic/template.cpp").split("int main(")[0]
    names = ["hash-map", "adj-list", "static-lists"]
    snippets = "\n".join(read(f"data-structure/{name}.cpp") for name in names)

    def build(file, test):
        src = directory / (Path(file).stem + ".cpp")
        exe = src.with_suffix(".exe" if os.name == "nt" else "")
        code = "\n".join([base, snippets, snippets if test else "", read("tools/" + file)])
        src.write_bytes(code.encode("utf-8"))
        flags = ["-D_GLIBCXX_ASSERTIONS"] if test else ["-DNDEBUG", "-DOTOMACHI_HASH_SEED=20261213ULL"]
        subprocess.run([args.compiler, "-std=gnu++17", "-O2", *flags, src, "-o", exe], check=True)
        return exe

    for name in ["hash", "adj", "lists"]:
        subprocess.run([build(f"check_{name}.inc", True)], check=True)
        print(name, "通过", flush=True)
    if args.bench:
        table = build("bench/hash.inc", False)
        lists = build("bench/adj.inc", False)
        subprocess.run([table, str(args.n), str(args.repeat)], check=True)
        subprocess.run([lists], check=True)


if __name__ == "__main__":
    main()
