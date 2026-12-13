"""按相同参数编译并交替计时，可与另一份可信的本地模板库比较。"""

import argparse
import os
from contextlib import nullcontext
import hashlib
import io
import random
import re
import statistics
import subprocess
import tarfile
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SUITES = ("core", "graph", "ds", "num")


def baseline(name, work):
    """指定目录，或将本地 Git 提交中的源码读入临时目录。"""
    if Path(name).is_dir():
        return Path(name).resolve()
    if not re.fullmatch(r"[a-fA-F0-9]{7,40}", name):
        raise ValueError("基线须为源码目录或可信的 Git 提交哈希")
    folders = "algorithm basic data-structure gen generic geometry graph math number-theory polynomial string tree"
    if subprocess.run(["git", "cat-file", "-e", name + ":sequence"], cwd=ROOT, stderr=subprocess.DEVNULL).returncode == 0:
        folders += " sequence"
    raw = subprocess.check_output(["git", "archive", name, "--", *folders.split()], cwd=ROOT)
    with tarfile.open(fileobj=io.BytesIO(raw)) as archive:
        for item in archive:
            if not item.isfile() or not item.name.endswith((".cpp", ".hpp", ".h")):
                continue
            target = (work / item.name).resolve()
            target.relative_to(work)
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_bytes(archive.extractfile(item).read())
    return work


def build(repo, suite, work, compiler):
    base = (repo / "basic/template.cpp").read_text(encoding="utf-8").split("int main(")[0]
    test = (ROOT / "tools/bench" / (suite + ".inc")).read_text(encoding="utf-8")
    source = work / (suite + ".cpp")
    source.write_text(base + "\n" + test, encoding="utf-8")
    exe = source.with_suffix(".exe" if os.name == "nt" else "")
    subprocess.run([compiler, "-std=gnu++17", "-O2", "-I", repo, source, "-o", exe], check=True)
    return exe


def numbers(work):
    rng = random.Random(97)
    digest = hashlib.sha256()
    total = 0
    with (work / "numbers.txt").open("wb") as f:
        f.write(b"10000000\n")
        for i in range(100):
            block = [rng.randint(1, 10**9) for _ in range(100000)]
            total += sum(block)
            f.write((" ".join(map(str, block)) + ("\n" if i == 99 else " ")).encode())
            start = 100000000 + i * 100000
            expected = " ".join(map(str, range(start, start + 100000)))
            digest.update((expected + ("\n" if i == 99 else " ")).encode())
    return str(total), digest.digest()


def measure(exe, work, expected):
    lines = subprocess.check_output([exe], cwd=work, text=True).splitlines()
    if not lines:
        raise ValueError(f"基准没有输出 {exe.name}")
    times, results = {}, {}
    for line in lines:
        name, ms, result = line.split()
        if name in results:
            raise ValueError("重复的测试名 " + name)
        times[name], results[name] = float(ms), result
    if expected:
        checksum = hashlib.sha256()
        with (work / "out.txt").open("rb") as f:
            for chunk in iter(lambda: f.read(1 << 20), b""):
                checksum.update(chunk)
        if (results["read"], checksum.digest()) != expected:
            raise ValueError("读写校验失败")
    return times, results


def compare(exes, work, repeat, expected):
    reference = None
    samples = [{} for _ in exes]
    for i in range(repeat + 1):
        order = list(range(len(exes)))
        if i % 2:
            order.reverse()
        for j in order:
            times, results = measure(exes[j], work, expected)
            if reference is None:
                reference = results
            if reference != results:
                raise ValueError(f"校验不一致 {reference.items() ^ results.items()}")
            if i:  # 首轮预热
                for key, ms in times.items():
                    samples[j].setdefault(key, []).append(ms)
    for name in reference:
        ms = [statistics.median(table[name]) for table in samples]
        ratio = f" {ms[0]/ms[1]:7.2f}x" if len(ms) == 2 and ms[1] else ""
        print(f"{name:20s}", " ".join(f"{t:10.3f}" for t in ms) + ratio, flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baseline", help="本地源码目录或本地提交哈希")
    parser.add_argument("--repeat", type=int, default=5, help="预热后的运行次数")
    parser.add_argument("--suite", nargs="+", choices=SUITES, default=SUITES)
    parser.add_argument("--work-dir", type=Path, help="指定新建的工作目录并保留产物，默认使用临时目录")
    parser.add_argument("--compiler", default="g++")
    args = parser.parse_args()
    if args.repeat < 1:
        parser.error("重复次数至少为 1")
    print(subprocess.check_output([args.compiler, "--version"], text=True).splitlines()[0])
    print("算法                  基线和新版耗时（毫秒）及加速比" if args.baseline else "算法                  耗时（毫秒）")
    if args.work_dir:
        args.work_dir.mkdir(parents=True)
    with (nullcontext(args.work_dir) if args.work_dir else tempfile.TemporaryDirectory()) as tmp:
        work = Path(tmp).resolve()
        repos = [ROOT]
        if args.baseline:
            repos.insert(0, baseline(args.baseline, work / "old"))
        for i in range(len(repos)):
            (work / str(i)).mkdir()
        for suite in args.suite:
            exes = [build(repo, suite, work / str(i), args.compiler) for i, repo in enumerate(repos)]
            compare(exes, work, args.repeat, numbers(work) if suite == "core" else None)


if __name__ == "__main__":
    main()
