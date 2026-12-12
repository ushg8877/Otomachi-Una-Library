"""Assemble contest snippets on top of basic/template.cpp, without local includes."""
import argparse
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
BASE = "basic/template.cpp"
# These two old paths also remain directly pasteable.
ALIASES = {
    "basic/DSU.cpp": "data-structure/disjoint-set.cpp",
    "graph/flow/01-bfs.cpp": "graph/01-bfs.cpp",
}
DEPENDENCIES = {
    "algorithm/enumerate-trees.cpp": ["tree/tree-basic.cpp"],
    "data-structure/disjoint-set-rollback.cpp": ["data-structure/rollback-int.cpp"],
    "data-structure/ordered-disjoint-interval-tree-fast.cpp": ["data-structure/fast-set.cpp"],
    "geometry/basic.cpp": ["geometry/point.cpp"],
    "geometry/calipers.cpp": ["geometry/basic.cpp"],
    "geometry/closest-pair.cpp": ["geometry/point.cpp"],
    "geometry/circle.cpp": ["geometry/line.cpp", "geometry/triangle-center.cpp"],
    "geometry/convex-extreme.cpp": ["geometry/point.cpp"],
    "geometry/convex-hull.cpp": ["geometry/basic.cpp"],
    "geometry/half-plane.cpp": ["geometry/convex-hull.cpp", "geometry/line.cpp"],
    "geometry/line.cpp": ["geometry/basic.cpp"],
    "geometry/polygon.cpp": ["geometry/line.cpp"],
    "geometry/triangle-center.cpp": ["geometry/basic.cpp"],
    "math/big-decimal.cpp": ["math/big-int.cpp"],
    "math/comb.cpp": ["math/mod-int.cpp"],
    "math/matrix.cpp": ["math/gaussian-elimination.cpp"],
    "math/partisan-game.cpp": ["math/big-int.cpp"],
    "number-theory/congruences.cpp": ["number-theory/modular-arithmetic.cpp"],
    "number-theory/modular-roots.cpp": ["number-theory/pollard-rho.cpp"],
    "number-theory/stern-brocot.cpp": ["math/rational.cpp"],
    "string/runs.cpp": ["string/suffix-array.cpp"],
    "string/suffix-array.cpp": ["data-structure/linear-rmq.cpp"],
    "tree/centroid-decomposition.cpp": ["tree/heavy-light-decomposition.cpp"],
    "tree/divide-combine-tree.cpp": ["data-structure/linear-rmq.cpp"],
    "tree/virtual-tree.cpp": ["tree/heavy-light-decomposition.cpp"],
}
INCLUDE = re.compile(r'^\s*#\s*include\s*"([^"]+)"\s*$')


def assemble(modules):
    """Resolve paths relative to the library root, inserting each dependency once."""
    seen = set()
    parts = []

    def add(path):
        name = path.resolve().relative_to(ROOT).as_posix()
        name = ALIASES.get(name, name)
        path = ROOT / name
        if name in seen or name == BASE:
            return
        if path.suffix not in {".cpp", ".hpp", ".h"} or name.startswith("manual/"):
            raise ValueError(f"expected a contest template, got {name}")
        seen.add(name)
        for dep in DEPENDENCIES.get(name, ()):
            add(ROOT / dep)
        body = []
        for line in path.read_text(encoding="utf-8-sig").splitlines():
            match = INCLUDE.fullmatch(line)
            if match:
                add(path.parent / match[1])
            elif line.strip() != "#pragma once":
                body.append(line)
        parts.append(f"// {name}\n" + "\n".join(body).strip() + "\n")

    for module in modules:
        add(ROOT / module)
    if "generic/examples.cpp" in seen or "gen/gen.cpp" in seen:
        raise ValueError("compile standalone examples and the generator directly")
    base = (ROOT / BASE).read_text(encoding="utf-8-sig")
    if any(p.startswith("polynomial/") and "-fast" in p for p in seen):
        base = re.sub(r'(#include\s*<bits/stdc\+\+\.h>)', r'\1\n#include <immintrin.h>', base, count=1)
    # The legacy global is_prime table would shadow Pollard-Rho's is_prime(n).
    if "number-theory/linear-sieve.cpp" in seen and seen.intersection({
        "number-theory/pollard-rho.cpp", "math/mod-int.cpp", "math/dynamic-mod-int.cpp",
    }):
        parts.insert(0, "#define LINEAR_SIEVE_NO_GLOBALS")
    split = base.index("int main(")
    return "\n".join([base[:split].rstrip() + "\n", *parts, base[split:]])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("modules", nargs="+", help="paths relative to the library root")
    parser.add_argument("-o", "--output", type=Path, help="new file (default: stdout)")
    args = parser.parse_args()
    try:
        code = assemble(args.modules)
        if args.output:
            with args.output.open("x", encoding="utf-8") as out:
                out.write(code)
        else:
            sys.stdout.buffer.write(code.encode("utf-8"))
    except (OSError, ValueError) as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
