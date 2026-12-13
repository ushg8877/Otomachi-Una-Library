#!/usr/bin/env bash
# 仅在一次性 Ubuntu 测试机上运行。单独的配置目录和虚拟显示不接触日常编辑器。
set -euo pipefail
[[ "$GITHUB_ACTIONS" == true ]]
cd "$(dirname "$0")/../.."
export UNA_TEST_ROOT="$PWD"
UNA_TEST_WORK=$(mktemp -d)
export UNA_TEST_WORK
export HOME="$UNA_TEST_WORK/home"
export XDG_CONFIG_HOME="$HOME/.config"
app="$XDG_CONFIG_HOME/sublime-text"
mkdir -p "$app/Installed Packages" "$app/Packages/User"
python3 tools/build-sublime.py -o "$app/Installed Packages/Otomachi.sublime-package"
cp tools/sublime/test_snippets.py "$app/Packages/User/"
echo 3.14 > "$app/Packages/User/.python-version"

cd "$UNA_TEST_WORK"
curl -fsSL --retry 3 --max-time 90 https://download.sublimetext.com/sublime-text_build-4215_amd64.deb -o editor.deb
echo '2b415807aff2ab197f0a33a24850a3aafa6dd6d9eb551158f5381c666140802b  editor.deb' | sha256sum -c -
dpkg-deb -x editor.deb app
# Linux 版启动器可能在编辑器初始化前返回，让虚拟显示持续到插件写完结果。
touch probe.cpp
timeout 90 xvfb-run -a bash -c '
    app/opt/sublime_text/sublime_text --wait "$PWD/probe.cpp" &
    for i in {1..300}; do
        if [[ -s result.json || -s failure.txt ]]; then exit 0; fi
        sleep 0.2
    done
    echo "等待 Sublime Text 测试结果超时"
    exit 1
'
if test -f failure.txt; then cat failure.txt; exit 1; fi
python3 - <<'PY'
import json
from pathlib import Path
import subprocess
import zipfile
import os

result = json.loads(Path("result.json").read_text())
print(result, flush=True)
package = Path(os.environ["XDG_CONFIG_HOME"]) / "sublime-text/Installed Packages/Otomachi.sublime-package"
with zipfile.ZipFile(package) as z:
    assert result["count"] == sum(x.endswith(".sublime-snippet") for x in z.namelist())
for cmd in result["cmd"]:
    subprocess.run(cmd, check=True, timeout=45, stdin=subprocess.DEVNULL)
PY
