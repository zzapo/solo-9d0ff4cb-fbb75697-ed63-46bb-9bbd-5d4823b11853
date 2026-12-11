#!/usr/bin/env bash
# =============================================================================
# run_checks.sh —— 声学布点 API 全量本地核验（无需 Docker / 第三方库）。
#   1. make 构建静态库、台架程序、HTTP 服务
#   2. 编译并运行外部链接示例 examples/link_example.cpp（验证库可被台架链接）
#   3. acoustic-bench selftest：任务书全部数值验收
#   4. acoustic-bench rss：32 格进程峰值 RSS <= 32 MiB
#   5. 临时启动 HTTP 服务（端口 18080），用 stdlib 客户端核对三个工况
# =============================================================================
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"

PORT="${CHECK_PORT:-18080}"
SERVER_PID=""
cleanup() {
    if [ -n "$SERVER_PID" ] && kill -0 "$SERVER_PID" 2>/dev/null; then
        kill "$SERVER_PID" 2>/dev/null || true
        wait "$SERVER_PID" 2>/dev/null || true
    fi
}
trap cleanup EXIT

echo "== [1/5] 构建 =="
make all

echo "== [2/5] 外部台架链接示例 =="
g++ -O2 -std=c++17 -Iinclude examples/link_example.cpp \
    build/libacoustic_solver.a -lpthread -static-libstdc++ -static-libgcc \
    -o build/link_example
./build/link_example

echo "== [3/5] 任务书验收自检 =="
./build/acoustic-bench selftest

echo "== [4/5] 32 格峰值 RSS 闸门（<= 32 MiB）=="
./build/acoustic-bench rss

echo "== [5/5] HTTP 服务端到端核对（端口 $PORT）=="
./build/acoustic-server --port "$PORT" >/tmp/acoustic-check-server.log 2>&1 &
SERVER_PID=$!

for i in $(seq 1 50); do
    if curl -fsS "http://127.0.0.1:${PORT}/healthz" >/dev/null 2>&1; then break; fi
    if ! kill -0 "$SERVER_PID" 2>/dev/null; then
        echo "服务启动失败，日志："; cat /tmp/acoustic-check-server.log; exit 1
    fi
    sleep 0.2
done

python3 - "$PORT" <<'PY'
import json, sys, urllib.request

port = sys.argv[1]
base = f"http://127.0.0.1:{port}"

def post(payload):
    req = urllib.request.Request(
        base + "/api/modes",
        data=json.dumps(payload).encode(),
        headers={"Content-Type": "application/json"}, method="POST")
    with urllib.request.urlopen(req, timeout=60) as r:
        return json.loads(r.read())

pts = [[0.25, 0.25], [0.25, 0.75]]
pi = 3.14159265358979323846
fails = []

# 无板：16/32 格，维数 2，频率贴近 pi，最小幅值 > 1
for n, tol in ((16, 0.006), (32, 0.002)):
    d = post({"points": pts, "cells": n, "partition": 0.0})
    g = d["group"]
    if g["dimension"] != 2: fails.append(f"no-plate N={n} dim={g['dimension']}")
    if abs(g["lowest_frequency"] - pi) > tol:
        fails.append(f"no-plate N={n} w={g['lowest_frequency']}")
    if not (g["min_amplitude"] > 1.0):
        fails.append(f"no-plate N={n} minAmp={g['min_amplitude']}")

# 全长隔板：同样 pi 偏差与维数 2，最小幅值 < 0.01
for n, tol in ((16, 0.006), (32, 0.002)):
    d = post({"points": pts, "cells": n, "partition": 1.0})
    g = d["group"]
    if g["dimension"] != 2: fails.append(f"full N={n} dim={g['dimension']}")
    if abs(g["lowest_frequency"] - pi) > tol:
        fails.append(f"full N={n} w={g['lowest_frequency']}")
    if not (g["min_amplitude"] < 0.01):
        fails.append(f"full N={n} minAmp={g['min_amplitude']}")

# 半长隔板 32 格：w = 2.00 +- 0.03
d = post({"points": pts, "cells": 32, "partition": 0.5})
g = d["group"]
if abs(g["lowest_frequency"] - 2.0) > 0.03:
    fails.append(f"half N=32 w={g['lowest_frequency']}")

# 非法输入必须返回 400
import urllib.error
for bad in (
    {"points": pts, "cells": 24, "partition": 0},
    {"points": [[0.5, 0.25], [0.25, 0.75]], "cells": 32, "partition": 0.5},
):
    try:
        post(bad)
        fails.append(f"bad request accepted: {bad}")
    except urllib.error.HTTPError as e:
        if e.code != 400:
            fails.append(f"bad request status={e.code}")

if fails:
    print("HTTP 核验失败：")
    for f in fails: print("  -", f)
    sys.exit(1)
print("HTTP 三工况 + 错误处理全部通过；服务进程 peak_rss_mib =",
      d.get("peak_rss_mib"))
PY

echo "== 全部检查通过 =="
