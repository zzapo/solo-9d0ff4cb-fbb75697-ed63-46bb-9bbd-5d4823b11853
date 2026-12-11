#!/usr/bin/env bash
# =============================================================================
# run_checks.sh —— 声学服务全量本地核验（无需 Docker / 第三方库）。
#   1. make 构建静态库、台架程序、HTTP 服务（含模态 + 谐响应两套 API）
#   2. 编译并运行两个外部链接示例（link_example / harmonic_example）
#   3. acoustic-bench selftest：原模态任务书 13 项数值验收
#   4. acoustic-bench harmonic-test：新标定/扫频锚点 13 项库内验收
#   5. RSS 闸门：模态三工况与 N=32 谐响应重负载，峰值均 ≤ 32 MiB
#   6. 临时启动 HTTP 服务（端口 18080），运行 scripts/http_acceptance.py
#      完成 /api/modes 兼容 + /api/calibrate + /api/sweep 有状态端到端验收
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

echo "== [1/6] 构建（make all）=="
make all

echo "== [2/6] 外部台架链接示例（静态库）=="
g++ -O2 -std=c++17 -Iinclude examples/link_example.cpp \
    build/libacoustic_solver.a -lpthread -static-libstdc++ -static-libgcc \
    -o build/link_example
./build/link_example >/tmp/acoustic-link-example.log
tail -3 /tmp/acoustic-link-example.log

g++ -O2 -std=c++17 -Iinclude examples/harmonic_example.cpp \
    build/libacoustic_solver.a -lpthread -static-libstdc++ -static-libgcc \
    -o build/harmonic_example
./build/harmonic_example >/tmp/acoustic-harmonic-example.log
tail -3 /tmp/acoustic-harmonic-example.log

echo "== [3/6] 模态任务书验收自检 =="
./build/acoustic-bench selftest | tail -6

echo "== [4/6] 谐响应标定/扫频锚点自检 =="
./build/acoustic-bench harmonic-test | tail -16

echo "== [5/6] 32 格峰值 RSS 闸门（<= 32 MiB，模态 + 谐响应）=="
./build/acoustic-bench rss | tail -2
./build/acoustic-bench rss-harmonic | tail -2

echo "== [6/6] HTTP 端到端有状态核验（端口 $PORT）=="
./build/acoustic-server --port "$PORT" >/tmp/acoustic-check-server.log 2>&1 &
SERVER_PID=$!

for i in $(seq 1 50); do
    if curl -fsS "http://127.0.0.1:${PORT}/healthz" >/dev/null 2>&1; then break; fi
    if ! kill -0 "$SERVER_PID" 2>/dev/null; then
        echo "服务启动失败，日志："; cat /tmp/acoustic-check-server.log; exit 1
    fi
    sleep 0.2
done

python3 -I scripts/http_acceptance.py "http://127.0.0.1:${PORT}"

echo "== 全部检查通过 =="
