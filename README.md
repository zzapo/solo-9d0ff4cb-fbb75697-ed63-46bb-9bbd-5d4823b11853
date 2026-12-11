# 声学台架布点 API（二维刚壁方腔 · 隔板模态 · 双麦克风漏检评估）

为声学台架提供一个可链接的 **C++17 求解库** 和一个 **Docker Compose 可启动的
HTTP 试算服务**。试验员输入一对腔内测点、每边格数（16 或 32）与隔板长度
（0、1/2、1），服务返回最低非零角频率 ±0.01 整组模态的**角频率、维数、
求解耗时**，以及全腔声压平方积分为 1 时组内声场在两点的**最小合成幅值
（欧氏范数）**，用于判断两支麦克风会不会漏掉最低共振。

- 声速 `c = 1`，方腔边长 `S = 1`，域 `[0,1]×[0,1]`，全部边界刚性
  （Neumann，`∂p/∂n = 0`）。
- 刚性隔板从底边中点 `(1/2, 0)` 竖直向上：`L=0` 无板；`L=1/2` 半长板
  （尖端在 `(1/2,1/2)`）；`L=1` 全长板（把方腔切成两个 `1/2×1` 独立半腔）。
- 零频模态全部略去（连通域 1 个常数模态；全长隔板 2 个，每半腔一个）。
- **零第三方依赖**：求解器、JSON、HTTP 均为自带 C++ 代码；仅需 g++/make
  （或 CMake）与 pthread。

---

## 1. 任务书验收工况（测点 `(1/4,1/4)`、`(1/4,3/4)`）

本仓库在本机（g++ 12, `-O2`）的实测结果，`scripts/run_checks.sh` 可一键复现：

| 工况 | 格数 | 最低角频率 ω₀ | \|ω₀−π\|（或 −2） | 组维数 | 最小合成幅值 σ_min(E) | 判定 |
|---|---:|---:|---:|---:|---:|---|
| 无板 `L=0` | 16 | 3.136548491 | 0.005044 ≤ **0.006** | 2 | **1.40740 > 1** | ✅ |
| 无板 `L=0` | 32 | 3.140331157 | 0.001261 ≤ **0.002** | 2 | **1.41251 > 1** | ✅ |
| 全长板 `L=1` | 16 | 3.136548491 | 0.005044 ≤ **0.006** | 2 | **≈ 0（< 0.01）** | ✅ |
| 全长板 `L=1` | 32 | 3.140331157 | 0.001261 ≤ **0.002** | 2 | **0.00000 < 0.01** | ✅ |
| 半长板 `L=1/2` | 32 | **2.004645453** | \|ω₀−2.00\|=0.00465 ≤ **0.03** | 1 | 1.43518 | ✅ |

- 32 格求解进程峰值 RSS：台架/CLI 全新进程 **≈ 14.6–15.5 MiB**
  （闸门 `acoustic-bench rss` 限值 32 MiB，退出码 0）；常驻 HTTP 服务
  连续混合请求后的进程 `VmHWM ≈ 22.7 MiB`，同样低于 32 MiB。
- N=32 单次求解耗时约 1.8–2.3 s（含矩阵构造与特征求解；N=16 约 0.05 s）。

### 物理含义（为什么幅值阈值是这样）

- 无板时最低非零模态是 `(m,n)=(1,0)/(0,1)` 的 π 二重简并，归一化模态在
  两点的求值矩阵（行=测点，列=模态）近似
  `E ≈ [[ 0, 1.4125],[-1.4125, 0]]`（任意简并基下奇异值不变），
  `σ_min(E) ≈ √2 > 1`：任何单位能量的组内组合在两点的合成范数都不小于 1，
  两支麦不会漏掉该共振。
- 全长隔板把腔切成两个相同的高窄半腔；最低模态是每个半腔沿长边（y 向）的
  `cos(π y)`（ω=π），形成跨半腔的二重组。两只测点都在左半腔 `x=1/4`，
  而右半腔模态在左半腔恒为零，于是存在纯右半腔组合使两点声压同时为零
  （离散残差 ~1e-15），`σ_min(E) = 0 < 0.01`：布点对该组共振存在盲区。
- 半长板在底边中点形成通到 `y=1/2` 的刚性隔舌，产生一个 ω≈2.00 的
  低频“绕隔舌”单模态（低于空腔 π），其在两点的合成范数约 1.44。

---

## 2. 目录结构

```
/workspace
├── include/acoustic_solver.hpp   # 公开 C++17 求解库 API（台架链接此头文件）
├── src/
│   ├── acoustic_solver.cpp       # 求解库实现（FD 离散 + Householder + Sturm 二分 + 块反迭代）
│   ├── minjson.hpp               # 自带极简 JSON 解析器（无第三方依赖）
│   └── api_json.hpp              # 请求解析 / 响应序列化（服务与台架共用）
├── apps/
│   ├── acoustic_server.cpp       # HTTP 试算服务（POSIX sockets，串行，端口 8080）
│   └── acoustic_bench.cpp        # 台架 CLI：json / selftest / rss / version
├── examples/
│   ├── link_example.cpp          # 外部台架链接 libacoustic_solver 的最小示例
│   ├── request-no-plate.json     # 三个工况的示例请求
│   ├── request-full-plate.json
│   └── request-half-plate.json
├── scripts/run_checks.sh         # 一键：构建 + 链接示例 + 自检 + RSS 闸门 + HTTP 端到端
├── Makefile                      # 主构建（Docker 也用它）
├── CMakeLists.txt                # 可选 CMake 构建（静态库/动态库/两个程序/示例/ctest）
├── Dockerfile                    # 多阶段：gcc:12-bookworm 构建 → debian:12-slim 运行
├── docker-compose.yml            # `docker compose up --build`
├── .dockerignore / .gitignore
└── README.md
```

---

## 3. 快速开始

### 3.1 本机直接构建（无需 Docker / 无需联网）

```bash
make all                 # 生成 build/libacoustic_solver.a(.so)、
                         # build/acoustic-bench、build/acoustic-server
make test                # 运行任务书 13 项数值验收自检
make rss                 # 32 格峰值 RSS ≤ 32 MiB 闸门
./scripts/run_checks.sh  # 完整核验（含 HTTP 端到端，临时端口 18080）
```

### 3.2 Docker Compose 启动试算服务

```bash
docker compose up --build        # 构建并前台启动；或 -d 后台
# 健康检查
curl -s http://127.0.0.1:8080/healthz
# 半长隔板工况
curl -s -X POST http://127.0.0.1:8080/api/modes \
  -H 'Content-Type: application/json' \
  -d @examples/request-half-plate.json
docker compose logs -f
docker compose down
```

端口可用环境变量 `API_PORT`（compose 宿主侧）或服务端 `PORT`（容器内固定 8080）
调整；原生运行时 `./build/acoustic-server --port 9000` 或 `PORT=9000`。

> 说明：交付开发沙箱内未安装 `docker`/`cmake`，因此 Docker 路径未在该沙箱内
> 实际执行；镜像构建所用的 `make all` 已在本机 g++ 12 下完整通过，
> Dockerfile 为标准多阶段写法，运行阶段仅依赖 glibc（C++ 运行时静态链接）。

---

## 4. HTTP API

### `POST /api/modes`（等价路径：`/api/solve`、`/modes`、`/solve`、`/api/evaluate`）

请求体（字段名兼容多种常见约定）：

```json
{
  "points": [[0.25, 0.25], [0.25, 0.75]],
  "cells": 32,
  "partition": 0.5,
  "group_tolerance": 0.01
}
```

| 字段 | 类型 | 取值 | 说明 |
|---|---|---|---|
| `points` | 数组，长度 2 | 每个点 `[x,y]` 或 `{"x":..,"y":..}`，坐标 ∈ [0,1]² | 两支麦克风位置；也可用 `p1`/`p2` 或别名 `microphones`/`mic_points`/`measurement_points` 等 |
| `cells` | 整数 | **16 或 32**（别名 `cells_per_side`/`grid`/`resolution`/`n`） | 每边格数 |
| `partition` | 数 | **0、0.5、1**（别名 `partition_length`/`baffle`/`plate`/`length`） | 隔板长度（相对边长） |
| `group_tolerance` | 数 | 默认 0.01，(0,1] | 模态组角频率窗口 |

测点不得落在隔板线段 `{x=1/2, 0≤y≤L}` 上，否则返回 `400`。

成功响应（节选；同时提供顶层与 `group` 内两套字段及 `angular_frequencies`、
`dim`、`solve_time_seconds`、`minimum_amplitude` 等别名，便于测试脚本取用）：

```json
{
  "ok": true,
  "dimension": 1,
  "min_amplitude": 1.435182811,
  "solve_seconds": 1.78,
  "frequencies": [2.0046454531],
  "group": {
    "frequencies": [2.0046454531],
    "dimension": 1,
    "lowest_frequency": 2.0046454531,
    "min_amplitude": 1.435182811,
    "solve_seconds": 1.78,
    "zero_mode_count": 1
  },
  "peak_rss_kib": 14948,
  "peak_rss_mib": 14.6
}
```

错误响应（HTTP 400/404/405/500）：`{"ok":false,"status":"error","error":"…"}`。

其它端点：`GET /healthz` 健康检查（含版本与当前进程 RSS）；`GET /` 中文说明页。

### 命令行台架

```bash
# 单次评估（请求 JSON 从 stdin 或文件读取），输出与 HTTP 同构的 JSON
echo '{"points":[[0.25,0.25],[0.25,0.75]],"cells":32,"partition":1}' \
  | ./build/acoustic-bench json
./build/acoustic-bench json examples/request-no-plate.json

./build/acoustic-bench selftest   # 任务书全部数值验收（退出码 0/1）
./build/acoustic-bench rss        # N=32 三工况峰值 RSS 闸门（≤32 MiB）
./build/acoustic-bench version
```

---

## 5. 台架程序链接 C++ 求解库

服务与台架链接的是同一个库：

- 头文件：`include/acoustic_solver.hpp`（仅标准 C++17 类型，无第三方依赖）
- 静态库：`build/libacoustic_solver.a`；动态库：`build/libacoustic_solver.so`

最小用法见 `examples/link_example.cpp`：

```cpp
#include "acoustic_solver.hpp"
int main() {
    acoustic::Request req;
    req.points = acoustic::benchmarkPoints();   // (1/4,1/4), (1/4,3/4)
    req.cells_per_side = 32;                  // 或 16
    req.partition_length = 0.5;                // 0 / 0.5 / 1
    acoustic::GroupResult r = acoustic::solve(req);
    // r.frequencies / r.dimension / r.min_amplitude / r.solve_seconds
}
```

直接编译链接：

```bash
g++ -O2 -std=c++17 -Iinclude your_bench.cpp \
    build/libacoustic_solver.a -lpthread -o your_bench
```

或用 CMake：`cmake -S . -B build-cmake && cmake --build build-cmake -j`，
然后 `ctest --test-dir build-cmake`（含 `acceptance_selftest` 与 `rss_limit`）。
`examples/link_example` 目标即上述链接方式的可运行示范，
`scripts/run_checks.sh` 第 2 步会实际编译并运行它。

---

## 6. 数值方法与精度

1. **离散**：N×N 单元中心有限体积（等价五点差分），`h=1/N`；Neumann 边界
   以零通量自然处理。隔板与网格面 `x=1/2` 重合，按其覆盖的网格面删除跨面
   耦合（刚性壁两侧零通量）；`L=1/2` 时覆盖 `j=0..N/2-1` 行面，隔舌恰在
   网格顶点 `(1/2,1/2)`。该离散的空腔最低频率
   `ω₁ = 2N·sin(π/(2N))`：N=16 时相对 π 偏差 0.00504，N=32 时 0.00126，
   与任务给的 0.006 / 0.002 容差完全吻合。
2. **特征求解**：稠密对称矩阵经 Householder 三对角化（反射器紧凑存储，
   正交变换保谱）；三对角特征值用 **Sturm 序列二分**（确定性，无收敛参数）；
   组内特征子空间用移位块反迭代 + 改进 MGS 求标准正交基，再经 Householder
   反变换回网格；特征向量残差 ~1e-11。
3. **组选择**：去掉 `ω < 1e-4` 的数值零频后，以最低非零 ω₀ 为基准取
   `|ω−ω₀| ≤ 0.01` 的整组（本任务三种工况组维数分别为 2 / 1 / 2，
   组外最近模态间距均 > 1，窗口不会混入其它模态）。
4. **归一化与最小幅值**：单元中心求积 `∫Ω p² dA ≈ h² Σ p_i²`；欧氏单位
   特征向量 `v` 对应的物理模态为 `φ = v/h`。组内模态正交，故总场
   `p = Σ c_m φ_m` 满足 `∫p² = ‖c‖₂²`；在两点处 `p_points = E c`，
   约束 `‖c‖₂=1` 下的最小欧氏范数即 **σ_min(E)**（对 2×g 求值矩阵，
   用 `EᵀE` 的最小特征值开方；组基的任意正交旋转不改变该值，因此近简并
   组的基选择不影响结论）。测点值由单元中心双线性插值得到。
5. **资源**：最大矩阵规模 n=N²=1024；求解过程峰值内存约 15 MiB
   （CLI 进程实测），无 Eigen/BLAS 等重型依赖。

## 7. 输入校验与可观测性

- `cells` 仅接受 16/32；`partition` 仅接受 0/0.5/1；坐标须在 `[0,1]²`；
  测点落在隔板段上返回 400 并给出中文原因；畸形 JSON 返回 400。
- 服务在 stderr 记录每次请求的格数、板长、组维数、最低频率、求解耗时与
  进程 RSS；响应体含 `solve_seconds` 与 `peak_rss_kib/mib`。
- 台架 `selftest` 的 13 项断言逐条打印 PASS/FAIL 并以退出码反映结果，
  可直接接入 CI 或验收脚本。
