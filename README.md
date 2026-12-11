# 声学台架 API（二维方腔 · 隔板模态 · 吸声棉阻尼标定 · 换板扫频）

为声学台架提供一个可链接的 **C++17 求解库** 和一个 **Docker Compose 可启动的
HTTP 试算服务**，包含两组能力：

1. **模态布点评估（旧能力，完全兼容）**：输入一对测点、每边格数（16/32）与
   隔板长度（0、1/2、1），返回最低非零角频率 ±0.01 整组模态的角频率、维数、
   求解耗时，以及全腔声压平方积分为 1 时组内声场在两测点的最小合成幅值。
   路由 `POST /api/modes`（及 `/api/solve`、`/modes` 等别名）与
   `acoustic::solve()` 保持不变。
2. **吸声棉标定 / 隔板扫频（本任务新增）**：上半腔 y≥1/2 铺吸声棉后，按
   右舱 x≥1/2 声压反算阻尼 γ（`POST /api/calibrate`，在 0≤γ≤8 内求**唯一**
   阻尼并设为服务端“在装值”，初值 0；多解/无解明确区分且留原值），再换隔板
   按在装值做 1～64 个 ω 的右舱声压扫频（`POST /api/sweep`）。库 API 为
   `acoustic::calibrateDamping()` / `acoustic::sweepResponse()` /
   `acoustic::harmonicResponse()`。

- 声速 `c = 1`，方腔边长 `S = 1`，域 `[0,1]×[0,1]`。
- 刚性隔板从底边中点 `(1/2,0)` 竖直向上：`L=0` 无板；`L=1/2` 半长板
  （尖端 `(1/2,1/2)`）；`L=1` 全长板（切成两个 `1/2×1` 独立半腔）。
- **零第三方依赖**：求解器、JSON、HTTP 均为自带 C++ 代码；仅需 g++/make
  （或 CMake）与 pthread。可执行文件静态链接 libstdc++/libgcc。

---

## 1. 任务书验收工况（本仓库实测，`scripts/run_checks.sh` 一键复现）

### 1.1 新增：吸声棉标定与扫频锚点

物理离散见 §6；下表数值均由本仓库代码在本机 g++ 12、`-O2` 下实测
（`acoustic-bench harmonic-test` 与 `scripts/http_acceptance.py` 双重核对）：

| 工况 | 格数 | 结果 | 任务闸门 | 判定 |
|---|---:|---|---|---|
| 无板 `L=0`，ω=3，标定目标 0.42 | 16 | γ = **1.563902**，距参考 1.54986 为 **0.01404** | ≤ 0.018 | ✅ |
| 无板 `L=0`，ω=3，标定目标 0.42 | 32 | γ = **1.553401**，距参考 1.54986 为 **0.00354** | ≤ 0.005 | ✅ |
| 收敛趋势 | 64 | γ = 1.550746；按 h² Richardson 外推极限 = **1.549861** | 参考值 1.54986，细格更准 | ✅ |
| 半长板 `L=1/2`，ω=2，初态 γ=0 | 32 | 右舱 RMS = **36.498** | 初态 **> 5** | ✅ |
| 半长板 `L=1/2`，ω=2，按 N=32 在装 γ=1.553401 | 32 | 右舱 RMS = **1.23939** | **1.23 ± 0.03**（[1.20,1.26]） | ✅ |
| （若沿用 N=16 标定值 γ=1.563902） | 32 | 右舱 RMS = 1.23061 | 更贴近中心 1.23 | ✅ |
| 无板 `L=0`，ω=2.5，标定目标 0.272 | 32 | **两个根** γ≈**0.777204、2.786298** → `multiple_solutions` | 报多解 | ✅ |
| 无板 `L=0`，ω=2.5，标定目标 0.25 | 32 | 曲线最小值 P_min≈0.2657 > 0.25，**无根** → `no_solution` | 报无解 | ✅ |
| 上述两次失败标定后的在装值 | — | 仍为 ω=3/N=32 的 γ=1.553401（`state_unchanged=true`） | **留原值** | ✅ |
| 扫频规模 | 32 | 一次 64 个 ω 全部有限正，库内耗时 ≈ 0.19 s | 1～64 个 ω | ✅ |

ω=2.5 的响应曲线 `P_right(γ)` 在 γ∈[0,8] 上呈 U 形（N=32）：
`P(0)=0.27653`，最小值 `≈0.26571`（γ≈1.80），`P(8)=0.32310`。因此目标
0.272 与下降/上升两支各交一次（多解），目标 0.25 低于曲线最小值（无解）；
N=16 下分类相同（根 0.86664 / 2.67502；0.25 亦无根）。

**有状态 HTTP 验收顺序**（`scripts/http_acceptance.py` 自动执行，服务全新
启动时在装值为 0）：

1. `GET /api/state` → `installed_gamma=0`；
2. `POST /api/sweep {cells:32,partition:0.5,omegas:[2]}` → P≈36.5（>5）；
3. `POST /api/calibrate {cells:16,partition:0,omega:3,target:0.42}` →
   unique，γ≈1.5639（校验 0.018），在装值更新；
4. `POST /api/calibrate {cells:32,...}` → unique，γ≈1.5534（校验 0.005、
   细格更准），在装值更新为 g32；
5. `POST /api/sweep {cells:32,partition:0.5,omegas:[2]}` → P≈1.239（1.23±0.03）；
6. `POST /api/calibrate {...,omega:2.5,target:0.272}` →
   `multiple_solutions`，响应 `roots=[0.7772,2.7863]`，`installed_gamma` 仍为 g32；
7. `POST /api/calibrate {...,omega:2.5,target:0.25}` → `no_solution`，
   `installed_gamma` 仍为 g32；`GET /api/state` 确认；
8. 非法参数（格数/板长/ω 越界/缺 target/ω 数量 0 或 65 等）一律 HTTP 400；
   未知路径 404、错误方法 405；`POST /api/reset` 可恢复初值 0。

### 1.2 旧模态验收工况（测点 `(1/4,1/4)`、`(1/4,3/4)`，保持不变）

| 工况 | 格数 | 最低角频率 ω₀ | \|ω₀−π\|（或 −2） | 组维数 | 最小合成幅值 σ_min(E) | 判定 |
|---|---:|---:|---:|---:|---:|---|
| 无板 `L=0` | 16 | 3.136548491 | 0.005044 ≤ **0.006** | 2 | **1.40740 > 1** | ✅ |
| 无板 `L=0` | 32 | 3.140331157 | 0.001261 ≤ **0.002** | 2 | **1.41251 > 1** | ✅ |
| 全长板 `L=1` | 16 | 3.136548491 | 0.005044 ≤ **0.006** | 2 | **≈ 0（< 0.01）** | ✅ |
| 全长板 `L=1` | 32 | 3.140331157 | 0.001261 ≤ **0.002** | 2 | **0.00000 < 0.01** | ✅ |
| 半长板 `L=1/2` | 32 | **2.004645453** | \|ω₀−2.00\|=0.00465 ≤ **0.03** | 1 | 1.43518 | ✅ |

### 1.3 资源

- 模态台架/CLI 全新进程峰值 RSS（`acoustic-bench rss`）：**≈ 14.7 MiB**
  （闸门 32 MiB，退出码 0）。
- 谐响应重负载全新进程（`acoustic-bench rss-harmonic`：3 次 N=32 标定 +
  64 点扫频）：峰值 RSS **≈ 3.1 MiB**。
- 常驻 HTTP 服务跑完整混合验收（含多次 N=32 模态与标定/扫频）后
  `ru_maxrss ≈ 15.1 MiB`，`/healthz` 与各响应的 `peak_rss_mib` 可查；
  远低于 **32 MiB** 闸门。
- 耗时（本机）：N=32 单次谐响应求值 ≈ 3 ms；一次 N=32 标定（1001 点
  全局扫描 + 括号二分/切触复核，约 1035～1120 次求值）≈ 3.0～3.5 s；
  N=16 标定 ≈ 0.23 s；64 点扫频 ≈ 0.19 s；N=32 模态求解 ≈ 1.8 s。

---

## 2. 物理与离散模型（谐响应）

沿用原方腔、隔板与 16/32 格的单元中心有限体积（等价五点差分）离散，
`h=1/N`，单元中心 `((i+0.5)/N,(j+0.5)/N)`，索引 `k=j*N+i`。

- 方程：`-Δp - (ω² + iωγ(y)) p = 0`。上半腔 `y≥1/2`（N 为偶数时恰为
  行 `j≥N/2`）取本次阻尼标量 γ；下半腔行 `j<N/2` 取 γ=0。离散矩阵
  `M(ω,γ) = A - diag(ω² + iωγ_k)`，其中 `A` 即模态库同一个 `-Δ` 五点
  矩阵（对角为邻面系数和 `1/h²`，邻点为 `-1/h²`）。
- 边界：左壁下半段 `x=0, 0≤y≤1/2`（恰为 `i=0, j=0..N/2-1` 的边界
  面）给定 `-∂p/∂x = 1`。ghost-cell / 有限体积推导给出离散右端
  `b_k = 1/h = N`（源的整体符号只改变 p 的符号，不影响 |p| 指标）；
  其余外壁（Neumann 零通量，边界单元自然缺省邻接）与隔板覆盖面上的
  跨面耦合全部删除——与 `buildMatrix` 的隔板约定逐格一致：
  `L=1/2` 覆盖 `j=0..N/2-1` 的 `x=1/2` 面（隔舌恰在网格顶点
  `(1/2,1/2)`），`L=1` 覆盖全部行。
- 右舱声压指标：右半区 `x≥1/2` 恰为列 `i=N/2..N-1` 共 `N²/2` 个单元，
  `P_right = sqrt( (1/(N²/2)) Σ_{j, i≥N/2} |p_{j,i}|² )`
  （等面积单元，h² 求积权重在均值中消去）。
- 线性求解：`M` 为块三对角（按 y 向行分 N 个 N×N 块；块内是 x 向
  三对角，隔板删耦合只影响相应块的一条次对角；块间 y 耦合恒为 `-cI`，
  `c=1/h²`）。用**块 Thomas 前推 + 块内复数部分主元 LU**，回代得全场；
  复数为库内自带内联类型（无 `std::complex` 重 LU 路径的 libgcc 调用），
  工作缓冲在求解器对象内复用，单次求值无堆分配，N=32 内存约 1 MiB。
- 标定求根：固定 ω，在 `γ∈[0,8]` 上以步长 0.008 均匀扫描 `F(γ)=P(γ)-target`
  （1001 点）；对每个异号括号做确定性二分（精度 1e-12）；另对扫描网格上的
  局部切触极值做黄金分割复核（覆盖相切根）；全部根按 1e-6 去重升序。
  根数量分类：0 → `no_solution`；1 → `unique`（并把该 γ 交服务端设为
  在装值）；≥2 → `multiple_solutions`（响应给出全部候选根，**不改状态**）。
  根精度由二分保证，扫描密度只影响括号检测；本任务全部锚点括号余量充足。

**参考值 1.54986 的来源佐证**：同一离散下 N=16/32/64 标定值的误差按
约 4 倍递减（h² 收敛），Richardson 外推
`γ∞ ≈ γ64 + (γ64-γ32)/3 = 1.549861`，与题给参考 1.54986 六位一致，
说明离散约定（阻尼分区、源项、右舱均值、方程复系数符号）与验收基准同源。

---

## 3. 目录结构

```
/workspace
├── include/acoustic_solver.hpp   # 公开 C++17 API：模态 solve + 谐响应/标定/扫频
├── src/
│   ├── acoustic_solver.cpp       # 模态库实现（FD + Householder + Sturm + 块反迭代）
│   ├── harmonic_solver.cpp       # 【新】复块三对角求解 + 根枚举/标定/扫频
│   ├── minjson.hpp               # 自带极简 JSON 解析器（无第三方依赖）
│   ├── api_json.hpp              # /api/modes 请求解析/响应序列化
│   └── harmonic_api.hpp          # 【新】/api/calibrate、/api/sweep 解析/序列化
├── apps/
│   ├── acoustic_server.cpp       # HTTP 服务（POSIX sockets，端口 8080，含在装值状态）
│   └── acoustic_bench.cpp       # 台架 CLI：json/calibrate/sweep/selftest/
│                                 #   harmonic-test/rss/rss-harmonic/version
├── examples/
│   ├── link_example.cpp          # 模态库链接最小示例
│   ├── harmonic_example.cpp      # 【新】谐响应标定/扫频库链接示例（含锚点断言）
│   ├── request-no-plate.json     # 模态示例请求
│   ├── request-half-plate.json
│   ├── request-full-plate.json
│   ├── request-calibrate-no-plate.json   # 【新】ω=3 target=0.42
│   ├── request-calibrate-multiple.json   # 【新】ω=2.5 target=0.272（多解）
│   ├── request-sweep-half-plate.json     # 【新】半长板 ω=2
│   └── request-sweep-no-plate.json       # 【新】16 点扫频
├── scripts/
│   ├── run_checks.sh            # 一键：构建+链接示例+全部自检+RSS+HTTP 端到端
│   └── http_acceptance.py       # 【新】有状态 HTTP 验收脚本（仅标准库）
├── Makefile                      # 主构建（Docker 也用它）
├── CMakeLists.txt                # 可选 CMake（静态/动态库、程序、示例、ctest）
├── Dockerfile                    # 多阶段：gcc:12-bookworm 构建 → debian:12-slim 运行
├── docker-compose.yml            # `docker compose up --build`
├── .dockerignore / .gitignore
└── README.md
```

---

## 4. 快速开始

### 4.1 本机直接构建（无需 Docker / 无需联网）

```bash
make all                 # build/libacoustic_solver.a(.so)、
                         # build/acoustic-bench、build/acoustic-server
make test                # 原模态 13 项验收自检
make harmonic-test       # 新增谐响应 13 项锚点自检（约 10 s）
make rss                 # 模态 N=32 峰值 RSS ≤ 32 MiB 闸门
make rss-harmonic        # 谐响应重负载峰值 RSS ≤ 32 MiB 闸门
./scripts/run_checks.sh  # 完整核验（含 HTTP 端到端，临时端口 18080）
```

### 4.2 Docker Compose 启动试算服务

```bash
docker compose up --build        # 构建并前台启动；或 -d 后台
curl -s http://127.0.0.1:8080/healthz
# 标定（无板，ω=3，目标 0.42）→ unique γ≈1.5534（N=32）并设为在装值
curl -s -X POST http://127.0.0.1:8080/api/calibrate \
  -H 'Content-Type: application/json' \
  -d @examples/request-calibrate-no-plate.json
# 换半长板扫 ω=2 → 约 1.24（1.23±0.03）；全新服务未标定时为 36.5（>5）
curl -s -X POST http://127.0.0.1:8080/api/sweep \
  -H 'Content-Type: application/json' \
  -d @examples/request-sweep-half-plate.json
curl -s http://127.0.0.1:8080/api/state
docker compose logs -f
docker compose down
```

端口可用环境变量 `API_PORT`（compose 宿主侧）或服务端 `PORT`（容器内固定
8080）调整；原生运行 `./build/acoustic-server --port 9000` 或 `PORT=9000`。

> 说明：交付开发沙箱内未安装 `docker`/`cmake`，因此 Docker/CMake 路径未在
> 该沙箱实际执行；镜像构建所用的 `make all`（含新增
> `src/harmonic_solver.cpp`）已在本机 g++ 12.2（与 `gcc:12-bookworm` 同代）
> 下完整通过，`scripts/run_checks.sh` 全绿；Dockerfile 为标准多阶段写法，
> 运行阶段仅依赖 glibc（C++ 运行时静态链接）。CMake 目标与 ctest 已同步
> 加入新源文件、`harmonic_example` 与 `harmonic_acceptance`/
> `harmonic_rss_limit` 测试。

---

## 5. HTTP API

所有请求/响应均为 `application/json`；服务串行处理、`Connection: close`，
并带 `Access-Control-Allow-Origin: *`。畸形 JSON / 参数非法返回
HTTP 400 与 `{"ok":false,"status":"error","error":"中文原因"}`；未知路径
404；错误方法 405。

### 5.1 `POST /api/calibrate`（等价路径 `/calibrate`、`/api/calibration`、`/api/calibrate-damping`、`/api/damp`）

请求体（字段名兼容多种约定）：

```json
{
  "cells": 32,                 // 16 或 32；别名 cells_per_side/grid/resolution/n
  "partition": 0.0,            // 0 / 0.5 / 1；别名 partition_length/baffle/plate/plate_length/length
  "omega": 3.0,                // 单个角频率，必须 0 < ω ≤ 8；别名 frequency/freq/w/ω
  "target": 0.42               // 目标右舱声压（正数）；别名 target_pressure/setpoint/goal/value
}
```

服务端行为：在固定 `0≤γ≤8` 上枚举 `P_right(γ)=target` 的全部根并分类；
**仅当恰有一个根**时把该 γ 写入进程内“在装值”（初值 0）；多解/无解时
在装值原样保留。三类业务结果都返回 **HTTP 200**（请求本身合法且计算完成），
用 `calibration_status` 区分，便于通用 JSON 客户端直接读取：

| `calibration_status`（别名 `outcome`/`result`/`calibration`） | `code` 短码 | 含义 | 在装值 |
|---|---|---|---|
| `"unique"` | `"unique"` | 恰有一个阻尼解 | 更新为 `gamma` |
| `"multiple_solutions"` | `"multiple"` | ≥2 个阻尼解（`roots` 全列出） | 不变 |
| `"no_solution"` | `"no_solution"` | 区间内无解 | 不变 |

成功响应节选（unique）：

```json
{
  "ok": true, "status": "ok", "api": "acoustic-calibration",
  "calibration_status": "unique", "code": "unique",
  "success": true, "calibrated": true, "is_unique": true,
  "solution_count": 1, "root_count": 1,
  "gamma": 1.553400510059, "damping": 1.553400510059,
  "calibrated_gamma": 1.553400510059,
  "installed_gamma": 1.553400510059,
  "previous_installed_gamma": 0.0, "state_unchanged": false,
  "roots": [1.553400510059], "gammas": [1.553400510059],
  "target": 0.42, "omega": 3.0, "right_rms": 0.4200000000,
  "evaluations": 1035, "solve_seconds": 2.98,
  "message": "在 0≤γ≤8 内求得唯一阻尼 γ=1.553400510（右舱声压 0.42≈目标 0.42），已设为在装值",
  "peak_rss_kib": 15092, "peak_rss_mib": 14.74
}
```

多解响应（ω=2.5, target=0.272）关键字段：

```json
{
  "calibration_status": "multiple_solutions", "code": "multiple",
  "success": false, "has_multiple_solutions": true,
  "gamma": null,
  "roots": [0.777203529392, 2.786297595971],
  "gammas": [0.777203529392, 2.786297595971],
  "installed_gamma": 1.553400510059,
  "previous_installed_gamma": 1.553400510059,
  "state_unchanged": true
}
```

无解响应（ω=2.5, target=0.25）：`"calibration_status":"no_solution"`、
`"code":"no_solution"`、`"roots":[]`、`"gamma":null`，且
`installed_gamma` 等于请求前的在装值。

> 说明：选择 HTTP 200 + 结果字段而非 4xx，是因为“多解/无解”是一次
> 成功完成的标定计算的业务结论；参数本身非法（缺字段、ω 越界等）才是 400。
> 响应同时提供 `ok/success/calibrated/is_unique/root_count` 等布尔与计数
> 别名，以及中文 `message`，验收脚本可按任意习惯取字段。

### 5.2 `POST /api/sweep`（等价路径 `/sweep`、`/api/frequency-sweep`、`/api/response`、`/api/right-pressure`）

请求体：

```json
{
  "cells": 32,                 // 16 或 32
  "partition": 0.5,            // 0 / 0.5 / 1
  "omegas": [1.0, 2.0, 2.5]    // 1..64 个，每个 0 < ω ≤ 8；顺序即返回顺序
}
```

- ω 列表键别名：`omegas/omega_list/omega_values/frequencies/frequency_list/
  angular_frequencies/ws`；也接受单个标量 `"omega":2`（或
  `frequency/freq/w/ω`）→ 1 个点；还支持
  `{"omega_min":1,"omega_max":8,"count":64}` 等距生成（count 截断到 1..64）。
- **阻尼一律使用服务端当前在装值**（请求里即使带 `gamma` 也会被服务端状态
  覆盖；CLI `acoustic-bench sweep` 是无状态一次性命令，才读取请求内
  `gamma`，缺省 0）。

响应节选：

```json
{
  "ok": true, "status": "ok", "api": "acoustic-sweep",
  "gamma": 1.553400510059, "installed_gamma": 1.553400510059,
  "omegas": [2.0], "frequencies": [2.0],
  "pressures": [1.2393907694], "right_rms": [1.2393907694],
  "points": [{"omega": 2.0, "right_rms": 1.2393907694,
              "right_cabin_rms": 1.2393907694, "pressure": 1.2393907694}],
  "sweep": [{"omega": 2.0, "right_cabin_pressure": 1.2393907694,
             "right_rms": 1.2393907694}],
  "solve_seconds": 0.003, "peak_rss_mib": 14.7
}
```

### 5.3 状态与健康检查

- `GET /api/state`（别名 `/state`、`/api/calibration/state`、
  `/api/calibrate/state`、`/api/installed`）：
  `{"ok":true,"installed_gamma":0.0,"initial_gamma":0,"gamma_range":[0,8],...}`。
- `POST /api/reset`（别名 `/api/calibration/reset`、`/api/state/reset`、
  `/reset`）：在装阻尼复位为初值 0，返回最新状态。便于验收脚本在不重启
  容器的情况下重建“初态”。
- `GET /healthz`（别名 `/health`、`/api/health`）：健康检查，含
  `installed_gamma` 与 `peak_rss_kib`；`GET /` 为中文说明页。

### 5.4 `POST /api/modes`（旧接口，保持兼容）

请求体字段（`points` 两个测点或 `p1/p2`；`cells` 16/32；`partition`
0/0.5/1；`group_tolerance` 默认 0.01）与响应结构（顶层与 `group` 内双份
字段、`frequencies/angular_frequencies/omegas`、`dimension/dim`、
`min_amplitude/minimum_amplitude` 等别名）与旧版完全一致，详见
`src/api_json.hpp` 与 `examples/request-*.json`。测点落在隔板段上返回 400。

---

## 6. 命令行台架与库链接

### 6.1 CLI

```bash
./build/acoustic-bench version
./build/acoustic-bench selftest          # 原模态 13 项验收（退出码 0/1）
./build/acoustic-bench harmonic-test     # 新谐响应 13 项锚点验收（退出码 0/1）
./build/acoustic-bench rss               # 模态三工况 RSS 闸门
./build/acoustic-bench rss-harmonic      # 谐响应重负载 RSS 闸门

# 新端点的一次性 CLI 等价物（JSON 同 HTTP 请求体；输出同构 JSON）
./build/acoustic-bench calibrate examples/request-calibrate-no-plate.json
echo '{"cells":32,"partition":0.5,"gamma":1.5534,"omegas":[2]}' \
  | ./build/acoustic-bench sweep
# 旧模态 JSON 评估仍可用
./build/acoustic-bench json examples/request-half-plate.json
```

### 6.2 链接求解库

服务与台架链接同一个库；公开头文件 `include/acoustic_solver.hpp` 只依赖
标准 C++17。静态库 `build/libacoustic_solver.a`、动态库
`build/libacoustic_solver.so` 均包含模态与谐响应两套实现。

```bash
# 模态示例（旧）
g++ -O2 -std=c++17 -Iinclude examples/link_example.cpp \
    build/libacoustic_solver.a -lpthread -o build/link_example
# 谐响应示例（新，含全部新锚点断言）
g++ -O2 -std=c++17 -Iinclude examples/harmonic_example.cpp \
    build/libacoustic_solver.a -lpthread -static-libstdc++ -static-libgcc \
    -o build/harmonic_example
```

谐响应库用法：

```cpp
#include "acoustic_solver.hpp"
using namespace acoustic;

// 单次求值
HarmonicRequest hr;
hr.cells_per_side = 32; hr.partition_length = 0.0;
hr.omega = 3.0; hr.gamma = 1.5534;
HarmonicResult h = harmonicResponse(hr);   // h.right_rms

// 标定（纯函数；是否“设为在装值”由调用方按 status 决定）
CalibrationRequest cr;
cr.cells_per_side = 32; cr.partition_length = 0.0;
cr.omega = 3.0; cr.target = 0.42;
CalibrationResult r = calibrateDamping(cr);
if (r.status == CalibrationStatus::Unique) {
    double installed = r.gamma;            // ≈ 1.5534（N=32）
} else if (r.status == CalibrationStatus::MultipleSolutions) {
    // r.gammas 给出全部根，例如 ω=2.5/target=0.272 -> {0.7772, 2.7863}
} else { /* NoSolution，例如 ω=2.5/target=0.25 */ }

// 扫频（在装 γ 由调用方持有）
SweepRequest sr;
sr.cells_per_side = 32; sr.partition_length = 0.5;
sr.gamma = installed; sr.omegas = {2.0};
SweepResult sw = sweepResponse(sr);        // sw.points[i].right_rms ≈ 1.239
```

或用 CMake：`cmake -S . -B build-cmake && cmake --build build-cmake -j`，
`ctest --test-dir build-cmake --output-on-failure` 运行
`acceptance_selftest`、`harmonic_acceptance`、`rss_limit`、
`harmonic_rss_limit`。

---

## 7. 输入校验与可观测性

- `cells` 仅接受 16/32；`partition` 仅接受 0/0.5/1；谐响应 `omega` 与
  sweep 每个 ω 必须为有限数且 `0<ω≤8`；sweep ω 数量 1..64；calibrate
  必须给出 `omega` 与有限 `target`；γ 搜索区间固定 [0,8]。违规返回 400
  并给出中文原因。
- 服务在 stderr 记录每次请求的路径、格数、板长、ω/target、标定分类与
  全部根、求值次数、库耗时、总耗时与进程 RSS；响应体含
  `solve_seconds`、`evaluations`（标定）与 `peak_rss_kib/mib`。
- `scripts/run_checks.sh` 六阶段全量核验（构建 → 两个链接示例 → 模态
  自检 → 谐响应自检 → 两个 RSS 闸门 → 临时端口 18080 的 HTTP 有状态
  验收），任一步失败即非零退出；`scripts/http_acceptance.py` 也可单独
  指向任意已运行的服务：`python3 -I scripts/http_acceptance.py http://host:port`。
