// =============================================================================
// acoustic_solver.hpp
//
// 二维无损刚壁（Neumann）方腔声学模态求解库。
//
// 物理模型（与任务约定一致）：
//   - 方腔边长 S = 1，声速 c = 1；域 Ω = [0,1] × [0,1]。
//   - 刚性隔板从底边中点 (1/2, 0) 竖直向上伸出，长度 L ∈ {0, 1/2, 1}
//     （L=0 无板；L=1 全长隔板，把方腔切成两个 1/2 × 1 的独立半腔）。
//   - 边界全部为刚性壁：∂p/∂n = 0（Neumann）。
//   - 求解 Helmholtz 特征问题  -Δ p = ω² p，ω 为角频率。
//
// 离散方法：
//   - 每边 N 个格（N = 16 或 32）的单元中心有限体积 / 五点差分，
//     步长 h = 1/N；隔板与网格面重合，其两侧面按零通量（刚性壁）处理，
//     即删除隔板覆盖面上的跨面耦合。
//   - 特征值用 Householder 三对角化 + Sturm 序列二分求得（确定性、无迭代
//     收敛调参）；组内特征向量用移位块反迭代在三对角矩阵上求子空间，
//     再经 Householder 变换回物理网格。
//
// 模态组定义：
//   略去全部零频（常数模态；全长隔板时为两个半腔各一个常数模态），
//   取满足 |ω − ω_min| ≤ group_tolerance（默认 0.01）的整组模态。
//
// 最小合成幅值：
//   每个组内模态按 ∫_Ω |φ_m|² dA = 1 归一（离散为 h² Σ_i φ_m(i)² = 1）。
//   组内任意单位能量组合 c（‖c‖₂ = 1，模态正交故总场能量恒为 1）在
//   两个测点处的声压实为 E c（E 为 测点数 × 组维数 的求值矩阵）。
//   所求“两点最小合成幅值（欧氏范数）”即 σ_min(E)。
//
// 本头文件只暴露标准 C++17 类型，不依赖任何第三方库；服务程序与台架
// 程序链接同一个静态/动态库即可。
// =============================================================================

#ifndef ACOUSTIC_SOLVER_HPP
#define ACOUSTIC_SOLVER_HPP

#include <string>
#include <vector>

namespace acoustic {

/// 腔内测点（坐标与方腔同尺度，方腔为 [0,1]×[0,1]）。
struct Point {
    double x = 0.0;
    double y = 0.0;
};

/// 求解请求。
struct Request {
    /// 一对（或多个）腔内测点；布点 API 固定使用两个点。
    std::vector<Point> points;

    /// 每边格数 N，任务只要求 16 或 32；库本身接受任意 >= 4 的偶数。
    int cells_per_side = 32;

    /// 隔板长度（相对方腔边长），取 0.0、0.5 或 1.0。
    double partition_length = 0.0;

    /// 模态组频率窗口（角频率），默认 0.01。
    double group_tolerance = 0.01;
};

/// 模态组求解结果。
struct GroupResult {
    /// 组内角频率，升序（含近简并的重复值）。
    std::vector<double> frequencies;

    /// 组维数 = frequencies.size()（整组模态数）。
    int dimension = 0;

    /// 全腔声压平方积分归一为 1 时，组内声场在测点处的最小合成幅值
    /// （求值矩阵的最小奇异值）。
    double min_amplitude = 0.0;

    /// 求解耗时（秒），仅覆盖库内矩阵构造与特征求解，不含 JSON/HTTP。
    double solve_seconds = 0.0;

    /// 被略去的零频模态个数（连通域为 1；全长隔板为 2）。
    int zero_mode_count = 0;

    /// 最低非零角频率（= frequencies.front()）。
    double lowest_frequency = 0.0;
};

/// 求解一次布点评估。
///
/// 抛出 std::invalid_argument：参数非法（格数不支持、隔板长度非法、
/// 测点越界或落在隔板上、测点数为 0 等）。
GroupResult solve(const Request& request);

// ===========================================================================
// 受迫阻尼谐响应（吸声棉标定 / 隔板扫频）
//
// 物理模型（任务约定）：
//   方腔 [0,1]×[0,1]，隔板与格网同模态部分一致（L=0/0.5/1，N=16/32）。
//   上半腔 y≥1/2 铺吸声棉，阻尼系数 γ 在上半单元行（j≥N/2）取给定值，
//   下半腔 y<1/2 γ=0。复 Helmholtz 方程：
//       -Δp - (ω² + i ω γ(y)) p = 0。
//   左壁下半段（x=0, 0≤y≤1/2）给定 -∂p/∂x = 1（单元中心 FV 离散后
//   对应 RHS b_k = 1/h = N）；其余外壁与隔板零通量（与模态矩阵相同的
//   去耦合处理）。
//   右舱声压指标：右半区 x≥1/2（即 i≥N/2 的 N/2×N 个单元）
//       P_right = sqrt( (1/M) Σ_{k∈右舱} |p_k|² )。
//
// 离散求解：复矩阵为块三对角（按 y 向单元行分 N 个 N×N 对角块，
// y 向耦合为 -cI），用块 Thomas + 块内复数部分主元 LU，确定性、
// 无迭代收敛参数；N=32 单次求值为毫秒级，内存约 1 MiB 量级。
// ===========================================================================

/// 单次谐响应求值请求（γ 为本次求值使用的上半腔阻尼）。
struct HarmonicRequest {
    /// 每边格数，仅支持 16 或 32。
    int cells_per_side = 32;

    /// 隔板长度，仅支持 0.0、0.5、1.0。
    double partition_length = 0.0;

    /// 角频率 ω，必须满足 0 < ω ≤ 8。
    double omega = 3.0;

    /// 上半腔阻尼 γ（求值用），标定/扫频的在装值由服务端状态持有。
    double gamma = 0.0;
};

/// 单次谐响应结果。
struct HarmonicResult {
    /// 右舱 x≥1/2 的 |p|² 均值平方根。
    double right_rms = 0.0;

    /// 右舱参与平均的单元数（= N²/2）。
    int right_cell_count = 0;

    /// 库内求解耗时（秒），不含 JSON/HTTP。
    double solve_seconds = 0.0;
};

/// 求一次受迫阻尼谐响应的右舱声压。
/// 抛出 std::invalid_argument：格数/板长/ω/γ 非法。
HarmonicResult harmonicResponse(const HarmonicRequest& request);

/// 标定结果分类。
enum class CalibrationStatus {
    /// [0,8] 内恰有一个阻尼使 P_right(γ)=target，已作为唯一解返回。
    Unique,
    /// [0,8] 内存在两个或更多不同阻尼满足目标（gammas 给出全部根）。
    MultipleSolutions,
    /// [0,8] 内没有任何阻尼满足目标。
    NoSolution
};

/// /calibrate 请求（单 ω + 单目标；搜索区间固定 0≤γ≤8）。
struct CalibrationRequest {
    int cells_per_side = 32;
    double partition_length = 0.0;
    double omega = 3.0;    // 0 < ω ≤ 8
    double target = 0.42; // 目标右舱声压（正数）
};

/// /calibrate 纯数值结果（不持有服务端“在装值”状态；状态由调用方更新）。
struct CalibrationResult {
    CalibrationStatus status = CalibrationStatus::NoSolution;

    /// status==Unique 时的唯一阻尼；其余情况为 0。
    double gamma = 0.0;

    /// 扫描+精化得到的全部不同根（升序）；Unique 时长度 1，
    /// MultipleSolutions 时长度 ≥2，NoSolution 时为空。
    std::vector<double> gammas;

    /// 目标值与工况回显。
    double target = 0.0;
    double omega = 0.0;
    int cells_per_side = 0;
    double partition_length = 0.0;

    /// 唯一根处实际算出的右舱声压（应≈target）。
    double achieved_pressure = 0.0;

    /// 根枚举累计的 P(γ) 求值次数（可观测性）。
    int evaluations = 0;

    /// 库内耗时（秒）。
    double solve_seconds = 0.0;
};

/// 在 0≤γ≤8 上枚举 P_right(γ)=target 的全部根并分类。
///
/// 全局均匀扫描（含切触极值检测）定位所有异号括号，再对每个括号做
/// 确定性二分精化；根之间按 1e-7 去重。本函数不修改任何全局状态，
/// 调用方（HTTP 服务/CLI）仅在 status==Unique 时把 gamma 设为在装值。
/// 抛出 std::invalid_argument：格数/板长/ω/目标非法。
CalibrationResult calibrateDamping(const CalibrationRequest& request);

/// /sweep 请求：在给定在装阻尼下求 1..64 个 ω 的右舱声压。
struct SweepRequest {
    int cells_per_side = 32;
    double partition_length = 0.0;

    /// 在装阻尼 γ（服务端当前值，初值 0）。
    double gamma = 0.0;

    /// 角频率列表，长度 1..64，每个满足 0<ω≤8；顺序即返回顺序。
    std::vector<double> omegas;
};

struct SweepPoint {
    double omega = 0.0;
    double right_rms = 0.0;
};

struct SweepResult {
    std::vector<SweepPoint> points;
    double gamma = 0.0;
    int cells_per_side = 0;
    double partition_length = 0.0;
    double solve_seconds = 0.0;
};

/// 按在装阻尼对一组 ω 逐点求右舱声压。
/// 抛出 std::invalid_argument：参数非法或 ω 列表长度不在 1..64。
SweepResult sweepResponse(const SweepRequest& request);

/// 库版本字符串。
const char* version();

/// 方便台架/测试使用的两个规定测点。
inline std::vector<Point> benchmarkPoints() {
    return {{0.25, 0.25}, {0.25, 0.75}};
}

}  // namespace acoustic

#endif  // ACOUSTIC_SOLVER_HPP
