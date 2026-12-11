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

/// 库版本字符串。
const char* version();

/// 方便台架/测试使用的两个规定测点。
inline std::vector<Point> benchmarkPoints() {
    return {{0.25, 0.25}, {0.25, 0.75}};
}

}  // namespace acoustic

#endif  // ACOUSTIC_SOLVER_HPP
