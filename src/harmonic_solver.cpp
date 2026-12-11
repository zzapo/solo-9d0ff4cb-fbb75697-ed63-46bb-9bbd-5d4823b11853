// =============================================================================
// harmonic_solver.cpp — 受迫阻尼谐响应 + 阻尼标定/扫频实现（无第三方依赖）
//
// 与 acoustic_solver.cpp 的模态库共用同一套单元中心有限体积离散与隔板
// 去耦合约定：
//   - N×N 单元，h=1/N，k=j*N+i，单元中心 ((i+0.5)h,(j+0.5)h)；
//   - 方程 -Δp - (ω² + iωγ(y)) p = 0；上半单元行 j≥N/2 取 γ=在装值，
//     下半行 γ=0；
//   - 左壁下半段 (i=0, j<N/2) 给定 -∂p/∂x=1，FV/ ghost-cell 离散后
//     系统右端 b_k = 1/h = N；其余外壁与隔板零通量（删除对应跨面耦合）；
//   - 右舱 x≥1/2 = 列 i≥N/2 的全部单元，指标 P = sqrt(mean |p|²)。
//
// 线性求解利用矩阵的块三对角结构（按 y 向单元行分 N 个 N×N 对角块，
// 块内为 x 向三对角，块间 y 耦合恒为 -cI），块 Thomas 前推 + 块内
// 复数部分主元 LU，回代得全场；所有工作缓冲在模型对象内复用，单次
// 求值无堆分配。复数使用自带的内联 Cx（避免 std::complex 在重 LU 路径
// 上调用 libgcc 的 __muldc3/__divdc3）。
//
// 标定：固定 ω，在 γ∈[0,8] 上均匀扫描 P(γ)-target，异号括号二分精化，
// 另对扫描得到的局部切触极值做黄金分割复核；全部根去重后按
// 0 / 1 / ≥2 分类为 NoSolution / Unique / MultipleSolutions。
// =============================================================================

#include "acoustic_solver.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <string>
#include <vector>

namespace acoustic {

namespace {

// 轻量复数（全部内联，确定性浮点）。
struct Cx {
    double re = 0.0;
    double im = 0.0;
    Cx() = default;
    Cx(double r, double i) : re(r), im(i) {}
};

inline Cx operator+(const Cx& a, const Cx& b) { return Cx(a.re + b.re, a.im + b.im); }
inline Cx operator-(const Cx& a, const Cx& b) { return Cx(a.re - b.re, a.im - b.im); }
inline Cx operator*(const Cx& a, const Cx& b) {
    return Cx(a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re);
}
inline Cx operator/(const Cx& a, const Cx& b) {
    const double den = b.re * b.re + b.im * b.im;
    return Cx((a.re * b.re + a.im * b.im) / den,
              (a.im * b.re - a.re * b.im) / den);
}
inline Cx& operator+=(Cx& a, const Cx& b) { a.re += b.re; a.im += b.im; return a; }
inline Cx& operator-=(Cx& a, const Cx& b) { a.re -= b.re; a.im -= b.im; return a; }
inline double cxAbs(const Cx& z) { return std::sqrt(z.re * z.re + z.im * z.im); }
inline double cxNorm2(const Cx& z) { return z.re * z.re + z.im * z.im; }

constexpr double kGammaMin = 0.0;
constexpr double kGammaMax = 8.0;
constexpr int kMaxSweepPoints = 64;
constexpr int kScanIntervals = 1000;  // γ 扫描间隔数（步长 8/1000 = 0.008）；
                                      // 扫描只负责定位异号括号，根精度由二分保证
constexpr double kRootDedup = 1.0e-6;

double nowSeconds() {
    return std::chrono::duration<double>(
        std::chrono::steady_clock::now().time_since_epoch()).count();
}

void validateGridPlateOmega(int N, double L, double omega) {
    if (N != 16 && N != 32)
        throw std::invalid_argument(
            "cells_per_side: 谐响应接口仅支持 16 或 32（任务约定每边格数）");
    if (!std::isfinite(L) ||
        !(std::fabs(L) < 1.0e-12 || std::fabs(L - 0.5) < 1.0e-12 ||
          std::fabs(L - 1.0) < 1.0e-12))
        throw std::invalid_argument(
            "partition_length: 仅支持 0、0.5 或 1（隔板长度）");
    if (!std::isfinite(omega) || omega <= 0.0 || omega > 8.0)
        throw std::invalid_argument("omega: 必须满足 0 < ω ≤ 8");
}

// ---------------------------------------------------------------------------
// 块三对角复数求解器（一个模型对象对应固定 N、L；重复求值复用缓冲）。
// ---------------------------------------------------------------------------
class BlockHarmonicSolver {
public:
    const int N;
    const double h;
    const double c;
    const int nwall;

    std::vector<std::vector<Cx>> LU;     // 每个 Schur 块 C_j 的 LU 因子，N×N
    std::vector<std::vector<int>> piv;   // 块内部分主元置换
    std::vector<std::vector<Cx>> d;      // 前推变换后的块右端 d_j
    std::vector<Cx> invPrev;             // 上一块逆 C_{j-1}^{-1}，N×N
    std::vector<Cx> work;                // 块级工作向量 N
    std::vector<Cx> field;               // 全场解 n=N*N

    BlockHarmonicSolver(int N_, double L)
        : N(N_), h(1.0 / static_cast<double>(N_)),
          c(1.0 / (h * h)), nwall(static_cast<int>(std::lround(L * N_))),
          LU(static_cast<size_t>(N_), std::vector<Cx>(static_cast<size_t>(N_) * N_)),
          piv(static_cast<size_t>(N_), std::vector<int>(N_)),
          d(static_cast<size_t>(N_), std::vector<Cx>(N_, Cx(0.0, 0.0))),
          invPrev(static_cast<size_t>(N_) * N_, Cx(0.0, 0.0)),
          work(N_), field(static_cast<size_t>(N_) * N_) {
        if (N_ < 4) throw std::invalid_argument("格数过小");
    }

    /// 隔板覆盖的竖直面：左面单元为 (N/2-1, j) 且 j<nwall。
    bool wallFaceLeftCell(int i, int j) const {
        return i == N / 2 - 1 && j >= 0 && j < nwall;
    }

    static bool luFactor(std::vector<Cx>& M, int m, std::vector<int>& p) {
        p.resize(m);
        for (int k = 0; k < m; ++k) {
            int pr = k;
            double mx = cxAbs(M[static_cast<size_t>(k) * m + k]);
            for (int i = k + 1; i < m; ++i) {
                const double v = cxAbs(M[static_cast<size_t>(i) * m + k]);
                if (v > mx) { mx = v; pr = i; }
            }
            p[k] = pr;
            if (mx < 1.0e-300) return false;
            if (pr != k) {
                for (int j = 0; j < m; ++j)
                    std::swap(M[static_cast<size_t>(k) * m + j],
                              M[static_cast<size_t>(pr) * m + j]);
            }
            const Cx pv = M[static_cast<size_t>(k) * m + k];
            for (int i = k + 1; i < m; ++i) {
                const Cx lik = M[static_cast<size_t>(i) * m + k] / pv;
                M[static_cast<size_t>(i) * m + k] = lik;
                for (int j = k + 1; j < m; ++j)
                    M[static_cast<size_t>(i) * m + j] -=
                        lik * M[static_cast<size_t>(k) * m + j];
            }
        }
        return true;
    }

    static void luSolve(const std::vector<Cx>& LUM,
                        const std::vector<int>& p, int m,
                        std::vector<Cx>& x) {
        for (int k = 0; k < m; ++k)
            if (p[k] != k) std::swap(x[k], x[p[k]]);
        for (int i = 0; i < m; ++i) {
            Cx s = x[i];
            for (int j = 0; j < i; ++j)
                s -= LUM[static_cast<size_t>(i) * m + j] * x[j];
            x[i] = s;
        }
        for (int i = m - 1; i >= 0; --i) {
            Cx s = x[i];
            for (int j = i + 1; j < m; ++j)
                s -= LUM[static_cast<size_t>(i) * m + j] * x[j];
            x[i] = s / LUM[static_cast<size_t>(i) * m + i];
        }
    }

    /// 构造第 j 个行块的对角块 D_j = 离散 -Δ 的 x/对角部分 - diag(q)。
    void fillDiagonalBlock(std::vector<Cx>& D, int j, double omega, double gamma) const {
        const double gj = (j >= N / 2) ? gamma : 0.0;  // 上半腔铺棉
        const Cx q(omega * omega, omega * gj);         // ω² + iωγ
        std::fill(D.begin(), D.end(), Cx(0.0, 0.0));
        for (int i = 0; i < N; ++i) {
            double diag = 2.0 * c;  // 两个 y 向邻面（边界再扣减）
            if (i > 0 && !wallFaceLeftCell(i - 1, j)) {
                D[static_cast<size_t>(i) * N + (i - 1)] = Cx(-c, 0.0);
                diag += c;
            }
            if (i < N - 1 && !wallFaceLeftCell(i, j)) {
                D[static_cast<size_t>(i) * N + (i + 1)] = Cx(-c, 0.0);
                diag += c;
            }
            if (j == 0) diag -= c;        // 底边 Neumann 缺省 y 邻接
            if (j == N - 1) diag -= c;    // 顶边 Neumann 缺省 y 邻接
            D[static_cast<size_t>(i) * N + i] = Cx(diag, 0.0) - q;
        }
    }

    /// 求解 M(ω,γ) p = b，返回右舱 RMS。
    double evaluate(double omega, double gamma) {
        // 右端：左壁下半段源 -∂p/∂x=1 -> b_{i=0,j<N/2} = 1/h = N。
        for (int j = 0; j < N; ++j)
            for (int i = 0; i < N; ++i)
                d[j][i] = (j < N / 2 && i == 0) ? Cx(N, 0.0) : Cx(0.0, 0.0);

        // C_0 = D_0
        fillDiagonalBlock(LU[0], 0, omega, gamma);
        if (!luFactor(LU[0], N, piv[0]))
            throw std::runtime_error("谐响应求解失败：首块 LU 主元为零（ω 可能恰为无阻尼共振）");

        for (int j = 1; j < N; ++j) {
            // invPrev = C_{j-1}^{-1}：用 N 个单位右端复用 LU 因子求解。
            std::fill(invPrev.begin(), invPrev.end(), Cx(0.0, 0.0));
            for (int col = 0; col < N; ++col) {
                std::fill(work.begin(), work.end(), Cx(0.0, 0.0));
                work[col] = Cx(1.0, 0.0);
                luSolve(LU[j - 1], piv[j - 1], N, work);
                for (int r = 0; r < N; ++r)
                    invPrev[static_cast<size_t>(r) * N + col] = work[r];
            }
            // y = C_{j-1}^{-1} d_{j-1}
            for (int i = 0; i < N; ++i) work[i] = d[j - 1][i];
            luSolve(LU[j - 1], piv[j - 1], N, work);

            // C_j = D_j - B_{j,j-1} C_{j-1}^{-1} B_{j-1,j}
            //     = D_j - c^2 C_{j-1}^{-1}（y 向块耦合恒为 -cI）
            fillDiagonalBlock(LU[j], j, omega, gamma);
            for (size_t t = 0; t < invPrev.size(); ++t)
                LU[j][t] -= Cx(c * c, 0.0) * invPrev[t];
            if (!luFactor(LU[j], N, piv[j]))
                throw std::runtime_error("谐响应求解失败：块 LU 主元为零");

            // d_j = b_j - B_{j,j-1} C_{j-1}^{-1} d_{j-1} = b_j + c y
            for (int i = 0; i < N; ++i)
                d[j][i] = ((j < N / 2 && i == 0) ? Cx(N, 0.0) : Cx(0.0, 0.0))
                        + Cx(c, 0.0) * work[i];
        }

        // 块回代
        for (int i = 0; i < N; ++i) work[i] = d[N - 1][i];
        luSolve(LU[N - 1], piv[N - 1], N, work);
        for (int i = 0; i < N; ++i) field[static_cast<size_t>(N - 1) * N + i] = work[i];
        for (int j = N - 2; j >= 0; --j) {
            for (int i = 0; i < N; ++i)
                work[i] = d[j][i] + Cx(c, 0.0) * field[static_cast<size_t>(j + 1) * N + i];
            luSolve(LU[j], piv[j], N, work);
            for (int i = 0; i < N; ++i)
                field[static_cast<size_t>(j) * N + i] = work[i];
        }

        // 右舱 x≥1/2：列 i = N/2 .. N-1（单元中心均在 x≥1/2 一侧）。
        double sum = 0.0;
        int count = 0;
        for (int j = 0; j < N; ++j)
            for (int i = N / 2; i < N; ++i) {
                sum += cxNorm2(field[static_cast<size_t>(j) * N + i]);
                ++count;
            }
        return std::sqrt(sum / static_cast<double>(count));
    }
};

// ---------------------------------------------------------------------------
// 根枚举
// ---------------------------------------------------------------------------
void addUniqueRoot(std::vector<double>& roots, double r) {
    for (double x : roots)
        if (std::fabs(x - r) <= kRootDedup) return;
    roots.push_back(r);
}

/// 二分精化异号括号 [a,b]（f(a)=fa）。
double bisectRoot(BlockHarmonicSolver& m, double w, double target,
                  double a, double b, double fa, int& evals) {
    for (int it = 0; it < 80; ++it) {
        const double mid = 0.5 * (a + b);
        const double fm = m.evaluate(w, mid) - target;
        ++evals;
        if ((fa <= 0.0 && fm <= 0.0) || (fa >= 0.0 && fm >= 0.0)) {
            a = mid;
            fa = fm;
        } else {
            b = mid;
        }
        if (b - a < 1.0e-12) break;
    }
    return 0.5 * (a + b);
}

/// 黄金分割求 P(γ) 在 [lo,hi] 上的极值位置（isMin=true 求最小）。
double goldenExtremum(BlockHarmonicSolver& m, double w,
                      double lo, double hi, bool isMin, int& evals) {
    const double gr = (std::sqrt(5.0) - 1.0) / 2.0;  // ≈0.618
    double a = lo, b = hi;
    double c = b - gr * (b - a);
    double d = a + gr * (b - a);
    double fc = m.evaluate(w, c); ++evals;
    double fd = m.evaluate(w, d); ++evals;
    for (int it = 0; it < 60; ++it) {
        const bool keepLeft = isMin ? (fc < fd) : (fc > fd);
        if (keepLeft) {
            b = d; d = c; fd = fc;
            c = b - gr * (b - a); fc = m.evaluate(w, c); ++evals;
        } else {
            a = c; c = d; fc = fd;
            d = a + gr * (b - a); fd = m.evaluate(w, d); ++evals;
        }
        if (b - a < 1.0e-12) break;
    }
    return 0.5 * (a + b);
}

/// 枚举 P(γ)=target 在 [0,8] 的全部根（升序去重）。
std::vector<double> enumerateRoots(BlockHarmonicSolver& m, double w,
                                   double target, int& evals) {
    const int K = kScanIntervals;
    std::vector<double> pv(static_cast<size_t>(K) + 1);
    for (int k = 0; k <= K; ++k) {
        const double g = kGammaMin +
            (kGammaMax - kGammaMin) * static_cast<double>(k) / K;
        pv[k] = m.evaluate(w, g);
        ++evals;
    }

    std::vector<double> roots;
    auto gammaAt = [&](int k) {
        return kGammaMin + (kGammaMax - kGammaMin) * static_cast<double>(k) / K;
    };

    // 1) 异号括号 -> 二分。
    for (int k = 0; k < K; ++k) {
        const double g0 = gammaAt(k), g1 = gammaAt(k + 1);
        const double f0 = pv[k] - target;
        const double f1 = pv[k + 1] - target;
        if (f0 == 0.0) addUniqueRoot(roots, g0);
        if ((f0 <= 0.0 && f1 >= 0.0) || (f0 >= 0.0 && f1 <= 0.0)) {
            if (f0 == 0.0) continue;  // 端点根已记录
            const double r = bisectRoot(m, w, target, g0, g1, f0, evals);
            addUniqueRoot(roots, r);
        }
    }
    if (pv[K] - target == 0.0) addUniqueRoot(roots, kGammaMax);

    // 2) 扫描网格上的局部切触极值（P 与 target 相切而不变号）复核。
    for (int k = 1; k < K; ++k) {
        const bool isMin = (pv[k] <= pv[k - 1] && pv[k] <= pv[k + 1]);
        const bool isMax = (pv[k] >= pv[k - 1] && pv[k] >= pv[k + 1]);
        if (!isMin && !isMax) continue;
        const double gs = goldenExtremum(m, w, gammaAt(k - 1), gammaAt(k + 1),
                                        isMin, evals);
        const double ps = m.evaluate(w, gs);
        ++evals;
        const double touchTol = 1.0e-9 * std::max(1.0, std::fabs(target));
        if (std::fabs(ps - target) <= touchTol)
            addUniqueRoot(roots, gs);
    }

    std::sort(roots.begin(), roots.end());
    // 再做一次邻近合并（二分根与切触根可能几乎重合）。
    std::vector<double> merged;
    for (double r : roots) {
        if (merged.empty() || std::fabs(r - merged.back()) > kRootDedup)
            merged.push_back(r);
        else
            merged.back() = 0.5 * (merged.back() + r);
    }
    return merged;
}

}  // namespace

// ---------------------------------------------------------------------------
// 公开 API
// ---------------------------------------------------------------------------

HarmonicResult harmonicResponse(const HarmonicRequest& req) {
    validateGridPlateOmega(req.cells_per_side, req.partition_length, req.omega);
    if (!std::isfinite(req.gamma) || req.gamma < kGammaMin || req.gamma > kGammaMax)
        throw std::invalid_argument("gamma: 求值阻尼需为有限数且在 [0,8] 内");

    const double t0 = nowSeconds();
    BlockHarmonicSolver solver(req.cells_per_side, req.partition_length);
    const double p = solver.evaluate(req.omega, req.gamma);
    HarmonicResult out;
    out.right_rms = p;
    out.right_cell_count = req.cells_per_side * req.cells_per_side / 2;
    out.solve_seconds = nowSeconds() - t0;
    return out;
}

CalibrationResult calibrateDamping(const CalibrationRequest& req) {
    validateGridPlateOmega(req.cells_per_side, req.partition_length, req.omega);
    if (!std::isfinite(req.target))
        throw std::invalid_argument("target: 目标声压必须是有限数");

    const double t0 = nowSeconds();
    BlockHarmonicSolver solver(req.cells_per_side, req.partition_length);
    int evals = 0;
    std::vector<double> roots = enumerateRoots(solver, req.omega, req.target, evals);

    CalibrationResult out;
    out.target = req.target;
    out.omega = req.omega;
    out.cells_per_side = req.cells_per_side;
    out.partition_length = req.partition_length;
    out.gammas = std::move(roots);
    out.evaluations = evals;
    out.solve_seconds = nowSeconds() - t0;

    if (out.gammas.empty()) {
        out.status = CalibrationStatus::NoSolution;
        out.gamma = 0.0;
        out.achieved_pressure = 0.0;
    } else if (out.gammas.size() == 1) {
        out.status = CalibrationStatus::Unique;
        out.gamma = out.gammas[0];
        out.achieved_pressure = solver.evaluate(req.omega, out.gamma);
        ++out.evaluations;
    } else {
        out.status = CalibrationStatus::MultipleSolutions;
        out.gamma = 0.0;
        out.achieved_pressure = 0.0;
    }
    return out;
}

SweepResult sweepResponse(const SweepRequest& req) {
    validateGridPlateOmega(req.cells_per_side, req.partition_length, 1.0);  // 校验 N/L
    if (!std::isfinite(req.gamma) || req.gamma < kGammaMin || req.gamma > kGammaMax)
        throw std::invalid_argument("gamma: 在装阻尼需为有限数且在 [0,8] 内");
    if (req.omegas.empty())
        throw std::invalid_argument("omegas: 扫频至少需要 1 个 ω");
    if (static_cast<int>(req.omegas.size()) > kMaxSweepPoints)
        throw std::invalid_argument("omegas: 一次扫频最多 64 个 ω");
    for (double w : req.omegas) {
        if (!std::isfinite(w) || w <= 0.0 || w > 8.0)
            throw std::invalid_argument("omegas: 每个 ω 必须满足 0 < ω ≤ 8");
    }

    const double t0 = nowSeconds();
    BlockHarmonicSolver solver(req.cells_per_side, req.partition_length);
    SweepResult out;
    out.gamma = req.gamma;
    out.cells_per_side = req.cells_per_side;
    out.partition_length = req.partition_length;
    out.points.reserve(req.omegas.size());
    for (double w : req.omegas) {
        SweepPoint pt;
        pt.omega = w;
        pt.right_rms = solver.evaluate(w, req.gamma);
        out.points.push_back(pt);
    }
    out.solve_seconds = nowSeconds() - t0;
    return out;
}

}  // namespace acoustic
