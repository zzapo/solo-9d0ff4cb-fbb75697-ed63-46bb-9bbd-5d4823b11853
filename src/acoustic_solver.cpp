// =============================================================================
// acoustic_solver.cpp — 二维刚壁声学模态求解库实现（无第三方依赖，C++17）
//
// 数值链路（均已用解析解/稠密参考解核对）：
//   1. 单元中心有限体积离散 Neumann 拉普拉斯，隔板覆盖面去耦合；
//   2. 稠密对称矩阵 -> Householder 三对角化（反射器紧凑存储）；
//   3. Sturm 序列二分求全部特征值（确定性）；
//   4. 组内特征子空间：对移位三对角矩阵做块反迭代（稠密 LU 求解 T 的
//      移位副本，仅 g 个向量），MGS 正交化；
//   5. Householder 反变换回网格，按 h^2 求积归一；
//   6. 测点双线性插值，构造求值矩阵 E（m×g），σ_min(E) 即最小合成幅值。
// =============================================================================

#include "acoustic_solver.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <limits>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

namespace acoustic {

namespace {

constexpr double kPi = 3.14159265358979323846;
constexpr double kZeroOmega = 1.0e-4;  // 低于此角频率视为离散零频（数值零 ~1e-6）

// ---------------------------------------------------------------------------
// 1. 有限体积 / 五点差分矩阵（单元中心，N×N 个单元，h = 1/N）
//    索引 k = j*N + i；单元中心 ((i+0.5)/N, (j+0.5)/N)。
//    隔板 x = 1/2 与面 i = N/2-1 | N/2 重合；长度 L 覆盖第 j = 0..round(LN)-1
//    行的竖直面（每段面 y ∈ [j/N,(j+1)/N]）。覆盖面上零通量 => 删除耦合。
// ---------------------------------------------------------------------------
void buildMatrix(std::vector<double>& A, int N, double L) {
    const int n = N * N;
    const double h = 1.0 / static_cast<double>(N);
    const double c = 1.0 / (h * h);
    A.assign(static_cast<size_t>(n) * n, 0.0);

    const int nwall = static_cast<int>(std::lround(L * N));
    auto id = [N](int i, int j) -> size_t { return static_cast<size_t>(j) * N + i; };
    // 以“左面单元”标识被隔板覆盖的竖直面：左面单元为 (N/2-1, j)。
    auto wallFaceLeftCell = [&](int i, int j) {
        return i == N / 2 - 1 && j >= 0 && j < nwall;
    };

    for (int j = 0; j < N; ++j) {
        for (int i = 0; i < N; ++i) {
            const size_t k = id(i, j);
            double diag = 0.0;
            // x 方向：左邻面
            if (i > 0 && !wallFaceLeftCell(i - 1, j)) {
                A[id(i - 1, j) * n + k] = -c;  // 对称位置由邻行各自写入
                diag += c;
            }
            // x 方向：右邻面
            if (i < N - 1 && !wallFaceLeftCell(i, j)) {
                A[id(i + 1, j) * n + k] = -c;
                diag += c;
            }
            // y 方向（外边界为 Neumann 零通量，边界单元自然缺省该邻接）
            if (j > 0) {
                A[id(i, j - 1) * n + k] = -c;
                diag += c;
            }
            if (j < N - 1) {
                A[id(i, j + 1) * n + k] = -c;
                diag += c;
            }
            A[k * n + k] = diag;
        }
    }
}

// ---------------------------------------------------------------------------
// 2. Householder 三对角化
//    H_k = I - beta u u^T，u 仅作用于尾指标 k+1..n-1；
//    反射器向量紧凑存储（u[t] 对应坐标 i = k+1+t）。
//    约化后 d[i] = T[i,i]，e[i] = T[i,i+1]。
// ---------------------------------------------------------------------------
struct HRefl {
    int k = 0;
    double beta = 0.0;          // 0 表示该步无反射（退化）
    std::vector<double> u;      // 长度 n-k-1
};

void tridiagonalize(std::vector<double>& A, int n,
                    std::vector<double>& d, std::vector<double>& e,
                    std::vector<HRefl>& Hs) {
    d.assign(n, 0.0);
    e.assign(n, 0.0);
    Hs.clear();
    Hs.reserve(n);
    std::vector<double> p(n);

    for (int k = 0; k < n - 1; ++k) {
        const int m = n - k - 1;  // 尾向量长度（坐标 k+1..n-1）
        const double x0 = A[static_cast<size_t>(k + 1) * n + k];
        double norm2 = 0.0;
        for (int t = 0; t < m; ++t) {
            const double x = A[static_cast<size_t>(k + 1 + t) * n + k];
            norm2 += x * x;
        }
        const double r = std::sqrt(norm2);
        if (r < 1.0e-300) {
            e[k] = A[static_cast<size_t>(k + 1) * n + k];
            Hs.push_back({k, 0.0, {}});
            continue;
        }
        // 选取 g 使 H x = g e0 且避免相消：g = -sign(x0)*r
        const double g = (x0 >= 0.0 ? -r : r);

        std::vector<double> U(m);
        U[0] = x0 - g;  // u 在坐标 k+1 处
        for (int t = 1; t < m; ++t)
            U[t] = A[static_cast<size_t>(k + 1 + t) * n + k];

        double uu = 0.0;
        for (double v : U) uu += v * v;
        const double beta = 2.0 / uu;

        // p = A u_full（u 在 <=k 处为 0）
        std::fill(p.begin(), p.end(), 0.0);
        for (int i = k; i < n; ++i) {
            double s = 0.0;
            for (int t = 0; t < m; ++t)
                s += A[static_cast<size_t>(i) * n + (k + 1 + t)] * U[t];
            p[i] = s;
        }
        double ug = 0.0;
        for (int t = 0; t < m; ++t) ug += U[t] * p[k + 1 + t];
        const double coef = 0.5 * beta * beta * ug;

        // H A H = A - q u^T - u q^T, q = beta p - 0.5 beta^2 (u^T A u) u
        for (int i = k; i < n; ++i) {
            const double ui = (i == k ? 0.0 : U[i - (k + 1)]);
            const double qi = beta * p[i] - coef * ui;
            for (int j = k; j < n; ++j) {
                const double uj = (j == k ? 0.0 : U[j - (k + 1)]);
                const double qj = beta * p[j] - coef * uj;
                A[static_cast<size_t>(i) * n + j] -= qi * uj + ui * qj;
            }
        }
        // 规范三对角元素并清掉远次对角（抑制舍入）
        A[static_cast<size_t>(k + 1) * n + k] = g;
        A[static_cast<size_t>(k) * n + (k + 1)] = g;
        for (int i = k + 2; i < n; ++i) {
            A[static_cast<size_t>(i) * n + k] = 0.0;
            A[static_cast<size_t>(k) * n + i] = 0.0;
        }
        e[k] = g;
        Hs.push_back({k, beta, std::move(U)});
    }

    for (int i = 0; i < n; ++i) d[i] = A[static_cast<size_t>(i) * n + i];
    for (int i = 0; i < n - 1; ++i)
        e[i] = A[static_cast<size_t>(i) * n + (i + 1)];
}

/// 对向量 v 作用单个反射 H = I - beta u u^T。
void applyReflector(const HRefl& R, std::vector<double>& v) {
    if (R.beta == 0.0 || R.u.empty()) return;
    double dot = 0.0;
    for (size_t t = 0; t < R.u.size(); ++t)
        dot += R.u[t] * v[R.k + 1 + static_cast<int>(t)];
    const double fac = R.beta * dot;
    for (size_t t = 0; t < R.u.size(); ++t)
        v[R.k + 1 + static_cast<int>(t)] -= fac * R.u[t];
}

/// 把 T 的特征向量（Q 坐标）变回 A 的特征向量：v_A = Q z，
/// Q = H_0 H_1 ... H_{n-2}，故按反射器逆序作用。
void backTransform(const std::vector<HRefl>& Hs, std::vector<double>& v) {
    for (int hi = static_cast<int>(Hs.size()) - 1; hi >= 0; --hi)
        applyReflector(Hs[hi], v);
}

// ---------------------------------------------------------------------------
// 3. Sturm 序列：T - xI 的 LDL 主元中负值个数 = 小于 x 的特征值个数。
// ---------------------------------------------------------------------------
int sturmCount(const std::vector<double>& d, const std::vector<double>& e, double x) {
    const int n = static_cast<int>(d.size());
    int cnt = 0;
    double q = d[0] - x;
    if (q < 0.0) ++cnt;
    for (int i = 1; i < n; ++i) {
        double qprev = q;
        if (std::fabs(qprev) < 1.0e-300)
            qprev = (qprev >= 0.0 ? 1.0e-300 : -1.0e-300);
        q = (d[i] - x) - e[i - 1] * e[i - 1] / qprev;
        if (q < 0.0) ++cnt;
    }
    return cnt;
}

/// 二分求全部 n 个特征值（升序），绝对精度约 1e-12（lambda 尺度）。
std::vector<double> bisectionEigenvalues(const std::vector<double>& d,
                                         const std::vector<double>& e) {
    const int n = static_cast<int>(d.size());
    double bound = 0.0;
    for (int i = 0; i < n; ++i) {
        double row = std::fabs(d[i]);
        if (i > 0) row += std::fabs(e[i - 1]);
        if (i < n - 1) row += std::fabs(e[i]);
        bound = std::max(bound, row);
    }
    const double lo = -bound - 1.0;
    const double hi = bound + 1.0;

    std::vector<double> lam(n);
    double x = lo;
    for (int j = 0; j < n; ++j) {
        double a = x, b = hi;
        for (int it = 0; it < 90; ++it) {
            const double m = 0.5 * (a + b);
            if (sturmCount(d, e, m) >= j + 1) b = m;
            else a = m;
            if (b - a < 1.0e-13 * std::max(1.0, std::fabs(b))) break;
        }
        lam[j] = b;
        x = b - 1.0e-12 * std::max(1.0, std::fabs(b));
    }
    std::sort(lam.begin(), lam.end());
    for (double& v : lam) v = std::max(0.0, v);  // 正交约化下数值零不为负
    return lam;
}

// ---------------------------------------------------------------------------
// 4a. 稠密 LU（部分主元），用于移位三对角 T 的反迭代求解。
//     n <= 1024；调用前矩阵仅三对角非零，稠密因子化稳健且 cache 友好。
// ---------------------------------------------------------------------------
void luFactor(std::vector<double>& M, int n, std::vector<int>& piv) {
    piv.resize(n);
    for (int k = 0; k < n; ++k) {
        int p = k;
        double mx = std::fabs(M[static_cast<size_t>(k) * n + k]);
        for (int i = k + 1; i < n; ++i) {
            const double v = std::fabs(M[static_cast<size_t>(i) * n + k]);
            if (v > mx) { mx = v; p = i; }
        }
        piv[k] = p;
        if (p != k) {
            for (int j = 0; j < n; ++j)
                std::swap(M[static_cast<size_t>(k) * n + j],
                          M[static_cast<size_t>(p) * n + j]);
        }
        const double pv = M[static_cast<size_t>(k) * n + k];
        for (int i = k + 1; i < n; ++i) {
            const double lik = M[static_cast<size_t>(i) * n + k] / pv;
            M[static_cast<size_t>(i) * n + k] = lik;
            for (int j = k + 1; j < n; ++j)
                M[static_cast<size_t>(i) * n + j] -=
                    lik * M[static_cast<size_t>(k) * n + j];
        }
    }
}

void luSolve(const std::vector<double>& LU, const std::vector<int>& piv,
              int n, std::vector<double>& x) {
    for (int k = 0; k < n; ++k)
        if (piv[k] != k) std::swap(x[k], x[piv[k]]);
    for (int i = 0; i < n; ++i) {
        double s = x[i];
        for (int j = 0; j < i; ++j) s -= LU[static_cast<size_t>(i) * n + j] * x[j];
        x[i] = s;
    }
    for (int i = n - 1; i >= 0; --i) {
        double s = x[i];
        for (int j = i + 1; j < n; ++j) s -= LU[static_cast<size_t>(i) * n + j] * x[j];
        x[i] = s / LU[static_cast<size_t>(i) * n + i];
    }
}

void normalize(std::vector<double>& v) {
    double nn = 0.0;
    for (double x : v) nn += x * x;
    const double inv = 1.0 / std::sqrt(nn > 0.0 ? nn : 1.0);
    for (double& x : v) x *= inv;
}

/// 求组特征子空间的一组标准正交基（A 物理网格坐标）。
/// groupLam 为组内各特征值（升序，允许近简并）。
std::vector<std::vector<double>> groupEigenbasis(
        const std::vector<double>& d, const std::vector<double>& e,
        const std::vector<HRefl>& Hs, int n,
        const std::vector<double>& groupLam, unsigned seed) {
    const int g = static_cast<int>(groupLam.size());
    double center = 0.0;
    for (double l : groupLam) center += l;
    center /= g;
    // 移位落在组簇上沿外侧微小距离：保证矩阵非奇异且反迭代强烈放大组内模态。
    const double sig = center + 1.0e-7 * std::max(1.0, std::fabs(groupLam.back()));

    std::vector<double> M(static_cast<size_t>(n) * n, 0.0);
    for (int i = 0; i < n; ++i) M[static_cast<size_t>(i) * n + i] = d[i] - sig;
    for (int i = 0; i < n - 1; ++i) {
        M[static_cast<size_t>(i) * n + (i + 1)] = e[i];
        M[static_cast<size_t>(i + 1) * n + i] = e[i];
    }
    std::vector<int> piv;
    luFactor(M, n, piv);

    std::mt19937 rng(seed);
    std::uniform_real_distribution<double> urd(-1.0, 1.0);
    std::vector<std::vector<double>> X(g, std::vector<double>(n));
    for (int m = 0; m < g; ++m)
        for (int i = 0; i < n; ++i) X[m][i] = urd(rng);

    constexpr int kIters = 24;
    for (int it = 0; it < kIters; ++it) {
        for (int m = 0; m < g; ++m) {
            luSolve(M, piv, n, X[m]);
            normalize(X[m]);
        }
        // 改进 MGS 正交化，保持块张成的子空间
        for (int m = 0; m < g; ++m) {
            for (int kk = 0; kk < m; ++kk) {
                double dot = 0.0;
                for (int i = 0; i < n; ++i) dot += X[m][i] * X[kk][i];
                for (int i = 0; i < n; ++i) X[m][i] -= dot * X[kk][i];
            }
            normalize(X[m]);
        }
    }
    for (int m = 0; m < g; ++m) {
        backTransform(Hs, X[m]);
        normalize(X[m]);  // Q 正交，归一化仅为消舍入
    }
    return X;
}

// ---------------------------------------------------------------------------
// 6. 测点双线性插值（单元中心值 -> 任意点）。
// ---------------------------------------------------------------------------
double evalBilinear(const std::vector<double>& v, int N, double px, double py) {
    const double u = px * N - 0.5;  // 以单元中心为整数坐标
    const double w = py * N - 0.5;
    int i0 = static_cast<int>(std::floor(u));
    int j0 = static_cast<int>(std::floor(w));
    const int i0c = std::max(0, std::min(i0, N - 2));
    const int j0c = std::max(0, std::min(j0, N - 2));
    const double tx = std::max(0.0, std::min(u - i0, 1.0));
    const double ty = std::max(0.0, std::min(w - j0, 1.0));
    auto at = [N, &v](int i, int j) -> double {
        return v[static_cast<size_t>(j) * N + i];
    };
    return at(i0c, j0c) * (1.0 - tx) * (1.0 - ty)
         + at(i0c + 1, j0c) * tx * (1.0 - ty)
         + at(i0c, j0c + 1) * (1.0 - tx) * ty
         + at(i0c + 1, j0c + 1) * tx * ty;
}

/// E 为 m×g 行优先求值矩阵；返回 σ_min(E) = sqrt(λ_min(E^T E))。
/// 对小 g（模态组维数）用循环 Jacobi 求 Gram 矩阵最小特征值。
double minSingularValue(const std::vector<double>& E, int m, int g) {
    std::vector<double> G(static_cast<size_t>(g) * g, 0.0);
    for (int a = 0; a < g; ++a) {
        for (int b = 0; b < g; ++b) {
            double s = 0.0;
            for (int p = 0; p < m; ++p)
                s += E[static_cast<size_t>(p) * g + a]
                   * E[static_cast<size_t>(p) * g + b];
            G[static_cast<size_t>(a) * g + b] = s;
        }
    }
    // 循环 Jacobi（g 很小；只取特征值，不累加特征向量）
    for (int sweep = 0; sweep < 200; ++sweep) {
        double off = 0.0;
        double scale = 1.0;
        for (int i = 0; i < g; ++i)
            scale = std::max(scale, std::fabs(G[static_cast<size_t>(i) * g + i]));
        for (int p = 0; p < g; ++p)
            for (int q = p + 1; q < g; ++q) {
                const double v = G[static_cast<size_t>(p) * g + q];
                off += v * v;
            }
        if (std::sqrt(off) < 1.0e-18 * scale * g) break;
        for (int p = 0; p < g; ++p) {
            for (int q = p + 1; q < g; ++q) {
                double apq = G[static_cast<size_t>(p) * g + q];
                if (std::fabs(apq) < 1.0e-300) continue;
                const double app = G[static_cast<size_t>(p) * g + p];
                const double aqq = G[static_cast<size_t>(q) * g + q];
                const double tau = (aqq - app) / (2.0 * apq);
                double t;
                if (tau >= 0.0) t = 1.0 / (tau + std::sqrt(1.0 + tau * tau));
                else t = -1.0 / (-tau + std::sqrt(1.0 + tau * tau));
                const double c = 1.0 / std::sqrt(1.0 + t * t);
                const double s = t * c;
                for (int k = 0; k < g; ++k) {
                    if (k == p || k == q) continue;
                    const double akp = G[static_cast<size_t>(k) * g + p];
                    const double akq = G[static_cast<size_t>(k) * g + q];
                    const double nkp = c * akp - s * akq;
                    const double nkq = s * akp + c * akq;
                    G[static_cast<size_t>(k) * g + p] =
                        G[static_cast<size_t>(p) * g + k] = nkp;
                    G[static_cast<size_t>(k) * g + q] =
                        G[static_cast<size_t>(q) * g + k] = nkq;
                }
                G[static_cast<size_t>(p) * g + p] =
                    c * c * app - 2.0 * s * c * apq + s * s * aqq;
                G[static_cast<size_t>(q) * g + q] =
                    s * s * app + 2.0 * s * c * apq + c * c * aqq;
                G[static_cast<size_t>(p) * g + q] =
                    G[static_cast<size_t>(q) * g + p] = 0.0;
            }
        }
    }
    double lmin = std::numeric_limits<double>::infinity();
    for (int i = 0; i < g; ++i)
        lmin = std::min(lmin, G[static_cast<size_t>(i) * g + i]);
    return std::sqrt(std::max(0.0, lmin));
}

void validateRequest(const Request& req) {
    if (req.points.empty())
        throw std::invalid_argument("points: 至少需要一个测点");
    if (req.cells_per_side != 16 && req.cells_per_side != 32)
        throw std::invalid_argument(
            "cells_per_side: 仅支持 16 或 32（任务约定每边格数）");
    const double L = req.partition_length;
    if (!std::isfinite(L) ||
        !(std::fabs(L) < 1.0e-12 || std::fabs(L - 0.5) < 1.0e-12 ||
          std::fabs(L - 1.0) < 1.0e-12))
        throw std::invalid_argument(
            "partition_length: 仅支持 0、0.5 或 1（隔板长度）");
    if (!std::isfinite(req.group_tolerance) || req.group_tolerance <= 0.0 ||
        req.group_tolerance > 1.0)
        throw std::invalid_argument("group_tolerance: 需在 (0,1] 内");
    for (size_t i = 0; i < req.points.size(); ++i) {
        const Point& p = req.points[i];
        if (!std::isfinite(p.x) || !std::isfinite(p.y))
            throw std::invalid_argument("points: 测点坐标必须为有限数");
        if (p.x < -1.0e-9 || p.x > 1.0 + 1.0e-9 ||
            p.y < -1.0e-9 || p.y > 1.0 + 1.0e-9)
            throw std::invalid_argument("points: 测点必须在方腔 [0,1]^2 内");
        // 测点避开隔板线段 {x=1/2, 0<=y<=L}
        if (L > 0.0 && std::fabs(p.x - 0.5) <= 1.0e-9 &&
            p.y >= -1.0e-9 && p.y <= L + 1.0e-9)
            throw std::invalid_argument(
                "points: 测点落在刚性隔板上，任务要求测点避开隔板");
        (void)i;
    }
}

}  // namespace

const char* version() { return "acoustic-solver 1.0.0 (C++17, dependency-free)"; }

GroupResult solve(const Request& req) {
    validateRequest(req);

    const auto tStart = std::chrono::steady_clock::now();

    const int N = req.cells_per_side;
    const double L = req.partition_length;
    const int n = N * N;
    const double h = 1.0 / static_cast<double>(N);

    // 1. 离散矩阵
    std::vector<double> A;
    buildMatrix(A, N, L);

    // 2. 三对角化（反射器紧凑保存），随后释放稠密矩阵
    std::vector<double> d, e;
    std::vector<HRefl> Hs;
    tridiagonalize(A, n, d, e, Hs);
    std::vector<double>().swap(A);

    // 3. 全部特征值 -> 角频率
    std::vector<double> lam = bisectionEigenvalues(d, e);
    std::vector<double> omega(n);
    for (int i = 0; i < n; ++i) omega[i] = std::sqrt(lam[i]);

    // 略去零频
    int firstNz = 0;
    while (firstNz < n && omega[firstNz] < kZeroOmega) ++firstNz;
    const int zeroCount = firstNz;
    if (firstNz >= n)
        throw std::runtime_error("求解失败：未找到非零声学模态");

    const double wMin = omega[firstNz];
    std::vector<int> groupIdx;
    std::vector<double> groupLam;
    for (int i = firstNz; i < n; ++i) {
        if (std::fabs(omega[i] - wMin) <= req.group_tolerance) {
            groupIdx.push_back(i);
            groupLam.push_back(lam[i]);
        }
    }
    const int g = static_cast<int>(groupIdx.size());
    if (g == 0) throw std::runtime_error("求解失败：模态组为空");

    // 4-5. 组特征子空间基（物理网格、已归一）
    const unsigned seed = 0xA0C0U ^ static_cast<unsigned>(N) * 131u
                        ^ static_cast<unsigned>(std::lround(L * 1000.0)) * 7919u;
    std::vector<std::vector<double>> basis =
        groupEigenbasis(d, e, Hs, n, groupLam, seed);

    // 6. 测点求值矩阵 E（行=测点，列=组模态）；模态按 ∫p²dA=1 归一：
    //    单元中心求积 ∫ p² dA ≈ h² Σ p_i²，而基向量欧氏单位，故物理场 = v/h。
    const int m = static_cast<int>(req.points.size());
    std::vector<double> E(static_cast<size_t>(m) * g, 0.0);
    for (int p = 0; p < m; ++p) {
        for (int j = 0; j < g; ++j) {
            const double val = evalBilinear(basis[j], N,
                                            req.points[p].x, req.points[p].y);
            E[static_cast<size_t>(p) * g + j] = val / h;
        }
    }
    const double minAmp = minSingularValue(E, m, g);

    const auto tEnd = std::chrono::steady_clock::now();
    GroupResult out;
    out.frequencies.reserve(g);
    for (int idx : groupIdx) out.frequencies.push_back(omega[idx]);
    out.dimension = g;
    out.min_amplitude = minAmp;
    out.solve_seconds = std::chrono::duration<double>(tEnd - tStart).count();
    out.zero_mode_count = zeroCount;
    out.lowest_frequency = wMin;
    return out;
}

}  // namespace acoustic
