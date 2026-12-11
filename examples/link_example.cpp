// =============================================================================
// link_example.cpp —— 台架程序链接服务所用 C++ 求解库的最小示例。
//
// 只依赖公开头文件 include/acoustic_solver.hpp 与 libacoustic_solver.a
// （或 .so）。构建：
//   g++ -O2 -std=c++17 -Iinclude examples/link_example.cpp \
//       build/libacoustic_solver.a -lpthread -o build/link_example
// 或直接用 CMake 的 link_example 目标。
//
// 该示例按任务书的三个关键工况调用库并打印布点结论。
// =============================================================================

#include "acoustic_solver.hpp"

#include <cmath>
#include <iomanip>
#include <iostream>
#include <string>

namespace {

int check(const std::string& name, bool ok, const std::string& detail) {
    std::cout << (ok ? "PASS  " : "FAIL  ") << name << "  " << detail << "\n";
    return ok ? 0 : 1;
}

int runCase(int N, double L, double expectW, double wTol,
            int expectDim, double ampRule, bool ampGreater) {
    acoustic::Request req;
    req.points = acoustic::benchmarkPoints();  // (1/4,1/4), (1/4,3/4)
    req.cells_per_side = N;
    req.partition_length = L;
    req.group_tolerance = 0.01;

    acoustic::GroupResult r = acoustic::solve(req);

    std::cout << "\n--- N=" << N << " partition=" << L << " ---\n";
    std::cout << "  frequencies:";
    for (double w : r.frequencies) std::cout << " " << std::setprecision(9) << w;
    std::cout << "\n  dimension=" << r.dimension
              << "  solve=" << std::setprecision(4) << r.solve_seconds << "s"
              << "  min_amplitude=" << std::setprecision(6) << r.min_amplitude
              << "\n";

    int failures = 0;
    failures += check("dimension", r.dimension == expectDim,
                      "got " + std::to_string(r.dimension) +
                      " expect " + std::to_string(expectDim));
    failures += check("lowest frequency",
                      std::fabs(r.lowest_frequency - expectW) <= wTol,
                      "w0=" + std::to_string(r.lowest_frequency) +
                      " target " + std::to_string(expectW) +
                      " +-" + std::to_string(wTol));
    bool ampOk = ampGreater ? (r.min_amplitude > ampRule)
                           : (r.min_amplitude < ampRule);
    failures += check("min amplitude", ampOk,
                      "minAmp=" + std::to_string(r.min_amplitude) +
                      (ampGreater ? " > " : " < ") + std::to_string(ampRule));
    return failures;
}

}  // namespace

int main() {
    const double kPi = 3.14159265358979323846;
    std::cout << "link_example using " << acoustic::version() << "\n";
    int failures = 0;
    // 无板：最低组为 π 附近二重简并，两点最小合成幅值 > 1。
    failures += runCase(32, 0.0, kPi, 0.002, 2, 1.0, true);
    // 全长隔板：同样 π 附近二重，但两只麦都在左半腔、右半模态不可见，
    // 最小合成幅值 < 0.01（存在对两点近零的组合）。
    failures += runCase(32, 1.0, kPi, 0.002, 2, 0.01, false);
    // 半长隔板 32 格：最低角频率 2.00 ± 0.03，单模态组。
    failures += runCase(32, 0.5, 2.0, 0.03, 1, 0.0, true);  // 幅值仅打印
    std::cout << "\n" << (failures == 0 ? "链接示例：关键工况全部满足。"
                                       : "存在 " + std::to_string(failures) + " 项失败。")
              << "\n";
    return failures == 0 ? 0 : 1;
}
