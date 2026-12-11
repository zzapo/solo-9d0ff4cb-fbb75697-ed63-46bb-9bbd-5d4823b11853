// =============================================================================
// harmonic_example.cpp — 台架程序链接 libacoustic_solver 的谐响应/标定示例。
//
// 与 link_example.cpp（模态 API）并列，演示新增的受迫阻尼谐响应 API：
//   acoustic::calibrateDamping  单 ω + 目标 -> [0,8] 内枚举全部 γ 根并分类
//   acoustic::sweepResponse     在装 γ 下求 1..64 个 ω 的右舱声压
//
// 构建：
//   g++ -O2 -std=c++17 -Iinclude examples/harmonic_example.cpp \
//       build/libacoustic_solver.a -lpthread -static-libstdc++ -static-libgcc \
//       -o build/harmonic_example
// =============================================================================

#include "acoustic_solver.hpp"

#include <cmath>
#include <iomanip>
#include <iostream>

namespace {

int failures = 0;

void check(const std::string& name, bool ok, const std::string& detail) {
    std::cout << (ok ? "PASS  " : "FAIL  ") << name << "  " << detail << "\n";
    if (!ok) ++failures;
}

}  // namespace

int main() {
    using namespace acoustic;
    std::cout << "harmonic_example using " << version() << "\n"
              << std::fixed << std::setprecision(6);

    // 1) 无板 ω=3 标定目标 0.42：N=16/32 两档均应唯一，且贴近参考 1.54986。
    CalibrationRequest c16;
    c16.cells_per_side = 16;
    c16.partition_length = 0.0;
    c16.omega = 3.0;
    c16.target = 0.42;
    CalibrationResult r16 = calibrateDamping(c16);
    check("N=16 unique gamma",
          r16.status == CalibrationStatus::Unique,
          "gamma=" + std::to_string(r16.gamma) +
              " err=" + std::to_string(std::fabs(r16.gamma - 1.54986)));
    check("N=16 |gamma-1.54986|<=0.018",
          std::fabs(r16.gamma - 1.54986) <= 0.018, "");

    CalibrationRequest c32 = c16;
    c32.cells_per_side = 32;
    CalibrationResult r32 = calibrateDamping(c32);
    check("N=32 unique gamma",
          r32.status == CalibrationStatus::Unique,
          "gamma=" + std::to_string(r32.gamma) +
              " err=" + std::to_string(std::fabs(r32.gamma - 1.54986)));
    check("N=32 |gamma-1.54986|<=0.005",
          std::fabs(r32.gamma - 1.54986) <= 0.005, "");

    // 2) 32 格半长板：在装 γ=r32.gamma 时 ω=2 右舱声压 1.23±0.03；
    //    初态 γ=0 时共振附近 >5。
    SweepRequest sw;
    sw.cells_per_side = 32;
    sw.partition_length = 0.5;
    sw.gamma = r32.gamma;
    sw.omegas = {2.0};
    SweepResult on = sweepResponse(sw);
    const double pOn = on.points[0].right_rms;
    check("half-plate w=2 with installed gamma ~1.23+-0.03",
          std::fabs(pOn - 1.23) <= 0.03, "P=" + std::to_string(pOn));

    sw.gamma = 0.0;
    SweepResult off = sweepResponse(sw);
    const double p0 = off.points[0].right_rms;
    check("half-plate w=2 initial gamma=0 P>5", p0 > 5.0,
          "P=" + std::to_string(p0));

    // 3) 无板 ω=2.5：0.272 多解、0.25 无解（纯函数不触碰任何全局状态）。
    CalibrationRequest cm;
    cm.cells_per_side = 32;
    cm.partition_length = 0.0;
    cm.omega = 2.5;
    cm.target = 0.272;
    CalibrationResult rm = calibrateDamping(cm);
    check("w=2.5 target=0.272 multiple solutions",
          rm.status == CalibrationStatus::MultipleSolutions &&
              rm.gammas.size() >= 2,
          "roots=" + std::to_string(rm.gammas.size()));

    cm.target = 0.25;
    CalibrationResult rn = calibrateDamping(cm);
    check("w=2.5 target=0.25 no solution",
          rn.status == CalibrationStatus::NoSolution,
          "roots=" + std::to_string(rn.gammas.size()));

    std::cout << "\n" << (failures == 0 ? "harmonic_example：关键工况全部满足。"
                                        : "存在 " + std::to_string(failures) + " 项失败。")
              << "\n";
    return failures == 0 ? 0 : 1;
}
