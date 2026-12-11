// =============================================================================
// acoustic_bench.cpp — 声学台架程序（链接服务使用的同一个 C++ 求解库）。
//
// 用法：
//   acoustic-bench json [request.json]
//       从 stdin（或给定文件）读取请求 JSON，求解并输出结果 JSON，
//       结果附带进程峰值 RSS（peak_rss_kib / peak_rss_mib）。
//       例：echo '{"points":[[0.25,0.25],[0.25,0.75]],"cells":32,"partition":0.5}'
//           | acoustic-bench json
//
//   acoustic-bench selftest
//       按任务书验收工况逐项核对（频率偏差、组维数、最小幅值），
//       打印对照表与 PASS/FAIL，全部通过退出码 0。
//
//   acoustic-bench rss
//       在全新进程内依次跑 N=32 的三种隔板工况，报告峰值 RSS，
//       并按 ≤ 32 MiB（32768 KiB）判定退出码。
//
//   acoustic-bench harmonic-test
//       谐响应/标定/扫频任务书锚点核对（γ≈1.54986 两档误差、
//       半长板 ω=2 的 >5 → 1.23±0.03、ω=2.5 的多解/无解分类）。
//
//   acoustic-bench rss-harmonic
//       N=32 标定+64 点扫频重负载下的峰值 RSS ≤ 32 MiB 闸门。
//
//   acoustic-bench calibrate [request.json]
//       一次性标定（JSON 同 POST /api/calibrate），输出同构 JSON。
//
//   acoustic-bench sweep [request.json]
//       一次性扫频（JSON 同 POST /api/sweep，gamma 可取请求内字段，默认 0）。
//
//   acoustic-bench version
// =============================================================================

#include "acoustic_solver.hpp"
#include "api_json.hpp"
#include "harmonic_api.hpp"

#include <sys/resource.h>

#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

namespace {

long peakRssKiB() {
    struct rusage ru;
    if (getrusage(RUSAGE_SELF, &ru) == 0) return ru.ru_maxrss;  // Linux: KiB
    return -1;
}

std::string readStream(std::istream& in) {
    std::ostringstream ss;
    ss << in.rdbuf();
    return ss.str();
}

int runJson(int argc, char** argv) {
    std::string body;
    if (argc >= 3) {
        std::ifstream f(argv[2]);
        if (!f) { std::cerr << "无法打开请求文件: " << argv[2] << "\n"; return 2; }
        body = readStream(f);
    } else {
        body = readStream(std::cin);
    }
    try {
        acoustic::Request req = acoustic_api::parseRequest(body);
        acoustic::GroupResult res = acoustic::solve(req);
        long rss = peakRssKiB();
        std::cout << acoustic_api::renderResult(req, res,
                                                rss > 0 ? static_cast<double>(rss) : -1.0)
                  << "\n";
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "错误: " << e.what() << "\n";
        std::cout << acoustic_api::renderError(e.what()) << "\n";
        return 1;
    }
}

struct Check {
    std::string name;
    bool ok;
    std::string detail;
};

acoustic::Request makeReq(int N, double L) {
    acoustic::Request r;
    r.points = acoustic::benchmarkPoints();
    r.cells_per_side = N;
    r.partition_length = L;
    r.group_tolerance = 0.01;
    return r;
}

int runSelftest() {
    std::cout << "acoustic-bench selftest — " << acoustic::version() << "\n";
    std::cout << "测点: (1/4,1/4) 与 (1/4,3/4)；组窗口 0.01；归一化 ∫p²=1\n\n";

    const double pi = 3.14159265358979323846;
    std::vector<Check> checks;

    auto report = [&](const std::string& title, int N, double L) {
        acoustic::Request req = makeReq(N, L);
        acoustic::GroupResult r = acoustic::solve(req);
        const double tolPi = (N == 16 ? 0.006 : 0.002);
        std::cout << "[" << title << "] N=" << N << " L=" << L << "\n";
        std::cout << "  frequencies :";
        for (double w : r.frequencies) std::cout << " " << std::fixed
                                                 << std::setprecision(9) << w;
        std::cout << "\n  dimension   : " << r.dimension
                  << "   (zero modes dropped: " << r.zero_mode_count << ")\n";
        std::cout << "  solve time  : " << std::setprecision(6)
                  << r.solve_seconds << " s\n";
        std::cout << "  min amplitude (sigma_min E): " << std::setprecision(9)
                  << r.min_amplitude << "\n";

        if (L == 0.0 || L == 1.0) {
            bool dimOk = (r.dimension == 2);
            bool freqOk = std::fabs(r.lowest_frequency - pi) <= tolPi;
            bool ampOk = (L == 0.0) ? (r.min_amplitude > 1.0)
                                    : (r.min_amplitude < 0.01);
            std::cout << "  checks      : dim==2 " << (dimOk ? "PASS" : "FAIL")
                      << " | |w-pi|=" << std::setprecision(6)
                      << std::fabs(r.lowest_frequency - pi)
                      << " <= " << tolPi << " " << (freqOk ? "PASS" : "FAIL")
                      << " | minAmp " << (L == 0.0 ? ">1" : "<0.01")
                      << " " << (ampOk ? "PASS" : "FAIL") << "\n\n";
            checks.push_back({title + " dim", dimOk, ""});
            checks.push_back({title + " freq-pi", freqOk,
                              "|w-pi|=" + std::to_string(
                                  std::fabs(r.lowest_frequency - pi))});
            checks.push_back({title + " minAmp", ampOk,
                              "minAmp=" + std::to_string(r.min_amplitude)});
        } else if (L == 0.5 && N == 32) {
            bool freqOk = std::fabs(r.lowest_frequency - 2.0) <= 0.03;
            std::cout << "  checks      : |w-2.00|=" << std::setprecision(6)
                      << std::fabs(r.lowest_frequency - 2.0)
                      << " <= 0.03 " << (freqOk ? "PASS" : "FAIL") << "\n\n";
            checks.push_back({"half-baffle N=32 w≈2.00", freqOk,
                              "w=" + std::to_string(r.lowest_frequency)});
        } else {
            std::cout << "\n";
        }
    };

    report("无板 no-plate", 16, 0.0);
    report("无板 no-plate", 32, 0.0);
    report("全长隔板 full-baffle", 16, 1.0);
    report("全长隔板 full-baffle", 32, 1.0);
    report("半长隔板 half-baffle", 32, 0.5);
    report("半长隔板 half-baffle (16 格, 参考)", 16, 0.5);

    long rss = peakRssKiB();
    std::cout << "进程峰值 RSS: " << rss << " KiB = "
              << std::setprecision(2) << rss / 1024.0 << " MiB\n";

    int failed = 0;
    std::cout << "\n=== 验收判定 ===\n";
    for (const auto& c : checks) {
        std::cout << (c.ok ? "PASS  " : "FAIL  ") << c.name;
        if (!c.detail.empty()) std::cout << "  (" << c.detail << ")";
        std::cout << "\n";
        if (!c.ok) ++failed;
    }
    if (failed == 0) {
        std::cout << "\n全部 " << checks.size() << " 项验收检查通过。\n";
        return 0;
    }
    std::cout << "\n" << failed << " 项检查失败。\n";
    return 1;
}

int runRss() {
    // 顺序执行最重的 N=32 三种工况，测量本进程峰值 RSS。
    for (double L : {0.0, 0.5, 1.0}) {
        acoustic::Request req = makeReq(32, L);
        acoustic::GroupResult r = acoustic::solve(req);
        std::cerr << "N=32 L=" << L << " w0=" << r.lowest_frequency
                  << " dim=" << r.dimension << " solve=" << r.solve_seconds
                  << "s\n";
    }
    long rss = peakRssKiB();
    const long limitKiB = 32 * 1024;  // 32 MiB
    std::cout << "peak RSS = " << rss << " KiB (" << rss / 1024.0
              << " MiB), limit = " << limitKiB << " KiB (32 MiB)\n";
    if (rss < 0) { std::cerr << "无法获取 RSS\n"; return 2; }
    return rss <= limitKiB ? 0 : 1;
}

// ---------------------------------------------------------------------------
// 谐响应 / 标定 / 扫频命令
// ---------------------------------------------------------------------------

int runCalibrateJson(int argc, char** argv) {
    std::string body;
    if (argc >= 3) {
        std::ifstream f(argv[2]);
        if (!f) { std::cerr << "无法打开请求文件: " << argv[2] << "\n"; return 2; }
        body = readStream(f);
    } else {
        body = readStream(std::cin);
    }
    try {
        acoustic::CalibrationRequest req = acoustic_api::parseCalibrate(body);
        acoustic::CalibrationResult res = acoustic::calibrateDamping(req);
        // CLI 为一次性进程，没有跨请求在装状态：唯一解即视为本次安装值。
        double after = (res.status == acoustic::CalibrationStatus::Unique) ? res.gamma : 0.0;
        long rss = peakRssKiB();
        std::cout << acoustic_api::renderCalibration(
                         req, res, 0.0, after,
                         rss > 0 ? static_cast<double>(rss) : -1.0)
                  << "\n";
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "错误: " << e.what() << "\n";
        std::cout << acoustic_api::renderError(e.what()) << "\n";
        return 1;
    }
}

int runSweepJson(int argc, char** argv) {
    std::string body;
    if (argc >= 3) {
        std::ifstream f(argv[2]);
        if (!f) { std::cerr << "无法打开请求文件: " << argv[2] << "\n"; return 2; }
        body = readStream(f);
    } else {
        body = readStream(std::cin);
    }
    try {
        acoustic::SweepRequest req = acoustic_api::parseSweep(body);
        acoustic::SweepResult res = acoustic::sweepResponse(req);
        long rss = peakRssKiB();
        std::cout << acoustic_api::renderSweep(
                         req, res, rss > 0 ? static_cast<double>(rss) : -1.0)
                  << "\n";
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "错误: " << e.what() << "\n";
        std::cout << acoustic_api::renderError(e.what()) << "\n";
        return 1;
    }
}

/// 任务书谐响应验收锚点的库内确定性核对（与 HTTP 端到端核验互补）。
int runHarmonicTest() {
    std::cout << "acoustic-bench harmonic-test — " << acoustic::version() << "\n";
    std::cout << "模型：-Δp-(ω²+iωγ)p=0，上半腔 γ；左壁下半段源；右舱 RMS\n\n";
    std::vector<Check> checks;
    auto add = [&](const std::string& name, bool ok, const std::string& detail) {
        checks.push_back({name, ok, detail});
        std::cout << (ok ? "PASS  " : "FAIL  ") << name;
        if (!detail.empty()) std::cout << "  (" << detail << ")";
        std::cout << "\n";
    };

    const double kRefGamma = 1.54986;

    // 1) 无板 ω=3 标定 0.42：两档格距参考值的误差闸门。
    acoustic::CalibrationRequest c16;
    c16.cells_per_side = 16; c16.partition_length = 0.0;
    c16.omega = 3.0; c16.target = 0.42;
    acoustic::CalibrationResult r16 = acoustic::calibrateDamping(c16);
    const double e16 = std::fabs(r16.gamma - kRefGamma);
    add("no-plate w=3 t=0.42 N=16 unique",
        r16.status == acoustic::CalibrationStatus::Unique,
        "gamma=" + std::to_string(r16.gamma) + " roots=" +
        std::to_string(r16.gammas.size()));
    add("N=16 |gamma-1.54986| <= 0.018", e16 <= 0.018,
        "err=" + std::to_string(e16));

    acoustic::CalibrationRequest c32 = c16;
    c32.cells_per_side = 32;
    acoustic::CalibrationResult r32 = acoustic::calibrateDamping(c32);
    const double e32 = std::fabs(r32.gamma - kRefGamma);
    add("no-plate w=3 t=0.42 N=32 unique",
        r32.status == acoustic::CalibrationStatus::Unique,
        "gamma=" + std::to_string(r32.gamma));
    add("N=32 |gamma-1.54986| <= 0.005", e32 <= 0.005,
        "err=" + std::to_string(e32));
    add("细格更准 (err32 < err16)", e32 < e16,
        "err16=" + std::to_string(e16) + " err32=" + std::to_string(e32));
    add("唯一根处压力≈目标",
        std::fabs(r32.achieved_pressure - 0.42) < 1.0e-6,
        "P=" + std::to_string(r32.achieved_pressure));

    // 2) 32 格、在装 γ=r32.gamma，半长板扫 ω=2：初态 >5，生效后 1.23±0.03。
    acoustic::SweepRequest sw;
    sw.cells_per_side = 32; sw.partition_length = 0.5;
    sw.gamma = r32.gamma; sw.omegas = {2.0};
    acoustic::SweepResult sOn = acoustic::sweepResponse(sw);
    const double pOn = sOn.points[0].right_rms;
    add("half-plate N=32 w=2 @installed gamma -> 1.23±0.03",
        std::fabs(pOn - 1.23) <= 0.03,
        "P=" + std::to_string(pOn) + " gamma=" + std::to_string(r32.gamma));

    acoustic::SweepRequest sw0 = sw;
    sw0.gamma = 0.0;
    acoustic::SweepResult s0 = acoustic::sweepResponse(sw0);
    const double p0 = s0.points[0].right_rms;
    add("half-plate N=32 w=2 initial gamma=0 -> P>5", p0 > 5.0,
        "P=" + std::to_string(p0));

    // 3) 无板 ω=2.5：0.272 多解，0.25 无解（两档分类一致）。
    for (int N : {16, 32}) {
        acoustic::CalibrationRequest cm;
        cm.cells_per_side = N; cm.partition_length = 0.0;
        cm.omega = 2.5; cm.target = 0.272;
        acoustic::CalibrationResult rm = acoustic::calibrateDamping(cm);
        add("no-plate w=2.5 t=0.272 N=" + std::to_string(N) + " -> multiple",
            rm.status == acoustic::CalibrationStatus::MultipleSolutions &&
                rm.gammas.size() >= 2,
            "roots=" + std::to_string(rm.gammas.size()));

        acoustic::CalibrationRequest cn = cm;
        cn.target = 0.25;
        acoustic::CalibrationResult rn = acoustic::calibrateDamping(cn);
        add("no-plate w=2.5 t=0.25 N=" + std::to_string(N) + " -> no_solution",
            rn.status == acoustic::CalibrationStatus::NoSolution && rn.gammas.empty(),
            "roots=" + std::to_string(rn.gammas.size()));
    }

    // 4) 64 点扫频规模与逐点有限值。
    acoustic::SweepRequest big;
    big.cells_per_side = 32; big.partition_length = 0.0; big.gamma = r32.gamma;
    for (int i = 0; i < 64; ++i) big.omegas.push_back(0.2 + 7.6 * i / 63.0);
    acoustic::SweepResult sb = acoustic::sweepResponse(big);
    bool finiteAll = sb.points.size() == 64;
    for (const auto& p : sb.points)
        if (!std::isfinite(p.right_rms) || p.right_rms <= 0.0) finiteAll = false;
    add("sweep 64 omegas N=32 all finite positive", finiteAll,
        "n=" + std::to_string(sb.points.size()));

    long rss = peakRssKiB();
    std::cout << "\n进程峰值 RSS: " << rss << " KiB = "
              << std::setprecision(2) << rss / 1024.0 << " MiB\n";

    int failed = 0;
    std::cout << "\n=== 谐响应验收判定 ===\n";
    for (const auto& c : checks) {
        if (!c.ok) { ++failed; std::cout << "FAIL  " << c.name << "  (" << c.detail << ")\n"; }
    }
    if (failed == 0) {
        std::cout << "全部 " << checks.size() << " 项谐响应验收检查通过。\n";
        return 0;
    }
    std::cout << failed << " 项检查失败。\n";
    return 1;
}

int runRssHarmonic() {
    // 全新进程内跑最重的 N=32 标定/扫频序列，核对峰值 RSS ≤ 32 MiB。
    acoustic::CalibrationRequest c;
    c.cells_per_side = 32; c.partition_length = 0.0; c.omega = 3.0; c.target = 0.42;
    acoustic::CalibrationResult r = acoustic::calibrateDamping(c);
    std::cerr << "harmonic calib w=3 t=.42 status=" << (int)r.status
              << " gamma=" << r.gamma << " evals=" << r.evaluations << "\n";

    c.omega = 2.5; c.target = 0.272;
    acoustic::CalibrationResult rm = acoustic::calibrateDamping(c);
    std::cerr << "harmonic calib w=2.5 t=.272 roots=" << rm.gammas.size() << "\n";

    c.target = 0.25;
    acoustic::CalibrationResult rn = acoustic::calibrateDamping(c);
    std::cerr << "harmonic calib w=2.5 t=.25 roots=" << rn.gammas.size() << "\n";

    acoustic::SweepRequest sw;
    sw.cells_per_side = 32; sw.partition_length = 0.5; sw.gamma = r.gamma;
    for (int i = 0; i < 64; ++i) sw.omegas.push_back(0.2 + 7.6 * i / 63.0);
    acoustic::SweepResult sr = acoustic::sweepResponse(sw);
    std::cerr << "harmonic sweep n=" << sr.points.size() << "\n";

    long rss = peakRssKiB();
    const long limitKiB = 32 * 1024;
    std::cout << "harmonic peak RSS = " << rss << " KiB (" << rss / 1024.0
              << " MiB), limit = " << limitKiB << " KiB (32 MiB)\n";
    if (rss < 0) { std::cerr << "无法获取 RSS\n"; return 2; }
    return rss <= limitKiB ? 0 : 1;
}

}  // namespace

int main(int argc, char** argv) {
    std::string cmd = (argc >= 2 ? argv[1] : "json");
    if (cmd == "version" || cmd == "--version" || cmd == "-v") {
        std::cout << acoustic::version() << "\n";
        return 0;
    }
    if (cmd == "selftest" || cmd == "--selftest" || cmd == "test")
        return runSelftest();
    if (cmd == "harmonic-test" || cmd == "harmonic-selftest" || cmd == "harmonic")
        return runHarmonicTest();
    if (cmd == "rss" || cmd == "--rss")
        return runRss();
    if (cmd == "rss-harmonic" || cmd == "--rss-harmonic")
        return runRssHarmonic();
    if (cmd == "calibrate" || cmd == "calibration")
        return runCalibrateJson(argc, argv);
    if (cmd == "sweep" || cmd == "frequency-sweep")
        return runSweepJson(argc, argv);
    if (cmd == "json" || cmd == "--json" || cmd == "solve")
        return runJson(argc, argv);
    // 未知命令：把第一个参数当作 JSON 文件/或直接走 stdin
    if (cmd.rfind("-", 0) != 0) return runJson(argc, argv);
    std::cerr << "未知子命令: " << cmd
              << "\n可用: json [file] | calibrate [file] | sweep [file]"
                 " | selftest | harmonic-test | rss | rss-harmonic | version\n";
    return 2;
}
