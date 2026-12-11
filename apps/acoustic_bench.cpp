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
//   acoustic-bench version
// =============================================================================

#include "acoustic_solver.hpp"
#include "api_json.hpp"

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

}  // namespace

int main(int argc, char** argv) {
    std::string cmd = (argc >= 2 ? argv[1] : "json");
    if (cmd == "version" || cmd == "--version" || cmd == "-v") {
        std::cout << acoustic::version() << "\n";
        return 0;
    }
    if (cmd == "selftest" || cmd == "--selftest" || cmd == "test")
        return runSelftest();
    if (cmd == "rss" || cmd == "--rss")
        return runRss();
    if (cmd == "json" || cmd == "--json" || cmd == "solve")
        return runJson(argc, argv);
    // 未知命令：把第一个参数当作 JSON 文件/或直接走 stdin
    if (cmd.rfind("-", 0) != 0) return runJson(argc, argv);
    std::cerr << "未知子命令: " << cmd
              << "\n可用: json [file] | selftest | rss | version\n";
    return 2;
}
