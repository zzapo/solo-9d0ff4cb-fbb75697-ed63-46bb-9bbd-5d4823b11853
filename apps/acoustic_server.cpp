// =============================================================================
// acoustic_server.cpp — 声学 API 的 HTTP 试算服务（纯 POSIX sockets + C++17）。
//
// 路由：
//   GET  /healthz                 健康检查（含在装阻尼与 RSS）
//   GET  /                         服务说明（HTML）
//   POST /api/modes                布点模态评估（也接受 /api/solve、/modes、
//                                  /solve、/api/evaluate 等路径）
//   POST /api/calibrate            单 ω+目标标定 γ∈[0,8]，唯一解才更新在装值
//                                  （别名 /calibrate、/api/calibration）
//   POST /api/sweep                按在装 γ 求 1..64 个 ω 的右舱声压
//                                  （别名 /sweep、/api/frequency-sweep）
//   GET  /api/state                查询在装阻尼（别名 /state 等）
//   POST /api/reset                在装阻尼复位为初值 0（别名 /api/state/reset）
//
// 请求体见 src/api_json.hpp 与 src/harmonic_api.hpp 顶部说明。监听端口由
// --port/-p 或环境变量 PORT 指定，默认 8080，绑定 0.0.0.0。accept 循环串行
// 处理连接（求解无共享状态；在装值由 mutex 保护），响应后关闭连接。
// =============================================================================

#include "acoustic_solver.hpp"
#include "api_json.hpp"
#include "harmonic_api.hpp"

#include <arpa/inet.h>
#include <netinet/in.h>
#include <sys/resource.h>
#include <sys/socket.h>
#include <unistd.h>

#include <atomic>
#include <cerrno>
#include <chrono>
#include <csignal>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <mutex>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

namespace {

constexpr size_t kMaxBody = 1 << 20;  // 1 MiB 请求体上限

/// 服务端“在装阻尼”状态：/calibrate 仅在唯一解时更新，初值 0；
/// /sweep 始终按此值计算。accept 循环串行处理连接，mutex 仅为清晰保护。
struct InstalledState {
    std::mutex mtx;
    double gamma = 0.0;
};
InstalledState g_state;

double peakRssKiBValue() {
    struct rusage ru;
    if (getrusage(RUSAGE_SELF, &ru) == 0)
        return static_cast<double>(ru.ru_maxrss);  // Linux: KB
    return -1.0;
}

std::string peakRssKib() {
    return std::to_string(static_cast<long>(peakRssKiBValue()));
}

std::string httpResponse(int status, const std::string& contentType,
                         const std::string& body) {
    const char* reason = "OK";
    if (status == 400) reason = "Bad Request";
    else if (status == 404) reason = "Not Found";
    else if (status == 405) reason = "Method Not Allowed";
    else if (status == 413) reason = "Payload Too Large";
    else if (status == 500) reason = "Internal Server Error";
    std::ostringstream os;
    os << "HTTP/1.1 " << status << " " << reason << "\r\n";
    os << "Content-Type: " << contentType << "; charset=utf-8\r\n";
    os << "Content-Length: " << body.size() << "\r\n";
    os << "Connection: close\r\n";
    os << "Access-Control-Allow-Origin: *\r\n";
    os << "Access-Control-Allow-Methods: GET, POST, OPTIONS\r\n";
    os << "Access-Control-Allow-Headers: Content-Type\r\n";
    os << "Server: acoustic-bench/1.0\r\n\r\n";
    os << body;
    return os.str();
}

std::string landingHtml() {
    return R"HTML(<!DOCTYPE html>
<html lang="zh-CN"><head><meta charset="utf-8">
<title>声学台架布点 API</title>
<style>body{font-family:system-ui,sans-serif;max-width:860px;margin:2rem auto;padding:0 1rem;color:#1a2233}
code,pre{background:#f4f6fa;border-radius:6px}pre{padding:.8rem;overflow:auto}
table{border-collapse:collapse}td,th{border:1px solid #ccd3e0;padding:.35rem .7rem}</style></head>
<body>
<h1>二维刚壁声学腔 · 模态 / 吸声棉标定 / 隔板扫频 API</h1>
<p>声速与方腔边长均为 1；刚性隔板自底边中点竖起，长度取 0、1/2 或 1；
每边格数 16 或 32。上半腔 y≥1/2 铺吸声棉（阻尼 γ），方程
−Δp−(ω²+iωγ)p=0（下半腔 γ=0），左壁下半段 −∂p/∂x=1，其余壁与隔板零通量；
右舱声压为 x≥1/2 区域 |p|² 均值的平方根。</p>
<h2>模态（兼容旧接口）</h2>
<pre>curl -s -X POST http://localhost:8080/api/modes \
  -H 'Content-Type: application/json' -d '{
    "points": [[0.25,0.25],[0.25,0.75]],
    "cells": 32, "partition": 0.5
  }'</pre>
<h2>阻尼标定 POST /api/calibrate</h2>
<p>单个 ω（0&lt;ω≤8）与目标右舱声压；在 0≤γ≤8 内求<b>唯一</b>阻尼并设为
在装值（服务端初值 0）。返回 <code>calibration_status</code> 为
<code>unique</code> / <code>multiple_solutions</code> / <code>no_solution</code>；
后两者不修改在装值，响应回显 <code>installed_gamma</code> 与全部根。</p>
<pre>curl -s -X POST http://localhost:8080/api/calibrate \
  -H 'Content-Type: application/json' \
  -d '{"cells":32,"partition":0,"omega":3,"target":0.42}'</pre>
<h2>扫频 POST /api/sweep（按在装值，1～64 个 ω）</h2>
<pre>curl -s -X POST http://localhost:8080/api/sweep \
  -H 'Content-Type: application/json' \
  -d '{"cells":32,"partition":0.5,"omegas":[2]}'
# 状态：GET /api/state；复位初值：POST /api/reset</pre>
<h2>验收锚点</h2>
<table>
<tr><th>工况</th><th>格数</th><th>结论</th></tr>
<tr><td>无板 ω=3 标定目标 0.42</td><td>16/32</td><td>γ≈1.54986，偏差 ≤0.018 / ≤0.005，细格更准</td></tr>
<tr><td>半长板 ω=2（在装 γ≈1.55）</td><td>32</td><td>右舱声压由 γ=0 的 &gt;5 降至 1.23±0.03</td></tr>
<tr><td>无板 ω=2.5 标定 0.272 / 0.25</td><td>32</td><td>0.272 多解（两根）；0.25 无解；在装值保留</td></tr>
<tr><td>模态半长板最低频率</td><td>32</td><td>2.00 ± 0.03（/api/modes 兼容）</td></tr>
</table>
<p>健康检查：<code>GET /healthz</code>（含当前在装 γ 与 RSS）。台架程序可链接
同一 C++ 求解库 <code>libacoustic_solver</code>（头文件
<code>acoustic_solver.hpp</code>，含模态与谐响应两套 API），
命令行自检：<code>acoustic-bench selftest</code>、
<code>acoustic-bench harmonic-test</code>。</p>
</body></html>)HTML";
}

struct HttpRequest {
    std::string method;
    std::string path;
    std::string body;
};

bool readFull(int fd, std::string& out, size_t want) {
    while (out.size() < want) {
        char buf[8192];
        ssize_t n = ::recv(fd, buf, sizeof(buf), 0);
        if (n < 0) {
            if (errno == EINTR) continue;
            return false;
        }
        if (n == 0) return false;
        out.append(buf, static_cast<size_t>(n));
        if (out.size() > kMaxBody + 65536) return false;
    }
    return true;
}

HttpRequest parseRequest(int fd) {
    std::string raw;
    raw.reserve(16384);
    size_t headerEnd = std::string::npos;
    while (headerEnd == std::string::npos) {
        char buf[4096];
        ssize_t n = ::recv(fd, buf, sizeof(buf), 0);
        if (n <= 0) throw std::runtime_error("连接关闭或读取失败");
        raw.append(buf, static_cast<size_t>(n));
        headerEnd = raw.find("\r\n\r\n");
        if (raw.size() > 65536) throw std::runtime_error("请求头过大");
    }
    std::string head = raw.substr(0, headerEnd);
    std::string rest = raw.substr(headerEnd + 4);

    // 请求行
    std::istringstream hs(head);
    HttpRequest req;
    std::string httpVer;
    hs >> req.method >> req.path >> httpVer;
    if (req.method.empty()) throw std::runtime_error("非法请求行");
    auto q = req.path.find('?');
    if (q != std::string::npos) req.path.resize(q);

    // Content-Length
    size_t contentLength = 0;
    {
        std::istringstream lines(head);
        std::string line;
        while (std::getline(lines, line)) {
            if (line.compare(0, 15, "Content-Length:") == 0 ||
                line.compare(0, 15, "content-length:") == 0) {
                contentLength = static_cast<size_t>(
                    std::stoul(line.substr(15)));
            }
        }
    }
    if (contentLength > kMaxBody)
        throw std::invalid_argument("请求体超过 1 MiB 上限");

    req.body = std::move(rest);
    if (req.body.size() < contentLength) {
        if (!readFull(fd, req.body, contentLength))
            throw std::runtime_error("读取请求体失败");
    }
    req.body.resize(contentLength);
    return req;
}

void handleConnection(int fd) {
    try {
        HttpRequest req = parseRequest(fd);
        std::string response;
        auto t0 = std::chrono::steady_clock::now();

        if (req.method == "OPTIONS") {
            response = httpResponse(204, "application/json", "");
        } else if (req.method == "GET" &&
                   (req.path == "/healthz" || req.path == "/health" ||
                    req.path == "/api/health")) {
            double gamma = 0.0;
            {
                std::lock_guard<std::mutex> lock(g_state.mtx);
                gamma = g_state.gamma;
            }
            std::ostringstream hb;
            hb << "{\"ok\":true,\"status\":\"healthy\",\"service\":\"acoustic-api\","
                  "\"library\":\"" << acoustic::version() << "\","
                  "\"installed_gamma\":" << acoustic_api::number(gamma, 12) << ","
                  "\"peak_rss_kib\":" << peakRssKib() << "}";
            std::string body = hb.str();
            response = httpResponse(200, "application/json", body);
        } else if (req.method == "GET" && (req.path == "/" || req.path == "/index.html")) {
            response = httpResponse(200, "text/html", landingHtml());
        } else if (req.method == "POST" &&
                   (req.path == "/api/modes" || req.path == "/api/solve" ||
                    req.path == "/modes" || req.path == "/solve" ||
                    req.path == "/api/evaluate" || req.path == "/evaluate")) {
            acoustic::Request ar = acoustic_api::parseRequest(req.body);
            acoustic::GroupResult gr = acoustic::solve(ar);
            struct rusage ru;
            double rssKib = -1.0;
            if (getrusage(RUSAGE_SELF, &ru) == 0) rssKib = static_cast<double>(ru.ru_maxrss);
            std::string body = acoustic_api::renderResult(ar, gr, rssKib);
            response = httpResponse(200, "application/json", body);
            auto ms = std::chrono::duration<double, std::milli>(
                std::chrono::steady_clock::now() - t0).count();
            std::cerr << "[acoustic-api] POST " << req.path
                      << " N=" << ar.cells_per_side << " L=" << ar.partition_length
                      << " dim=" << gr.dimension << " w0=" << gr.lowest_frequency
                      << " solve=" << gr.solve_seconds << "s total=" << ms
                      << "ms rss=" << ru.ru_maxrss << "KB\n";
        } else if (req.method == "POST" &&
                   (req.path == "/api/calibrate" || req.path == "/calibrate" ||
                    req.path == "/api/calibration" || req.path == "/api/calibrate-damping" ||
                    req.path == "/api/damp")) {
            acoustic::CalibrationRequest creq = acoustic_api::parseCalibrate(req.body);
            acoustic::CalibrationResult cr = acoustic::calibrateDamping(creq);

            double before = 0.0, after = 0.0;
            {
                std::lock_guard<std::mutex> lock(g_state.mtx);
                before = g_state.gamma;
                if (cr.status == acoustic::CalibrationStatus::Unique)
                    g_state.gamma = cr.gamma;  // 仅唯一解才设为在装值
                after = g_state.gamma;         // 多解/无解时保持原值
            }
            double rssKib = peakRssKiBValue();
            std::string body = acoustic_api::renderCalibration(
                creq, cr, before, after, rssKib);
            response = httpResponse(200, "application/json", body);
            auto ms = std::chrono::duration<double, std::milli>(
                std::chrono::steady_clock::now() - t0).count();
            const char* st = acoustic_api::calibrationStatusName(cr.status);
            std::cerr << "[acoustic-api] POST " << req.path
                      << " N=" << creq.cells_per_side << " L=" << creq.partition_length
                      << " w=" << creq.omega << " target=" << creq.target
                      << " -> " << st << " roots=" << cr.gammas.size();
            if (cr.status == acoustic::CalibrationStatus::Unique)
                std::cerr << " gamma=" << cr.gamma << " installed=" << after;
            std::cerr << " eval=" << cr.evaluations << " solve=" << cr.solve_seconds
                      << "s total=" << ms << "ms rss=" << static_cast<long>(rssKib) << "KB\n";
        } else if (req.method == "POST" &&
                   (req.path == "/api/sweep" || req.path == "/sweep" ||
                    req.path == "/api/frequency-sweep" || req.path == "/api/response" ||
                    req.path == "/api/right-pressure")) {
            acoustic::SweepRequest sreq = acoustic_api::parseSweep(req.body);
            {
                std::lock_guard<std::mutex> lock(g_state.mtx);
                sreq.gamma = g_state.gamma;  // 扫频一律按当前在装值
            }
            acoustic::SweepResult sr = acoustic::sweepResponse(sreq);
            double rssKib = peakRssKiBValue();
            std::string body = acoustic_api::renderSweep(sreq, sr, rssKib);
            response = httpResponse(200, "application/json", body);
            auto ms = std::chrono::duration<double, std::milli>(
                std::chrono::steady_clock::now() - t0).count();
            std::cerr << "[acoustic-api] POST " << req.path
                      << " N=" << sreq.cells_per_side << " L=" << sreq.partition_length
                      << " gamma=" << sreq.gamma << " nomega=" << sreq.omegas.size()
                      << " solve=" << sr.solve_seconds << "s total=" << ms
                      << "ms rss=" << static_cast<long>(rssKib) << "KB\n";
        } else if (req.method == "GET" &&
                   (req.path == "/api/state" || req.path == "/state" ||
                    req.path == "/api/calibration/state" ||
                    req.path == "/api/calibrate/state" || req.path == "/api/installed")) {
            double gamma;
            {
                std::lock_guard<std::mutex> lock(g_state.mtx);
                gamma = g_state.gamma;
            }
            response = httpResponse(200, "application/json",
                                     acoustic_api::renderState(gamma, peakRssKiBValue()));
        } else if (req.method == "POST" &&
                   (req.path == "/api/reset" || req.path == "/api/calibration/reset" ||
                    req.path == "/api/state/reset" || req.path == "/reset")) {
            {
                std::lock_guard<std::mutex> lock(g_state.mtx);
                g_state.gamma = 0.0;  // 恢复初值
            }
            std::cerr << "[acoustic-api] POST " << req.path << " -> installed gamma reset to 0\n";
            response = httpResponse(200, "application/json",
                                   acoustic_api::renderState(0.0, peakRssKiBValue()));
        } else if (req.method == "POST") {
            response = httpResponse(404, "application/json",
                acoustic_api::renderError("未知路径：" + req.path +
                                          "，请使用 POST /api/modes、/api/calibrate 或 /api/sweep", 404));
        } else {
            response = httpResponse(405, "application/json",
                acoustic_api::renderError("不支持的方法：" + req.method, 405));
        }
        ::send(fd, response.data(), response.size(), MSG_NOSIGNAL);
    } catch (const std::invalid_argument& e) {
        std::string body = acoustic_api::renderError(std::string("参数错误：") + e.what(), 400);
        std::string resp = httpResponse(400, "application/json", body);
        ::send(fd, resp.data(), resp.size(), MSG_NOSIGNAL);
        std::cerr << "[acoustic-api] 400: " << e.what() << "\n";
    } catch (const std::exception& e) {
        std::string body = acoustic_api::renderError(std::string("服务内部错误：") + e.what(), 500);
        std::string resp = httpResponse(500, "application/json", body);
        ::send(fd, resp.data(), resp.size(), MSG_NOSIGNAL);
        std::cerr << "[acoustic-api] 500: " << e.what() << "\n";
    }
    ::close(fd);
}

}  // namespace

int main(int argc, char** argv) {
    int port = 8080;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if ((a == "--port" || a == "-p") && i + 1 < argc) port = std::atoi(argv[++i]);
        else if (a.rfind("--port=", 0) == 0) port = std::atoi(a.substr(7).c_str());
    }
    if (const char* env = std::getenv("PORT")) {
        int p = std::atoi(env);
        if (p > 0 && p < 65536) port = p;
    }
    if (port <= 0 || port > 65535) {
        std::cerr << "无效端口: " << port << "\n";
        return 2;
    }

    ::signal(SIGPIPE, SIG_IGN);

    int srv = ::socket(AF_INET, SOCK_STREAM, 0);
    if (srv < 0) { perror("socket"); return 1; }
    int yes = 1;
    setsockopt(srv, SOL_SOCKET, SO_REUSEADDR, &yes, sizeof(yes));
#ifdef SO_REUSEPORT
    setsockopt(srv, SOL_SOCKET, SO_REUSEPORT, &yes, sizeof(yes));
#endif
    sockaddr_in addr{};
    addr.sin_family = AF_INET;
    addr.sin_addr.s_addr = htonl(INADDR_ANY);
    addr.sin_port = htons(static_cast<uint16_t>(port));
    if (::bind(srv, reinterpret_cast<sockaddr*>(&addr), sizeof(addr)) < 0) {
        perror("bind");
        return 1;
    }
    if (::listen(srv, 64) < 0) { perror("listen"); return 1; }

    std::cout << "acoustic-bench API listening on 0.0.0.0:" << port
              << "  (" << acoustic::version() << ")\n"
              << "  POST /api/modes     body: {\"points\":[[x,y],[x,y]],\"cells\":16|32,\"partition\":0|0.5|1}\n"
              << "  POST /api/calibrate body: {\"cells\":16|32,\"partition\":0|0.5|1,\"omega\":(0,8],\"target\":number}\n"
              << "  POST /api/sweep     body: {\"cells\":16|32,\"partition\":0|0.5|1,\"omegas\":[1..64 x (0,8]]}\n"
              << "  GET  /api/state      installed damping (initial 0); POST /api/reset\n"
              << std::flush;

    for (;;) {
        sockaddr_in client{};
        socklen_t clen = sizeof(client);
        int fd = ::accept(srv, reinterpret_cast<sockaddr*>(&client), &clen);
        if (fd < 0) {
            if (errno == EINTR) continue;
            perror("accept");
            continue;
        }
        // 台架试算服务采用单连接串行处理：求解本身无共享状态，串行可使
        // 进程峰值 RSS 与 CLI 一致（约 16 MiB），资源行为可预测。
        handleConnection(fd);
    }
}
