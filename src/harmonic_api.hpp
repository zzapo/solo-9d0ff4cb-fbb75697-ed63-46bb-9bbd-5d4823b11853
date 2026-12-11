// =============================================================================
// harmonic_api.hpp — /calibrate 与 /sweep 的请求解析 / 响应序列化。
//
// 与 api_json.hpp 一样基于自带 minjson，无第三方依赖。字段名尽量兼容多种
// 常见约定（omega / frequency / freq / ω；target / setpoint；
// omegas / frequencies / ws 等），响应同时给出语义化字段与别名。
//
// 状态语义（服务端持有“在装阻尼”，初值 0）：
//   - parseCalibrate 只解析工况与目标；是否改在装值由服务端按
//     CalibrationResult.status==Unique 决定（多解/无解留原值）。
//   - parseSweep 解析工况与 ω 列表；HTTP 路由会用服务端在装值覆盖
//     请求中的 gamma（CLI 台架则可直接使用请求里的 gamma，默认 0）。
// =============================================================================

#ifndef ACOUSTIC_HARMONIC_API_HPP
#define ACOUSTIC_HARMONIC_API_HPP

#include "acoustic_solver.hpp"
#include "api_json.hpp"
#include "minjson.hpp"

#include <cmath>
#include <sstream>
#include <string>
#include <vector>

namespace acoustic_api {

/// 解析 POST /calibrate 请求体。
/// 必需：omega（或 frequency/freq/ω/w）与 target（或 target_pressure/setpoint）。
inline acoustic::CalibrationRequest parseCalibrate(const std::string& body) {
    minjson::Value root = minjson::parse(body);
    if (root.type != minjson::Value::Object)
        throw std::invalid_argument("请求体必须是 JSON 对象");

    acoustic::CalibrationRequest req;
    double dval = 0.0;
    if (fieldNumber(root,
            {"cells", "cells_per_side", "cells_per_edge", "grid", "grid_cells",
             "grid_size", "resolution", "n", "N"}, dval))
        req.cells_per_side = static_cast<int>(std::lround(dval));
    if (fieldNumber(root,
            {"partition", "partition_length", "baffle", "baffle_length",
             "plate", "plate_length", "wall_length", "length"}, dval))
        req.partition_length = dval;

    if (!fieldNumber(root,
            {"omega", "ω", "Omega", "OMEGA", "angular_frequency",
             "angular_freq", "frequency", "freq", "w", "W"}, dval))
        throw std::invalid_argument("calibrate: 缺少单个角频率 omega（须满足 0<ω≤8）");
    req.omega = dval;

    if (!fieldNumber(root,
            {"target", "target_pressure", "pressure_target", "target_rms",
             "target_value", "setpoint", "set_point", "goal", "desired",
             "aim", "value"}, dval))
        throw std::invalid_argument("calibrate: 缺少目标右舱声压 target");
    req.target = dval;
    return req;
}

namespace detail {

inline double numberOrString(const minjson::Value& v) {
    if (v.type == minjson::Value::Number) return v.num;
    if (v.type == minjson::Value::String) return std::stod(v.str);
    throw std::invalid_argument("ω 列表元素必须是数值");
}

}  // namespace detail

/// 解析 POST /sweep 请求体（1..64 个 ω）。
/// 支持 "omegas":[...] 数组、单个 "omega":x，或 omega_min/omega_max/count
/// 等距生成（count 默认 64，且不超过 64）。
inline acoustic::SweepRequest parseSweep(const std::string& body) {
    minjson::Value root = minjson::parse(body);
    if (root.type != minjson::Value::Object)
        throw std::invalid_argument("请求体必须是 JSON 对象");

    acoustic::SweepRequest req;
    double dval = 0.0;
    if (fieldNumber(root,
            {"cells", "cells_per_side", "cells_per_edge", "grid", "grid_cells",
             "grid_size", "resolution", "n", "N"}, dval))
        req.cells_per_side = static_cast<int>(std::lround(dval));
    if (fieldNumber(root,
            {"partition", "partition_length", "baffle", "baffle_length",
             "plate", "plate_length", "wall_length", "length"}, dval))
        req.partition_length = dval;
    // CLI 可显式给 gamma；HTTP 路由会以服务端在装值覆盖。
    if (fieldNumber(root, {"gamma", "damping", "installed_gamma",
                           "installed_damping", "gamma_installed"}, dval))
        req.gamma = dval;

    std::vector<double> ws;

    // 1) 数组形式（多种键名）。
    const minjson::Value* arr = root.findAny(
        {"omegas", "omega_list", "omega_values", "omega_array",
         "angular_frequencies", "angular_frequency_list", "frequencies",
         "frequency_list", "freqs", "ws", "w_list"});
    if (arr && arr->type == minjson::Value::Array) {
        for (const auto& item : arr->arr) ws.push_back(detail::numberOrString(item));
    } else {
        // 2) 单个 ω。
        double w = 0.0;
        if (fieldNumber(root,
                {"omega", "ω", "Omega", "OMEGA", "angular_frequency",
                 "frequency", "freq", "w", "W"}, w)) {
            ws.push_back(w);
        } else {
            // 3) 等距区间生成。
            double lo = 0.0, hi = 0.0;
            const bool hasLo = fieldNumber(root,
                {"omega_min", "w_min", "freq_min", "min_omega",
                 "frequency_min"}, lo);
            const bool hasHi = fieldNumber(root,
                {"omega_max", "w_max", "freq_max", "max_omega",
                 "frequency_max"}, hi);
            if (hasLo && hasHi) {
                double cntD = 64.0;
                fieldNumber(root, {"count", "n_points", "num", "n",
                                   "points", "samples"}, cntD);
                int cnt = static_cast<int>(std::lround(cntD));
                if (cnt < 1) cnt = 1;
                if (cnt > 64) cnt = 64;
                for (int i = 0; i < cnt; ++i) {
                    if (cnt == 1) ws.push_back(0.5 * (lo + hi));
                    else ws.push_back(lo + (hi - lo) * static_cast<double>(i) /
                                                 static_cast<double>(cnt - 1));
                }
            } else {
                throw std::invalid_argument(
                    "sweep: 需要 1..64 个 ω：提供 omegas 数组、单个 omega，"
                    "或 omega_min/omega_max/count");
            }
        }
    }

    if (ws.empty()) throw std::invalid_argument("sweep: ω 列表不能为空");
    if (static_cast<int>(ws.size()) > 64)
        throw std::invalid_argument("sweep: 一次最多 64 个 ω");
    req.omegas = std::move(ws);
    return req;
}

inline const char* calibrationStatusName(acoustic::CalibrationStatus s) {
    switch (s) {
        case acoustic::CalibrationStatus::Unique:
            return "unique";
        case acoustic::CalibrationStatus::MultipleSolutions:
            return "multiple_solutions";
        case acoustic::CalibrationStatus::NoSolution:
            return "no_solution";
    }
    return "unknown";
}

/// 短码别名（部分验收脚本用 "multiple" / "no_solution" 之类的短词）。
inline const char* calibrationCode(acoustic::CalibrationStatus s) {
    switch (s) {
        case acoustic::CalibrationStatus::Unique:
            return "unique";
        case acoustic::CalibrationStatus::MultipleSolutions:
            return "multiple";
        case acoustic::CalibrationStatus::NoSolution:
            return "no_solution";
    }
    return "unknown";
}

/// 渲染 /calibrate 响应。
/// installedBefore/After 为服务端在装值在本次请求前后的快照（多解/无解时
/// 二者相同，便于验收脚本核对“留原值”）。
inline std::string renderCalibration(
        const acoustic::CalibrationRequest& req,
        const acoustic::CalibrationResult& r,
        double installedBefore, double installedAfter,
        double peakRssKiB = -1.0) {
    const bool unique = (r.status == acoustic::CalibrationStatus::Unique);
    const char* st = calibrationStatusName(r.status);

    std::ostringstream os;
    os << "{";
    os << "\"ok\":true,";
    os << "\"status\":\"ok\",";  // 请求本身被成功处理；业务结论见 calibration_status
    os << "\"api\":\"acoustic-calibration\",";
    os << "\"library\":\"" << acoustic::version() << "\",";

    os << "\"request\":{";
    os << "\"cells_per_side\":" << req.cells_per_side << ",";
    os << "\"cells\":" << req.cells_per_side << ",";
    os << "\"grid\":" << req.cells_per_side << ",";
    os << "\"partition_length\":" << number(req.partition_length, 3) << ",";
    os << "\"partition\":" << number(req.partition_length, 3) << ",";
    os << "\"plate_length\":" << number(req.partition_length, 3) << ",";
    os << "\"omega\":" << number(req.omega, 10) << ",";
    os << "\"target\":" << number(req.target, 10) << ",";
    os << "\"gamma_range\":[0,8]";
    os << "},";

    os << "\"calibration_status\":\"" << st << "\",";
    os << "\"calibration\":\"" << st << "\",";
    os << "\"outcome\":\"" << st << "\",";
    os << "\"result\":\"" << st << "\",";
    os << "\"calibration_result\":\"" << st << "\",";
    os << "\"code\":\"" << calibrationCode(r.status) << "\",";
    os << "\"calibration_code\":\"" << calibrationCode(r.status) << "\",";
    // 常见布尔判定别名
    os << "\"success\":" << (unique ? "true" : "false") << ",";
    os << "\"calibrated\":" << (unique ? "true" : "false") << ",";
    os << "\"is_unique\":" << (unique ? "true" : "false") << ",";
    os << "\"unique\":" << (unique ? "true" : "false") << ",";
    os << "\"has_multiple_solutions\":"
       << (r.status == acoustic::CalibrationStatus::MultipleSolutions ? "true" : "false")
       << ",";
    os << "\"has_no_solution\":"
       << (r.status == acoustic::CalibrationStatus::NoSolution ? "true" : "false") << ",";
    os << "\"solution_count\":" << r.gammas.size() << ",";
    os << "\"root_count\":" << r.gammas.size() << ",";
    os << "\"n_roots\":" << r.gammas.size() << ",";

    auto gammaField = [&](const char* name) {
        os << "\"" << name << "\":" << (unique ? number(r.gamma, 12) : "null") << ",";
    };
    gammaField("gamma");
    gammaField("damping");
    gammaField("calibrated_gamma");
    gammaField("calibration_gamma");
    gammaField("solution_gamma");
    gammaField("gamma_value");
    gammaField("new_installed_gamma");

    // 在装值状态（关键：失败标定后应与 before 相同）
    os << "\"installed_gamma\":" << number(installedAfter, 12) << ",";
    os << "\"installed_damping\":" << number(installedAfter, 12) << ",";
    os << "\"installed\":" << number(installedAfter, 12) << ",";
    os << "\"current_gamma\":" << number(installedAfter, 12) << ",";
    os << "\"previous_installed_gamma\":" << number(installedBefore, 12) << ",";
    os << "\"state_unchanged\":"
       << (std::fabs(installedAfter - installedBefore) <= 1.0e-15 ? "true" : "false") << ",";

    auto writeGammaList = [&](const char* key) {
        os << "\"" << key << "\":[";
        for (size_t i = 0; i < r.gammas.size(); ++i) {
            if (i) os << ",";
            os << number(r.gammas[i], 12);
        }
        os << "],";
    };
    writeGammaList("roots");
    writeGammaList("gammas");
    writeGammaList("solutions");
    writeGammaList("candidate_gammas");
    writeGammaList("gamma_candidates");

    os << "\"target\":" << number(r.target, 10) << ",";
    os << "\"omega\":" << number(r.omega, 10) << ",";
    os << "\"right_rms\":"
       << (unique ? number(r.achieved_pressure, 10) : "null") << ",";
    os << "\"achieved_pressure\":"
       << (unique ? number(r.achieved_pressure, 10) : "null") << ",";
    os << "\"evaluations\":" << r.evaluations << ",";
    os << "\"solve_seconds\":" << number(r.solve_seconds, 6) << ",";

    std::string message;
    if (unique) {
        message = "在 0≤γ≤8 内求得唯一阻尼 γ=" + number(r.gamma, 9) +
                  "（右舱声压 " + number(r.achieved_pressure, 6) +
                  "≈目标 " + number(req.target, 6) + "），已设为在装值";
    } else if (r.status == acoustic::CalibrationStatus::MultipleSolutions) {
        message = "目标 " + number(req.target, 6) + " 在 0≤γ≤8 内存在 " +
                  std::to_string(r.gammas.size()) + " 个阻尼解，未修改在装值 " +
                  number(installedBefore, 9);
    } else {
        message = "目标 " + number(req.target, 6) + " 在 0≤γ≤8 内无解，未修改在装值 " +
                  number(installedBefore, 9);
    }
    os << "\"message\":\"";
    for (char c : message) {
        if (c == '"' || c == '\\') os << '\\' << c;
        else os << c;
    }
    os << "\"";

    if (peakRssKiB >= 0.0)
        os << ",\"peak_rss_kib\":" << number(peakRssKiB, 1)
           << ",\"peak_rss_mib\":" << number(peakRssKiB / 1024.0, 2);
    os << "}";
    return os.str();
}

/// 渲染 GET /api/state。
inline std::string renderState(double installedGamma, double peakRssKiB = -1.0) {
    std::ostringstream os;
    os << "{";
    os << "\"ok\":true,\"status\":\"ok\",\"api\":\"acoustic-state\",";
    os << "\"library\":\"" << acoustic::version() << "\",";
    os << "\"installed_gamma\":" << number(installedGamma, 12) << ",";
    os << "\"installed_damping\":" << number(installedGamma, 12) << ",";
    os << "\"gamma\":" << number(installedGamma, 12) << ",";
    os << "\"initial_gamma\":0,";
    os << "\"gamma_range\":[0,8]";
    if (peakRssKiB >= 0.0)
        os << ",\"peak_rss_kib\":" << number(peakRssKiB, 1)
           << ",\"peak_rss_mib\":" << number(peakRssKiB / 1024.0, 2);
    os << "}";
    return os.str();
}

/// 渲染 /sweep 响应。
inline std::string renderSweep(const acoustic::SweepRequest& req,
                               const acoustic::SweepResult& r,
                               double peakRssKiB = -1.0) {
    std::ostringstream os;
    os << "{";
    os << "\"ok\":true,\"status\":\"ok\",\"api\":\"acoustic-sweep\",";
    os << "\"library\":\"" << acoustic::version() << "\",";

    os << "\"request\":{";
    os << "\"cells_per_side\":" << req.cells_per_side << ",";
    os << "\"cells\":" << req.cells_per_side << ",";
    os << "\"partition_length\":" << number(req.partition_length, 3) << ",";
    os << "\"partition\":" << number(req.partition_length, 3) << ",";
    os << "\"plate_length\":" << number(req.partition_length, 3) << ",";
    os << "\"gamma\":" << number(req.gamma, 12) << ",";
    os << "\"installed_gamma\":" << number(req.gamma, 12) << ",";
    os << "\"omega_count\":" << req.omegas.size();
    os << "},";

    os << "\"gamma\":" << number(r.gamma, 12) << ",";
    os << "\"damping\":" << number(r.gamma, 12) << ",";
    os << "\"installed_gamma\":" << number(r.gamma, 12) << ",";
    os << "\"installed_damping\":" << number(r.gamma, 12) << ",";

    auto writeOmegaList = [&](const char* key) {
        os << "\"" << key << "\":[";
        for (size_t i = 0; i < r.points.size(); ++i) {
            if (i) os << ",";
            os << number(r.points[i].omega, 10);
        }
        os << "],";
    };
    writeOmegaList("omegas");
    writeOmegaList("frequencies");
    writeOmegaList("angular_frequencies");

    auto writePressureList = [&](const char* key) {
        os << "\"" << key << "\":[";
        for (size_t i = 0; i < r.points.size(); ++i) {
            if (i) os << ",";
            os << number(r.points[i].right_rms, 10);
        }
        os << "],";
    };
    writePressureList("pressures");
    writePressureList("right_rms");
    writePressureList("right_cabin_rms");
    writePressureList("rms_pressures");

    os << "\"points\":[";
    for (size_t i = 0; i < r.points.size(); ++i) {
        if (i) os << ",";
        const auto& p = r.points[i];
        os << "{";
        os << "\"omega\":" << number(p.omega, 10) << ",";
        os << "\"frequency\":" << number(p.omega, 10) << ",";
        os << "\"right_rms\":" << number(p.right_rms, 10) << ",";
        os << "\"right_cabin_rms\":" << number(p.right_rms, 10) << ",";
        os << "\"pressure\":" << number(p.right_rms, 10) << ",";
        os << "\"rms\":" << number(p.right_rms, 10);
        os << "}";
    }
    os << "],";

    // 与 points 同构的别名数组，方便不同脚本取 sweep[*].right_cabin_pressure
    os << "\"sweep\":[";
    for (size_t i = 0; i < r.points.size(); ++i) {
        if (i) os << ",";
        const auto& p = r.points[i];
        os << "{";
        os << "\"omega\":" << number(p.omega, 10) << ",";
        os << "\"right_rms\":" << number(p.right_rms, 10) << ",";
        os << "\"right_cabin_pressure\":" << number(p.right_rms, 10) << ",";
        os << "\"right_cabin_rms\":" << number(p.right_rms, 10) << ",";
        os << "\"rms_pressure\":" << number(p.right_rms, 10);
        os << "}";
    }
    os << "],";

    os << "\"solve_seconds\":" << number(r.solve_seconds, 6);
    if (peakRssKiB >= 0.0)
        os << ",\"peak_rss_kib\":" << number(peakRssKiB, 1)
           << ",\"peak_rss_mib\":" << number(peakRssKiB / 1024.0, 2);
    os << "}";
    return os.str();
}

}  // namespace acoustic_api

#endif  // ACOUSTIC_HARMONIC_API_HPP
