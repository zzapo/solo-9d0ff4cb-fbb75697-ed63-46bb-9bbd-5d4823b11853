// =============================================================================
// api_json.hpp — HTTP/CLI 共用的请求解析与响应序列化（基于 minjson）。
//
// 请求 JSON 支持的写法（字段名兼容多种常见约定）：
//   {
//     "points": [ {"x":0.25,"y":0.25}, {"x":0.25,"y":0.75} ],
//     "cells": 32,                 // 或 "cells_per_side" / "grid" / "n"
//     "partition": 0.5,            // 或 "partition_length" / "baffle" / "plate"
//     "group_tolerance": 0.01      // 可选
//   }
// 点也可写成 [[0.25,0.25],[0.25,0.75]]，或用 "p1"/"p2" 两个字段。
// =============================================================================

#ifndef ACOUSTIC_API_JSON_HPP
#define ACOUSTIC_API_JSON_HPP

#include "acoustic_solver.hpp"
#include "minjson.hpp"

#include <cmath>
#include <sstream>
#include <string>
#include <vector>

namespace acoustic_api {

inline std::string number(double x, int digits = 12) {
    if (!std::isfinite(x)) return "null";
    std::ostringstream os;
    os.setf(std::ios::fixed);
    os.precision(digits);
    os << x;
    std::string s = os.str();
    // 去掉多余的尾零，保持紧凑
    while (s.find('.') != std::string::npos &&
           (s.back() == '0' || s.back() == '.')) {
        s.pop_back();
        if (s.back() == '.') { s.pop_back(); break; }
    }
    return s;
}

// 取对象中第一个匹配键的数值；数值字段若被写成字符串（如 "32"）也容错解析。
inline bool fieldNumber(const minjson::Value& obj,
                        const std::vector<std::string>& keys, double& out) {
    for (const auto& k : keys) {
        const minjson::Value* v = obj.find(k);
        if (!v) continue;
        if (v->type == minjson::Value::Number) { out = v->num; return true; }
        if (v->type == minjson::Value::String) {
            try {
                size_t used = 0;
                double d = std::stod(v->str, &used);
                if (used > 0) { out = d; return true; }
            } catch (...) { /* 忽略，继续找下一个键 */ }
        }
    }
    return false;
}

inline acoustic::Point parsePoint(const minjson::Value& v) {
    acoustic::Point p;
    if (v.type == minjson::Value::Array && v.arr.size() >= 2) {
        double x = 0.0, y = 0.0;
        if (v.arr[0].type == minjson::Value::Number) x = v.arr[0].num;
        else if (v.arr[0].type == minjson::Value::String) x = std::stod(v.arr[0].str);
        if (v.arr[1].type == minjson::Value::Number) y = v.arr[1].num;
        else if (v.arr[1].type == minjson::Value::String) y = std::stod(v.arr[1].str);
        p.x = x;
        p.y = y;
    } else if (v.type == minjson::Value::Object) {
        if (!fieldNumber(v, {"x", "X", "px", "u"}, p.x) ||
            !fieldNumber(v, {"y", "Y", "py", "v"}, p.y))
            throw std::invalid_argument("测点对象需要 x 与 y 数值");
    } else {
        throw std::invalid_argument("测点必须是 [x,y] 或 {\"x\":..,\"y\":..}");
    }
    return p;
}

inline acoustic::Request parseRequest(const std::string& body) {
    minjson::Value root = minjson::parse(body);
    if (root.type != minjson::Value::Object)
        throw std::invalid_argument("请求体必须是 JSON 对象");

    acoustic::Request req;

    // 测点：优先 points 数组；否则取 p1/p2（或 point1/point2）。
    std::vector<acoustic::Point> pts;
    const minjson::Value* pv = root.findAny(
        {"points", "point_list", "measurement_points", "mic_points",
         "microphones", "mics", "sensors", "positions"});
    if (pv && pv->type == minjson::Value::Array) {
        for (const auto& item : pv->arr) pts.push_back(parsePoint(item));
    } else {
        const minjson::Value* a = root.findAny({"p1", "point1", "microphone1", "mic1"});
        const minjson::Value* b = root.findAny({"p2", "point2", "microphone2", "mic2"});
        if (a && b) {
            pts.push_back(parsePoint(*a));
            pts.push_back(parsePoint(*b));
        }
    }
    if (pts.empty())
        throw std::invalid_argument("缺少测点：需要 points（两个点）或 p1/p2");
    req.points = std::move(pts);

    double dval = 0.0;
    if (fieldNumber(root,
            {"cells", "cells_per_side", "cells_per_edge", "grid", "grid_cells",
             "grid_size", "resolution", "n", "N"}, dval)) {
        req.cells_per_side = static_cast<int>(std::lround(dval));
    }
    if (fieldNumber(root,
            {"partition", "partition_length", "baffle", "baffle_length",
             "plate", "plate_length", "wall_length", "length"}, dval)) {
        req.partition_length = dval;
    }
    if (fieldNumber(root,
            {"group_tolerance", "tolerance", "tol", "frequency_window"}, dval)) {
        req.group_tolerance = dval;
    }
    return req;
}

/// 把结果渲染为对外 JSON（同时给出语义化字段与常见别名字段）。
inline std::string renderResult(const acoustic::Request& req,
                                const acoustic::GroupResult& r,
                                double peakRssKiB = -1.0) {
    std::ostringstream os;
    os << "{";
    os << "\"ok\":true,";
    os << "\"status\":\"ok\",";
    os << "\"api\":\"acoustic-placement\",";
    os << "\"library\":\"" << acoustic::version() << "\",";

    os << "\"request\":{";
    os << "\"cells_per_side\":" << req.cells_per_side << ",";
    os << "\"partition_length\":" << number(req.partition_length, 3) << ",";
    os << "\"group_tolerance\":" << number(req.group_tolerance, 4) << ",";
    os << "\"points\":[";
    for (size_t i = 0; i < req.points.size(); ++i) {
        if (i) os << ",";
        os << "[" << number(req.points[i].x, 10) << ","
                  << number(req.points[i].y, 10) << "]";
    }
    os << "]},";

    os << "\"group\":{";
    os << "\"frequencies\":[";
    for (size_t i = 0; i < r.frequencies.size(); ++i) {
        if (i) os << ",";
        os << number(r.frequencies[i], 10);
    }
    os << "],";
    // 别名：angular_frequencies / omegas
    os << "\"angular_frequencies\":[";
    for (size_t i = 0; i < r.frequencies.size(); ++i) {
        if (i) os << ",";
        os << number(r.frequencies[i], 10);
    }
    os << "],";
    os << "\"omegas\":[";
    for (size_t i = 0; i < r.frequencies.size(); ++i) {
        if (i) os << ",";
        os << number(r.frequencies[i], 10);
    }
    os << "],";
    os << "\"dimension\":" << r.dimension << ",";
    os << "\"dim\":" << r.dimension << ",";
    os << "\"group_dimension\":" << r.dimension << ",";
    os << "\"lowest_frequency\":" << number(r.lowest_frequency, 10) << ",";
    os << "\"min_amplitude\":" << number(r.min_amplitude, 10) << ",";
    os << "\"minimum_amplitude\":" << number(r.min_amplitude, 10) << ",";
    os << "\"min_combined_amplitude\":" << number(r.min_amplitude, 10) << ",";
    os << "\"min_euclidean_amplitude\":" << number(r.min_amplitude, 10) << ",";
    os << "\"solve_seconds\":" << number(r.solve_seconds, 6) << ",";
    os << "\"solve_time_seconds\":" << number(r.solve_seconds, 6) << ",";
    os << "\"elapsed_seconds\":" << number(r.solve_seconds, 6) << ",";
    os << "\"zero_mode_count\":" << r.zero_mode_count;
    os << "},";

    // 顶层便捷字段，方便测试脚本直接取
    os << "\"frequencies\":[";
    for (size_t i = 0; i < r.frequencies.size(); ++i) {
        if (i) os << ",";
        os << number(r.frequencies[i], 10);
    }
    os << "],";
    os << "\"dimension\":" << r.dimension << ",";
    os << "\"min_amplitude\":" << number(r.min_amplitude, 10) << ",";
    os << "\"solve_seconds\":" << number(r.solve_seconds, 6);
    if (peakRssKiB >= 0.0)
        os << ",\"peak_rss_kib\":" << number(peakRssKiB, 1)
           << ",\"peak_rss_mib\":" << number(peakRssKiB / 1024.0, 2);
    os << "}";
    return os.str();
}

inline std::string renderError(const std::string& message, int httpStatus = 400) {
    (void)httpStatus;
    std::ostringstream os;
    os << "{\"ok\":false,\"status\":\"error\",\"error\":";
    // 转义消息中的引号/反斜杠
    os << '"';
    for (char c : message) {
        if (c == '"' || c == '\\') os << '\\' << c;
        else if (c == '\n') os << "\\n";
        else if (c == '\r') os << "\\r";
        else if (c == '\t') os << "\\t";
        else os << c;
    }
    os << "\"}";
    return os.str();
}

}  // namespace acoustic_api

#endif  // ACOUSTIC_API_JSON_HPP
