#!/usr/bin/env python3
# =============================================================================
# http_acceptance.py —— 声学试算服务新任务的端到端 HTTP 验收（仅标准库）。
#
# 用法：python3 -I scripts/http_acceptance.py http://127.0.0.1:18080
#
# 覆盖：
#   1. /healthz、GET /api/state 初值在装阻尼 0；
#   2. 旧 POST /api/modes（含 /modes 别名）数值回归；
#   3. 初态（γ=0）半长板 N=32 ω=2 右舱声压 > 5；
#   4. POST /api/calibrate 无板 ω=3 target=0.42：
#      N=16 唯一 γ 距 1.54986 ≤ 0.018；N=32 ≤ 0.005 且细格更准；
#   5. 在装 γ（N=32 标定值）下半长板扫 ω=2 -> 1.23±0.03；
#   6. 无板 ω=2.5：target=0.272 报 multiple_solutions（≥2 根），
#      target=0.25 报 no_solution；两次失败均保留原在装值；
#   7. 别名字段、64 点扫频、全部非法输入 400、未知路由 404、方法 405、
#      POST /api/reset 恢复初值并使 ω=2 声压重新 >5。
# 退出码 0 = 全部通过。
# =============================================================================
import json
import sys
import urllib.error
import urllib.request


def main() -> int:
    base = sys.argv[1].rstrip("/") if len(sys.argv) > 1 else "http://127.0.0.1:8080"
    fails = []

    def check(name, ok, detail=""):
        print(("PASS  " if ok else "FAIL  ") + name +
              ("  (" + str(detail) + ")" if detail else ""))
        if not ok:
            fails.append(name)

    def call(method, path, payload=None, timeout=120):
        data = None if payload is None else json.dumps(payload).encode()
        req = urllib.request.Request(
            base + path, data=data,
            headers={"Content-Type": "application/json"}, method=method)
        try:
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return r.status, json.loads(r.read())
        except urllib.error.HTTPError as e:
            body = e.read().decode()
            try:
                return e.code, json.loads(body)
            except Exception:
                return e.code, {"_raw": body}

    # 1. 健康检查与初始状态
    st, h = call("GET", "/healthz")
    check("healthz 200", st == 200 and h.get("ok") is True, h.get("installed_gamma"))
    st, s0 = call("GET", "/api/state")
    check("GET /api/state initial gamma=0",
          st == 200 and abs(s0.get("installed_gamma", -1.0)) < 1e-12,
          s0.get("installed_gamma"))

    # 2. /api/modes 兼容回归
    pts = [[0.25, 0.25], [0.25, 0.75]]
    st, m = call("POST", "/modes", {"points": pts, "cells": 32, "partition": 0.5})
    g = m.get("group", {})
    check("/api/modes half N=32 w~2.00",
          st == 200 and abs(g.get("lowest_frequency", 0.0) - 2.0) <= 0.03,
          g.get("lowest_frequency"))
    st, m16 = call("POST", "/api/modes",
                   {"points": pts, "cells": 16, "partition": 0.0})
    check("/api/modes no-plate N=16 dim=2 w~pi",
          m16.get("group", {}).get("dimension") == 2 and
          abs(m16["group"]["lowest_frequency"] - 3.141592653589793) <= 0.006,
          m16.get("group", {}).get("lowest_frequency"))

    # 3. 初态扫频：γ=0 半长板 ω=2 近共振 -> >5
    st, sw0 = call("POST", "/api/sweep",
                   {"cells": 32, "partition": 0.5, "omegas": [2.0]})
    p0 = sw0.get("points", [{}])[0].get("right_rms", 0.0)
    check("initial sweep half N=32 w=2 gamma=0 P>5", st == 200 and p0 > 5.0, p0)
    check("sweep echoes installed gamma 0",
          abs(sw0.get("installed_gamma", -1.0)) < 1e-12,
          sw0.get("installed_gamma"))

    # 4. ω=3 target=0.42 两档标定
    st, c16 = call("POST", "/api/calibrate",
                   {"cells": 16, "partition": 0.0, "omega": 3.0, "target": 0.42})
    g16 = c16.get("gamma")
    e16 = abs(g16 - 1.54986) if isinstance(g16, (int, float)) else 999.0
    check("calibrate N=16 unique",
          st == 200 and c16.get("calibration_status") == "unique" and
          c16.get("solution_count") == 1, c16.get("calibration_status"))
    check("N=16 |gamma-1.54986| <= 0.018", e16 <= 0.018,
          f"gamma={g16} err={e16:.5f}")
    check("N=16 installed", abs(c16.get("installed_gamma", -1.0) - g16) < 1e-12,
          c16.get("installed_gamma"))

    st, c32 = call("POST", "/api/calibrate",
                   {"cells": 32, "partition": 0.0, "omega": 3.0, "target": 0.42})
    g32 = c32.get("gamma")
    e32 = abs(g32 - 1.54986) if isinstance(g32, (int, float)) else 999.0
    check("calibrate N=32 unique",
          st == 200 and c32.get("calibration_status") == "unique",
          c32.get("calibration_status"))
    check("N=32 |gamma-1.54986| <= 0.005", e32 <= 0.005,
          f"gamma={g32} err={e32:.5f}")
    check("fine grid more accurate (e32 < e16)", e32 < e16,
          f"e16={e16:.5f} e32={e32:.5f}")
    check("N=32 installed", abs(c32.get("installed_gamma", -1.0) - g32) < 1e-12,
          c32.get("installed_gamma"))

    # 5. 换半长板扫 ω=2：1.23±0.03
    st, sw = call("POST", "/api/sweep",
                  {"cells": 32, "partition": 0.5, "omegas": [2]})
    p_on = sw.get("points", [{}])[0].get("right_rms", 0.0)
    check("half N=32 w=2 after calibration 1.23+-0.03",
          abs(p_on - 1.23) <= 0.03, f"P={p_on:.5f}")
    check("sweep used installed g32",
          abs(sw.get("installed_gamma", 0.0) - g32) < 1e-9,
          sw.get("installed_gamma"))

    # 6. ω=2.5 多解 / 无解且留原值
    st, cm = call("POST", "/api/calibrate",
                  {"cells": 32, "partition": 0, "omega": 2.5, "target": 0.272})
    check("w=2.5 t=0.272 -> multiple_solutions",
          st == 200 and cm.get("calibration_status") == "multiple_solutions" and
          cm.get("root_count", 0) >= 2,
          f"status={cm.get('calibration_status')} roots={cm.get('roots')}")
    check("multiple keeps installed g32",
          abs(cm.get("installed_gamma", 0.0) - g32) < 1e-12,
          f"installed={cm.get('installed_gamma')}")
    check("multiple state_unchanged", cm.get("state_unchanged") is True)
    check("multiple single gamma field null", cm.get("gamma") is None)

    st, cn = call("POST", "/api/calibrate",
                  {"cells": 32, "partition": 0.0, "omega": 2.5, "target": 0.25})
    check("w=2.5 t=0.25 -> no_solution",
          st == 200 and cn.get("calibration_status") == "no_solution" and
          cn.get("root_count") == 0,
          f"status={cn.get('calibration_status')} roots={cn.get('roots')}")
    check("no-solution keeps installed g32",
          abs(cn.get("installed_gamma", 0.0) - g32) < 1e-12,
          cn.get("installed_gamma"))

    st, stt = call("GET", "/api/state")
    check("GET /api/state still g32",
          abs(stt.get("installed_gamma", 0.0) - g32) < 1e-12,
          stt.get("installed_gamma"))

    # 7. 别名字段 + 64 点扫频
    st, ca = call("POST", "/api/calibrate",
                  {"cells_per_side": 32, "plate": 0, "frequency": 3.0,
                   "target_pressure": 0.42})
    check("alias fields calibrate",
          ca.get("calibration_status") == "unique" and
          abs(ca.get("gamma", 0.0) - g32) < 1e-9, ca.get("gamma"))

    ws = [0.2 + 7.6 * i / 63 for i in range(64)]
    st, big = call("POST", "/api/sweep",
                   {"grid": 32, "plate_length": 0.0, "frequencies": ws})
    check("64-point sweep",
          st == 200 and len(big.get("points", [])) == 64 and
          all(p["right_rms"] > 0.0 for p in big.get("points", [])),
          f"n={len(big.get('points', []))}")

    # 8. 非法输入 -> 400
    bad_cases = [
        ("/api/calibrate", {"cells": 24, "partition": 0, "omega": 3, "target": 0.42}),
        ("/api/calibrate", {"cells": 32, "partition": 0, "omega": 0, "target": 0.42}),
        ("/api/calibrate", {"cells": 32, "partition": 0, "omega": 9, "target": 0.42}),
        ("/api/calibrate", {"cells": 32, "partition": 0.25, "omega": 3, "target": 0.42}),
        ("/api/calibrate", {"cells": 32, "partition": 0, "omega": 3}),
        ("/api/sweep", {"cells": 32, "partition": 0, "omegas": []}),
        ("/api/sweep", {"cells": 32, "partition": 0, "omegas": [1.0] * 65}),
        ("/api/sweep", {"cells": 32, "partition": 0, "omegas": [2.0, 0.0]}),
        ("/api/sweep", {"cells": 32, "partition": 0, "omegas": [2.0, 8.5]}),
        ("/api/sweep", {"cells": 32, "partition": 0.5, "omegas": "nope"}),
    ]
    for path, payload in bad_cases:
        st, body = call("POST", path, payload)
        err = body.get("error") if isinstance(body, dict) else body
        check(f"400 {path} {json.dumps(payload, ensure_ascii=False)[:60]}",
              st == 400, f"status={st} err={err}")

    st, _ = call("POST", "/api/nope", {"x": 1})
    check("unknown POST route 404", st == 404, st)
    st, _ = call("DELETE", "/api/state")
    check("unsupported method 405", st == 405, st)

    # 9. 复位
    st, rs = call("POST", "/api/reset")
    check("POST /api/reset gamma=0",
          st == 200 and abs(rs.get("installed_gamma", -1.0)) < 1e-12,
          rs.get("installed_gamma"))
    st, swr = call("POST", "/api/sweep",
                  {"cells": 32, "partition": 0.5, "omegas": [2]})
    p_reset = swr.get("points", [{}])[0].get("right_rms", 0.0)
    check("after reset half w=2 P>5 again", p_reset > 5.0, p_reset)

    print("\n服务进程峰值 RSS（末次响应）: %s MiB" % big.get("peak_rss_mib"))
    if fails:
        print(f"\nHTTP 验收失败 {len(fails)} 项:")
        for f in fails:
            print("  -", f)
        return 1
    print("\nHTTP 全流程验收全部通过。")
    return 0


if __name__ == "__main__":
    sys.exit(main())
