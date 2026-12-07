"""Stretch ST2: ước lượng τ bằng cross-correlation tốc độ quay (yaw-rate) odom ↔ LiDAR.

Không dùng camera và không cần biết extrinsics θ, d.
Chạy:
    python stretch/xcorr_offset.py
Sinh:
    results/stretch_ST2.json
    results/fig_stretch_ST2.png
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

LAB = Path(__file__).resolve().parents[1]
if str(LAB) not in sys.path:
    sys.path.insert(0, str(LAB))

from lib.io import load_log, write_json  # noqa: E402
from lib.poles import scan_centers  # noqa: E402


def wall_yaw_series(lidar: dict, half_window_deg: float = 35.0) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Ước lượng tốc độ quay robot từ góc pháp tuyến tường trong vùng đối xứng quanh điểm gần nhất.

    Chỉ lấy điểm tường trong ±half_window_deg quanh điểm gần gốc LiDAR nhất để triệt tiêu độ bất đối xứng
    của đoạn tường hữu hạn và giảm sai lệch do méo vòng quét (skew) khi robot quay nhanh.
    Trả (t1, t2, omega_lidar): hai đầu khoảng thời gian raw (scan_stamp + t_rel_eff) và tốc độ quay (rad/s).
    """
    stamps = lidar["scan_stamp"]
    half_rad = np.radians(half_window_deg)
    phi_list, t_eff_list = [], []
    for s in range(stamps.size):
        m = (lidar["scan_id"] == s) & (lidar["label"] == 0)
        if m.sum() < 10:
            continue
        pts = lidar["points"][m]
        xy = pts[:, :2]
        dists = np.linalg.norm(xy, axis=1)
        i_min = int(np.argmin(dists))
        ang0 = np.arctan2(xy[i_min, 1], xy[i_min, 0])
        az = np.arctan2(xy[:, 1], xy[:, 0])
        da = (az - ang0 + np.pi) % (2.0 * np.pi) - np.pi
        near = np.abs(da) <= half_rad
        if near.sum() < 6:
            near = np.ones(xy.shape[0], dtype=bool)
        xy_n = xy[near]
        tr_n = pts[near, 3]
        mean = xy_n.mean(axis=0)
        _, _, vt = np.linalg.svd(xy_n - mean, full_matrices=False)
        normal = vt[-1]
        if np.dot(normal, mean) < 0.0:
            normal = -normal
        phi_list.append(float(np.arctan2(normal[1], normal[0])))
        t_eff_list.append(float(stamps[s] + np.mean(tr_n)))

    phi = np.unwrap(np.asarray(phi_list, dtype=float))
    t_eff = np.asarray(t_eff_list, dtype=float)
    dt = np.diff(t_eff)
    # Tường đứng yên trong {W}: robot quay +Δyaw → pháp tuyến tường trong {L} quay −Δyaw
    omega = -np.diff(phi) / dt
    return t_eff[:-1], t_eff[1:], omega


def poles_kabsch_yaw_series(lidar: dict, pole_radius: float) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Ước lượng tốc độ quay robot bằng xoay cứng 2D (Kabsch) giữa cụm tâm cọc ở hai vòng quét liên tiếp.

    Do trừ tâm khối của các cọc chung, góc xoay suy ra bất biến với chuyển động tịnh tiến của robot.
    Trả (t1, t2, omega_lidar).
    """
    stamps = lidar["scan_stamp"]
    cen = scan_centers(lidar, pole_radius)
    t1_list, t2_list, w_list = [], [], []
    for s in range(stamps.size - 1):
        m1 = cen["scan_id"] == s
        m2 = cen["scan_id"] == (s + 1)
        d1 = {int(p): (c[:2], float(tr)) for p, c, tr in zip(cen["pole_id"][m1], cen["c_L"][m1], cen["t_rel"][m1])}
        d2 = {int(p): (c[:2], float(tr)) for p, c, tr in zip(cen["pole_id"][m2], cen["c_L"][m2], cen["t_rel"][m2])}
        common = sorted(set(d1) & set(d2))
        if len(common) < 2:
            continue
        p1 = np.array([d1[p][0] for p in common], dtype=float)
        p2 = np.array([d2[p][0] for p in common], dtype=float)
        q1 = p1 - p1.mean(axis=0)
        q2 = p2 - p2.mean(axis=0)
        dot = float(np.sum(q1[:, 0] * q2[:, 0] + q1[:, 1] * q2[:, 1]))
        cross = float(np.sum(q1[:, 0] * q2[:, 1] - q1[:, 1] * q2[:, 0]))
        dyaw = float(np.arctan2(-cross, dot))
        t1 = float(stamps[s] + np.mean([d1[p][1] for p in common]))
        t2 = float(stamps[s + 1] + np.mean([d2[p][1] for p in common]))
        t1_list.append(t1)
        t2_list.append(t2)
        w_list.append(dyaw / (t2 - t1))
    return np.asarray(t1_list, dtype=float), np.asarray(t2_list, dtype=float), np.asarray(w_list, dtype=float)


def sweep_xcorr(
    t1: np.ndarray,
    t2: np.ndarray,
    omega_lidar: np.ndarray,
    odom: dict,
    grid_ms: np.ndarray,
    window: tuple[float, float] | None = None,
) -> dict:
    """Quét τ trên grid_ms, tính tương quan chuẩn hoá (cosine & Pearson) và RMSE với yaw-rate của odometry."""
    t_od = np.asarray(odom["t"], dtype=float)
    yaw_od = np.unwrap(np.asarray(odom["yaw"], dtype=float))
    t_mid = 0.5 * (t1 + t2)

    if window is not None:
        mask_w = (t_mid >= window[0]) & (t_mid <= window[1])
        t1, t2, omega_lidar = t1[mask_w], t2[mask_w], omega_lidar[mask_w]

    dt = t2 - t1
    # Giữ tập mẫu chung hợp lệ cho toàn dải grid_ms để đường cost/xcorr trơn, không đổi tập mẫu
    tau_min = float(grid_ms.min()) / 1000.0
    tau_max = float(grid_ms.max()) / 1000.0
    keep = (t1 - tau_max >= t_od[0]) & (t2 - tau_min <= t_od[-1])
    t1, t2, dt, wl = t1[keep], t2[keep], dt[keep], omega_lidar[keep]

    corrs = np.empty(grid_ms.size, dtype=float)
    pearsons = np.empty(grid_ms.size, dtype=float)
    rmses = np.empty(grid_ms.size, dtype=float)
    wl_norm = float(np.linalg.norm(wl))
    wl_c = wl - wl.mean()
    wl_c_norm = float(np.linalg.norm(wl_c))

    for i, ms in enumerate(grid_ms):
        tau = float(ms) / 1000.0
        w_od = (np.interp(t2 - tau, t_od, yaw_od) - np.interp(t1 - tau, t_od, yaw_od)) / dt
        wod_norm = float(np.linalg.norm(w_od))
        corrs[i] = float(np.dot(wl, w_od) / (wl_norm * wod_norm)) if (wl_norm > 1e-12 and wod_norm > 1e-12) else float("nan")
        wod_c = w_od - w_od.mean()
        wod_c_norm = float(np.linalg.norm(wod_c))
        pearsons[i] = float(np.dot(wl_c, wod_c) / (wl_c_norm * wod_c_norm)) if (wl_c_norm > 1e-12 and wod_c_norm > 1e-12) else float("nan")
        rmses[i] = float(np.sqrt(np.mean((wl - w_od) ** 2)))

    i_corr = int(np.nanargmax(corrs))
    i_rmse = int(np.nanargmin(rmses))
    return {
        "n_intervals": int(wl.size),
        "tau_xcorr_ms": float(grid_ms[i_corr]),
        "peak_cosine_corr": float(corrs[i_corr]),
        "peak_pearson_corr": float(pearsons[i_corr]),
        "tau_rmse_ms": float(grid_ms[i_rmse]),
        "min_rmse_rad_s": float(rmses[i_rmse]),
        "corr_range": float(np.nanmax(corrs) - np.nanmin(corrs)),
        "rmse_range_rad_s": float(np.nanmax(rmses) - np.nanmin(rmses)),
        "corrs": corrs,
        "rmses": rmses,
    }


def main() -> int:
    log = load_log(LAB / "data" / "my_log")
    grid_ms = np.arange(-50.0, 250.0 + 1e-9, 0.25)

    t1_w, t2_w, om_w = wall_yaw_series(log.lidar)
    t1_p, t2_p, om_p = poles_kabsch_yaw_series(log.lidar, log.calib["pole_radius"])

    res_wall_full = sweep_xcorr(t1_w, t2_w, om_w, log.odom, grid_ms)
    res_poles_full = sweep_xcorr(t1_p, t2_p, om_p, log.odom, grid_ms)
    # Kiểm chứng tính đo được: đoạn không quay (S0–S2) và đoạn quay đều không có cạnh lên/xuống (S3 plateau)
    res_wall_no_rot = sweep_xcorr(t1_w, t2_w, om_w, log.odom, grid_ms, window=(0.5, 16.5))
    s3_t0, s3_t1 = log.segment("S3")
    res_wall_s3_plateau = sweep_xcorr(t1_w, t2_w, om_w, log.odom, grid_ms, window=(s3_t0 + 0.3, s3_t1 - 0.1))

    cp5_path = LAB / "results" / "cp5_time.json"
    tau_cp5_ms = float(json.loads(cp5_path.read_text(encoding="utf-8"))["tau_ms"]) if cp5_path.exists() else None

    out = {
        "mshv": log.meta.get("mshv"),
        "cp5_estimate_tau_ms": tau_cp5_ms,
        "wall_local_xcorr": {
            "n_intervals": res_wall_full["n_intervals"],
            "tau_xcorr_ms": res_wall_full["tau_xcorr_ms"],
            "tau_rmse_ms": res_wall_full["tau_rmse_ms"],
            "peak_cosine_corr": res_wall_full["peak_cosine_corr"],
            "peak_pearson_corr": res_wall_full["peak_pearson_corr"],
            "min_rmse_rad_s": res_wall_full["min_rmse_rad_s"],
            "diff_vs_cp5_ms": None if tau_cp5_ms is None else res_wall_full["tau_xcorr_ms"] - tau_cp5_ms,
        },
        "poles_kabsch_xcorr": {
            "n_intervals": res_poles_full["n_intervals"],
            "tau_xcorr_ms": res_poles_full["tau_xcorr_ms"],
            "tau_rmse_ms": res_poles_full["tau_rmse_ms"],
            "peak_cosine_corr": res_poles_full["peak_cosine_corr"],
            "peak_pearson_corr": res_poles_full["peak_pearson_corr"],
            "min_rmse_rad_s": res_poles_full["min_rmse_rad_s"],
            "diff_vs_cp5_ms": None if tau_cp5_ms is None else res_poles_full["tau_xcorr_ms"] - tau_cp5_ms,
        },
        "observability_ablation": {
            "S0_to_S2_no_rotation": {
                "n_intervals": res_wall_no_rot["n_intervals"],
                "tau_xcorr_ms": res_wall_no_rot["tau_xcorr_ms"],
                "peak_cosine_corr": res_wall_no_rot["peak_cosine_corr"],
                "rmse_range_rad_s": res_wall_no_rot["rmse_range_rad_s"],
            },
            "S3_constant_plateau_only": {
                "n_intervals": res_wall_s3_plateau["n_intervals"],
                "tau_xcorr_ms": res_wall_s3_plateau["tau_xcorr_ms"],
                "peak_cosine_corr": res_wall_s3_plateau["peak_cosine_corr"],
                "corr_range": res_wall_s3_plateau["corr_range"],
                "rmse_range_rad_s": res_wall_s3_plateau["rmse_range_rad_s"],
            },
        },
    }
    write_json(LAB / "results" / "stretch_ST2.json", out)

    # Vẽ hình minh hoạ: trên là khớp ω(t), dưới trái là xcorr zoom quanh đỉnh, dưới phải là RMSE ω theo τ
    plt.rcParams.update({"figure.dpi": 115, "font.size": 8.5, "axes.spines.top": False, "axes.spines.right": False})
    fig = plt.figure(figsize=(8.2, 5.4))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.05, 1.0])
    ax1 = fig.add_subplot(gs[0, :])
    ax2 = fig.add_subplot(gs[1, 0])
    ax3 = fig.add_subplot(gs[1, 1])

    tau_est = res_wall_full["tau_xcorr_ms"] / 1000.0
    t_od = log.odom["t"]
    yaw_od = np.unwrap(log.odom["yaw"])
    w_od_smooth = np.gradient(yaw_od, t_od)
    m_plot = t_od >= 16.0
    ax1.plot(t_od[m_plot], np.degrees(w_od_smooth[m_plot]), color="black", lw=1.4, label="odometry ω(t)")
    t_mid_w = 0.5 * (t1_w + t2_w)
    m_w = t_mid_w >= 16.0
    ax1.plot(t_mid_w[m_w], np.degrees(om_w[m_w]), color="#d1495b", ls="--", lw=1.1, label="LiDAR tường (chưa bù τ)")
    ax1.plot(t_mid_w[m_w] - tau_est, np.degrees(om_w[m_w]), color="#2f6db5", lw=1.4,
             label=f"LiDAR tường (đã bù τ = {res_wall_full['tau_xcorr_ms']:.2f} ms)")
    ax1.set_xlabel("thời gian t (s)")
    ax1.set_ylabel("tốc độ quay ω (°/s)")
    ax1.set_title("ST2 · Khớp tốc độ quay odometry và LiDAR quanh đoạn quay S3 (không dùng camera)")
    ax1.legend(frameon=False, loc="lower center")

    ax2.plot(grid_ms, res_wall_full["corrs"], color="#2f6db5", lw=1.5,
             label=f"Tường toàn log ({res_wall_full['tau_xcorr_ms']:.2f} ms)")
    ax2.plot(grid_ms, res_poles_full["corrs"], color="#3a9d5d", lw=1.3,
             label=f"Cọc Kabsch ({res_poles_full['tau_xcorr_ms']:.2f} ms)")
    ax2.plot(grid_ms, res_wall_s3_plateau["corrs"], color="#d1495b", ls="--", lw=1.2,
             label="Chỉ đỉnh phẳng S3 (phẳng)")
    if tau_cp5_ms is not None:
        ax2.axvline(tau_cp5_ms, color="black", ls=":", lw=1.0, label=f"CP5 ({tau_cp5_ms:.2f} ms)")
    ax2.set_ylim(0.975, 1.002)
    ax2.set_xlabel("τ thử (ms)")
    ax2.set_ylabel("tương quan cosine")
    ax2.set_title("Zoom tương quan (có quay)")
    ax2.legend(frameon=False, loc="lower center", fontsize=7.5)

    ax3.plot(grid_ms, np.degrees(res_wall_full["rmses"]), color="#2f6db5", lw=1.5, label="Tường toàn log")
    ax3.plot(grid_ms, np.degrees(res_poles_full["rmses"]), color="#3a9d5d", lw=1.3, label="Cọc Kabsch")
    ax3.plot(grid_ms, np.degrees(res_wall_no_rot["rmses"]), color="#8a8a8a", ls="--", lw=1.1,
             label="Chỉ S0–S2 (không quay)")
    if tau_cp5_ms is not None:
        ax3.axvline(tau_cp5_ms, color="black", ls=":", lw=1.0, label=f"CP5 ({tau_cp5_ms:.2f} ms)")
    ax3.set_yscale("log")
    ax3.set_xlabel("τ thử (ms)")
    ax3.set_ylabel("RMSE tốc độ quay (°/s)")
    ax3.set_title("RMSE ω theo τ (toàn log vs S0–S2)")
    ax3.legend(frameon=False, loc="lower right", fontsize=7.5)

    fig.tight_layout()
    fig.savefig(LAB / "results" / "fig_stretch_ST2.png")
    plt.close(fig)

    print(json.dumps(out, indent=2, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
