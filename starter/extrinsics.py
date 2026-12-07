"""CP4 · Chẩn đoán lệch khi đứng yên (slide 37–39, 52).

Khi robot đứng yên, độ trễ thời gian không gây lệch, nên mọi lệch giữa LiDAR và camera ở đoạn S0 đều do
sai số lắp đặt. Từ dữ liệu chỉ đo được ᶜT_L, nên lab quy ước coi ᴮT_C là đúng và sửa ᴮT_L (docs/FRAMES.md):
    ᴮT_L_mới = make_T(rot_z(theta) @ R_cũ, t_cũ + (0, d, 0))
"""
from __future__ import annotations

import numpy as np

from lib.poles import scan_centers

from . import camera, frames


def pole_residuals(log, calib: dict, segment: str = "S0") -> dict:
    """Độ lệch pixel giữa tâm cọc từ LiDAR (đã chiếu lên ảnh) và vị trí cọc camera phát hiện, trung bình theo từng cọc.

    Các bước:
      1. Lấy tâm cọc trong {L} (lib.poles.scan_centers) ở các vòng quét có scan_stamp thuộc đoạn;
         lấy trung bình theo từng cọc.
      2. Lấy (u, v) của camera có t_meas thuộc đoạn; lấy trung bình theo từng cọc.
      3. Đưa tâm LiDAR sang {C} bằng frames.lidar_to_camera_T(calib["T_B_L"], calib["T_B_C"]).
      4. Chiếu lên ảnh bằng camera.project.
    Chỉ giữ các cọc có ở cả hai nguồn.

    Trả dict các mảng (theo pole_id tăng dần): pole_id, Z (độ sâu trong {C}, m), du, dv (px, LiDAR − camera),
    c_L (n, 3) tâm trung bình trong {L}, uv_cam (n, 2).
    """
    t0, t1 = log.segment(segment)
    cen = scan_centers(log.lidar, calib["pole_radius"])
    stamps = log.lidar["scan_stamp"][cen["scan_id"]]
    m_l = (stamps >= t0) & (stamps <= t1)
    lidar_by_id: dict[int, np.ndarray] = {}
    for pid in np.unique(cen["pole_id"][m_l]):
        pm = m_l & (cen["pole_id"] == pid)
        lidar_by_id[int(pid)] = cen["c_L"][pm].mean(axis=0)

    cam = log.camera
    m_c = (cam["t_meas"] >= t0) & (cam["t_meas"] <= t1)
    cam_by_id: dict[int, np.ndarray] = {}
    for pid in np.unique(cam["pole_id"][m_c]):
        pm = m_c & (cam["pole_id"] == pid)
        cam_by_id[int(pid)] = np.array([cam["u"][pm].mean(), cam["v"][pm].mean()], dtype=float)

    common_ids = sorted(set(lidar_by_id) & set(cam_by_id))
    if not common_ids:
        return {
            "pole_id": np.array([], dtype=int),
            "Z": np.array([], dtype=float),
            "du": np.array([], dtype=float),
            "dv": np.array([], dtype=float),
            "c_L": np.zeros((0, 3), dtype=float),
            "uv_cam": np.zeros((0, 2), dtype=float),
        }

    c_L = np.array([lidar_by_id[pid] for pid in common_ids], dtype=float)
    uv_cam = np.array([cam_by_id[pid] for pid in common_ids], dtype=float)
    T_C_L = frames.lidar_to_camera_T(calib["T_B_L"], calib["T_B_C"])
    P_C = frames.transform(T_C_L, c_L)
    uv_lidar, _ = camera.project(calib["K"], P_C)
    return {
        "pole_id": np.asarray(common_ids, dtype=int),
        "Z": P_C[:, 2].astype(float),
        "du": (uv_lidar[:, 0] - uv_cam[:, 0]).astype(float),
        "dv": (uv_lidar[:, 1] - uv_cam[:, 1]).astype(float),
        "c_L": c_L,
        "uv_cam": uv_cam,
    }


def classify_offset(Z, du, f: float) -> dict:
    """Phép thử slide 38: fit du = a + b/Z (bình phương tối thiểu).

    Lệch xoay θ cho Δu ≈ f·tanθ không đổi theo khoảng cách (số hạng a); lệch tịnh tiến d cho Δu ≈ f·d/Z (số hạng b).
    Trả {"a_px", "b_px_m", "theta_deg" = degrees(atan(a/f)), "d_m" = b/f,
         "kind": "rotation" nếu |d| < 0,01 m, "translation" nếu |a| < 1 px, ngược lại "both"}.
    Cần ít nhất 2 khoảng cách khác nhau; ít hơn thì ném ValueError.
    """
    Z = np.asarray(Z, dtype=float).ravel()
    du = np.asarray(du, dtype=float).ravel()
    if Z.size < 2 or du.size != Z.size or np.unique(Z).size < 2 or np.ptp(Z) < 1e-12:
        raise ValueError("Cần ít nhất 2 khoảng cách Z khác nhau để tách lệch xoay và lệch tịnh tiến")
    A = np.column_stack([np.ones_like(Z), 1.0 / Z])
    (a, b), *_ = np.linalg.lstsq(A, du, rcond=None)
    a, b, f = float(a), float(b), float(f)
    theta_deg = float(np.degrees(np.arctan(a / f)))
    d_m = float(b / f)
    if abs(d_m) < 0.01:
        kind = "rotation"
    elif abs(a) < 1.0:
        kind = "translation"
    else:
        kind = "both"
    return {
        "a_px": a,
        "b_px_m": b,
        "theta_deg": theta_deg,
        "d_m": d_m,
        "kind": kind,
    }


def refine_extrinsics(log, calib: dict, init: dict | None = None,
                      span_deg: float = 0.3, span_m: float = 0.03) -> tuple[dict, dict]:
    """Ước lượng (theta, d) bằng quét lưới, cực tiểu RMS pixel trên đoạn S0.

    init: kết quả classify_offset (dùng theta_deg, d_m làm tâm lưới); None thì tự gọi pole_residuals + classify_offset.
    Lưới thô: theta trong [theta_init − span_deg, theta_init + span_deg], d trong [d_init − span_m, d_init + span_m],
    mỗi chiều 31 điểm. Sau đó quét lưới mịn 31×31 quanh điểm tốt nhất, với bước bằng 1/10 bước của lưới thô.
    Trả (calib_mới, info) với calib_mới là bản sao calib có T_B_L đã sửa theo quy ước đầu tệp,
    info = {"theta_deg", "d_m", "rms_before_px", "rms_after_px"}.
    """
    res = pole_residuals(log, calib, segment="S0")
    if init is None:
        init = classify_offset(res["Z"], res["du"], calib["K"][0, 0])

    c_L = res["c_L"]
    uv_cam = res["uv_cam"]
    K = np.asarray(calib["K"], dtype=float)
    T_B_L_old = np.asarray(calib["T_B_L"], dtype=float)
    R_old = T_B_L_old[:3, :3]
    t_old = T_B_L_old[:3, 3]
    T_C_B = frames.inv_T(calib["T_B_C"])

    def make_candidate_T(theta_deg: float, d_m: float) -> np.ndarray:
        return frames.make_T(
            frames.rot_z(np.radians(theta_deg)) @ R_old,
            t_old + np.array([0.0, d_m, 0.0]),
        )

    def cost(theta_deg: float, d_m: float) -> float:
        T_C_L = frames.chain(T_C_B, make_candidate_T(theta_deg, d_m))
        P_C = frames.transform(T_C_L, c_L)
        uv_hat, _ = camera.project(K, P_C)
        return camera.reprojection_rmse(uv_cam, uv_hat)

    rms_before = cost(0.0, 0.0)

    def search_grid(thetas: np.ndarray, ds: np.ndarray) -> tuple[float, float, float]:
        best_th, best_d, best_rms = float(thetas[0]), float(ds[0]), float("inf")
        for th in thetas:
            for d in ds:
                r = cost(float(th), float(d))
                if np.isfinite(r) and r < best_rms:
                    best_th, best_d, best_rms = float(th), float(d), r
        return best_th, best_d, best_rms

    th_init, d_init = float(init["theta_deg"]), float(init["d_m"])
    thetas_coarse = np.linspace(th_init - span_deg, th_init + span_deg, 31)
    ds_coarse = np.linspace(d_init - span_m, d_init + span_m, 31)
    best_th, best_d, _ = search_grid(thetas_coarse, ds_coarse)

    step_th_fine = (thetas_coarse[1] - thetas_coarse[0]) / 10.0
    step_d_fine = (ds_coarse[1] - ds_coarse[0]) / 10.0
    offsets = np.arange(-15, 16, dtype=float)
    best_th, best_d, rms_after = search_grid(best_th + offsets * step_th_fine, best_d + offsets * step_d_fine)

    new_calib = dict(calib)
    new_calib["T_B_L"] = make_candidate_T(best_th, best_d)
    info = {
        "theta_deg": float(best_th),
        "d_m": float(best_d),
        "rms_before_px": float(rms_before),
        "rms_after_px": float(rms_after),
    }
    return new_calib, info
