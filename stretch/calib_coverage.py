"""Stretch ST3: RMS tái chiếu thấp chưa chắc calibration đúng (độ phủ bàn cờ).

Mô phỏng hiệu chuẩn camera 1280×720 (f = 800 px, cx = 640, cy = 360, k1 = −0,15) bằng bàn cờ 8×6 góc trong
theo hai cách chụp:
  1. `center`: bàn cờ chỉ nằm trong vùng giữa ảnh (~30% khung hình).
  2. `full`: bàn cờ phủ đều cả trung tâm, bốn cạnh và bốn góc ảnh.

Chạy:
    python stretch/calib_coverage.py
Sinh:
    results/stretch_ST3.json
    results/fig_stretch_ST3.png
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

from lib.io import write_json  # noqa: E402

WIDTH, HEIGHT = 1280, 720
F_TRUE, CX_TRUE, CY_TRUE, K1_TRUE = 800.0, 640.0, 360.0, -0.15
NOISE_PX = 0.5


def make_board(nx: int = 8, ny: int = 6, square_m: float = 0.05) -> np.ndarray:
    xs, ys = np.meshgrid(np.arange(nx) - 0.5 * (nx - 1), np.arange(ny) - 0.5 * (ny - 1))
    return np.column_stack([xs.ravel() * square_m, ys.ravel() * square_m, np.zeros(xs.size, dtype=float)])


def rodrigues(r: np.ndarray) -> np.ndarray:
    th = float(np.linalg.norm(r))
    if th < 1e-12:
        k_mat = np.array([[0.0, -r[2], r[1]], [r[2], 0.0, -r[0]], [-r[1], r[0], 0.0]], dtype=float)
        return np.eye(3) + k_mat
    k = r / th
    k_mat = np.array([[0.0, -k[2], k[1]], [k[2], 0.0, -k[0]], [-k[1], k[0], 0.0]], dtype=float)
    return np.eye(3) + np.sin(th) * k_mat + (1.0 - np.cos(th)) * (k_mat @ k_mat)


def project_board(f: float, cx: float, cy: float, k1: float, rvec: np.ndarray, tvec: np.ndarray,
                  p_board: np.ndarray) -> np.ndarray:
    rot = rodrigues(rvec)
    pts = p_board @ rot.T + tvec
    x = pts[:, 0] / pts[:, 2]
    y = pts[:, 1] / pts[:, 2]
    r2 = x * x + y * y
    rad = 1.0 + k1 * r2
    return np.column_stack([f * x * rad + cx, f * y * rad + cy])


def sample_views(rng: np.random.Generator, mode: str, p_board: np.ndarray, n_views: int = 15) -> list[tuple]:
    """Sinh các góc chụp bàn cờ nằm hoàn toàn trong vùng quy định (vùng giữa hoặc phủ đều toàn ảnh)."""
    targets = []
    if mode == "full":
        for gx in np.linspace(-0.46, 0.46, 4):
            for gy in np.linspace(-0.26, 0.26, 3):
                targets.append((float(gx), float(gy)))
        targets += [(0.0, 0.0), (-0.25, 0.0), (0.25, 0.0)]

    views = []
    attempts = 0
    while len(views) < n_views and attempts < 8000:
        attempts += 1
        rx = float(rng.uniform(-0.60, 0.60))
        ry = float(rng.uniform(-0.60, 0.60))
        rz = float(rng.uniform(-0.45, 0.45))
        if abs(rx) + abs(ry) < 0.30:
            continue
        rvec = np.array([rx, ry, rz], dtype=float)
        if mode == "center":
            tz = float(rng.uniform(1.6, 2.3))
            tx = float(rng.uniform(-0.10, 0.10)) * tz
            ty = float(rng.uniform(-0.06, 0.06)) * tz
            u_bounds = (WIDTH * 0.35, WIDTH * 0.65)
            v_bounds = (HEIGHT * 0.33, HEIGHT * 0.67)
        else:
            gx, gy = targets[len(views) % len(targets)]
            tz = float(rng.uniform(0.85, 1.35))
            tx = (gx + float(rng.uniform(-0.04, 0.04))) * tz
            ty = (gy + float(rng.uniform(-0.04, 0.04))) * tz
            u_bounds = (25.0, WIDTH - 25.0)
            v_bounds = (25.0, HEIGHT - 25.0)
        tvec = np.array([tx, ty, tz], dtype=float)
        uv = project_board(F_TRUE, CX_TRUE, CY_TRUE, K1_TRUE, rvec, tvec, p_board)
        if (uv[:, 0].min() >= u_bounds[0] and uv[:, 0].max() <= u_bounds[1]
                and uv[:, 1].min() >= v_bounds[0] and uv[:, 1].max() <= v_bounds[1]):
            views.append((rvec, tvec, uv))
    if len(views) < n_views:
        raise RuntimeError(f"Không sinh đủ {n_views} góc chụp cho chế độ {mode}")
    return views


def bundle_adjust(obs_views: list[np.ndarray], p_board: np.ndarray, p_init: np.ndarray) -> tuple[np.ndarray, float, float]:
    """Levenberg-Marquardt đồng thời tối ưu (f, cx, cy, k1) và pose 6-DoF của tất cả các góc chụp."""
    p = p_init.astype(float).copy()
    n_v = len(obs_views)
    obs = np.vstack(obs_views).ravel()

    def residuals(params: np.ndarray) -> np.ndarray:
        f, cx, cy, k1 = params[:4]
        preds = [project_board(f, cx, cy, k1, params[4 + 6 * i: 7 + 6 * i], params[7 + 6 * i: 10 + 6 * i], p_board)
                 for i in range(n_v)]
        return np.vstack(preds).ravel() - obs

    lam = 1e-3
    r = residuals(p)
    cost = float(np.dot(r, r))
    eps = 1e-6
    jac = np.zeros((r.size, p.size), dtype=float)

    for _ in range(35):
        jac.fill(0.0)
        for j in range(p.size):
            h = eps * max(1.0, abs(float(p[j])))
            p_plus = p.copy()
            p_plus[j] += h
            jac[:, j] = (residuals(p_plus) - r) / h
        jtj = jac.T @ jac
        jtr = jac.T @ r
        diag = np.maximum(np.diag(jtj), 1e-6)
        step = np.linalg.solve(jtj + lam * np.diag(diag), -jtr)
        p_new = p + step
        r_new = residuals(p_new)
        c_new = float(np.dot(r_new, r_new))
        if c_new < cost:
            p, r, cost = p_new, r_new, c_new
            lam = max(lam * 0.3, 1e-9)
            if float(np.linalg.norm(step)) < 1e-7:
                break
        else:
            lam *= 5.0

    # Độ bất định lý thuyết Cramér–Rao (σ_f, σ_k1) từ ma trận hiệp phương sai của khối nội tham số (Schur complement)
    jtj = jac.T @ jac
    a_blk = jtj[:4, :4]
    b_blk = jtj[:4, 4:]
    d_blk = jtj[4:, 4:] + 1e-12 * np.eye(jtj.shape[0] - 4)
    schur = a_blk - b_blk @ np.linalg.solve(d_blk, b_blk.T)
    cov_intr = (NOISE_PX ** 2) * np.linalg.pinv(schur)
    sigma_f = float(np.sqrt(max(cov_intr[0, 0], 0.0)))
    sigma_k1 = float(np.sqrt(max(cov_intr[3, 3], 0.0)))

    err2 = np.sum(r.reshape(-1, 2) ** 2, axis=1)
    train_rms = float(np.sqrt(np.mean(err2)))
    return p, train_rms, (sigma_f, sigma_k1)


def pnp_reproj_rms(intr: np.ndarray, val_views: list[tuple], p_board: np.ndarray) -> float:
    """Đo RMS tái chiếu ngoài mẫu trên tập góc chụp phủ toàn khung hình (tối ưu lại pose 6-DoF với nội tham số cố định)."""
    f, cx, cy, k1 = (float(x) for x in intr)
    sq_errs = []
    eps = 1e-6
    for rv_gt, tv_gt, uv_gt in val_views:
        x = np.concatenate([rv_gt, tv_gt * (f / F_TRUE)]).astype(float)
        obs = uv_gt.ravel()

        def res(pose: np.ndarray) -> np.ndarray:
            return project_board(f, cx, cy, k1, pose[:3], pose[3:], p_board).ravel() - obs

        r = res(x)
        cost = float(np.dot(r, r))
        lam = 1e-3
        for _ in range(20):
            jac = np.zeros((r.size, 6), dtype=float)
            for j in range(6):
                h = eps * max(1.0, abs(float(x[j])))
                xp = x.copy()
                xp[j] += h
                jac[:, j] = (res(xp) - r) / h
            jtj = jac.T @ jac
            step = np.linalg.solve(jtj + lam * np.diag(np.maximum(np.diag(jtj), 1e-6)), -(jac.T @ r))
            x_new = x + step
            r_new = res(x_new)
            c_new = float(np.dot(r_new, r_new))
            if c_new < cost:
                x, r, cost = x_new, r_new, c_new
                lam = max(lam * 0.3, 1e-9)
                if float(np.linalg.norm(step)) < 1e-7:
                    break
            else:
                lam *= 5.0
        sq_errs.append(np.sum(r.reshape(-1, 2) ** 2, axis=1))
    return float(np.sqrt(np.mean(np.concatenate(sq_errs))))


def main() -> int:
    rng = np.random.default_rng(202603380)
    p_board = make_board()
    n_trials = 15
    n_views = 15
    val_views = sample_views(rng, "full", p_board, n_views=12)

    results_by_mode: dict[str, dict] = {}
    sample_corners: dict[str, np.ndarray] = {}

    for mode in ("center", "full"):
        train_rms_list, val_rms_list = [], []
        f_est_list, df_list, dk1_list, dc_list, sig_f_list, sig_k1_list = [], [], [], [], [], []

        for trial in range(n_trials):
            views = sample_views(rng, mode, p_board, n_views=n_views)
            if trial == 0:
                sample_corners[mode] = np.vstack([uv for _, _, uv in views])
            obs = [uv + rng.normal(0.0, NOISE_PX, uv.shape) for _, _, uv in views]

            p0 = [F_TRUE * 1.05, CX_TRUE + 8.0, CY_TRUE - 8.0, 0.0]
            for rv, tv, _ in views:
                p0.extend((rv + rng.normal(0.0, 0.02, 3)).tolist())
                p0.extend((tv * 1.05 + rng.normal(0.0, 0.02, 3)).tolist())

            p_est, tr_rms, (sig_f, sig_k1) = bundle_adjust(obs, p_board, np.asarray(p0, dtype=float))
            f_e, cx_e, cy_e, k1_e = (float(x) for x in p_est[:4])
            val_rms = pnp_reproj_rms(p_est[:4], val_views, p_board)

            train_rms_list.append(tr_rms)
            val_rms_list.append(val_rms)
            f_est_list.append(f_e)
            df_list.append(abs(f_e - F_TRUE))
            dk1_list.append(abs(k1_e - K1_TRUE))
            dc_list.append(float(np.hypot(cx_e - CX_TRUE, cy_e - CY_TRUE)))
            sig_f_list.append(sig_f)
            sig_k1_list.append(sig_k1)

        pts = sample_corners[mode]
        cov_u = float((pts[:, 0].max() - pts[:, 0].min()) / WIDTH * 100.0)
        cov_v = float((pts[:, 1].max() - pts[:, 1].min()) / HEIGHT * 100.0)
        results_by_mode[mode] = {
            "n_trials": n_trials,
            "n_views_per_trial": n_views,
            "coverage_width_pct": cov_u,
            "coverage_height_pct": cov_v,
            "train_rms_px_mean": float(np.mean(train_rms_list)),
            "train_rms_px_std": float(np.std(train_rms_list)),
            "val_full_frame_pnp_rms_px_mean": float(np.mean(val_rms_list)),
            "val_full_frame_pnp_rms_px_max": float(np.max(val_rms_list)),
            "f_abs_err_px_mean": float(np.mean(df_list)),
            "f_abs_err_px_median": float(np.median(df_list)),
            "f_abs_err_px_max": float(np.max(df_list)),
            "f_rel_err_pct_mean": float(np.mean(df_list) / F_TRUE * 100.0),
            "k1_abs_err_mean": float(np.mean(dk1_list)),
            "principal_point_err_px_mean": float(np.mean(dc_list)),
            "crlb_sigma_f_px_median": float(np.median(sig_f_list)),
            "crlb_sigma_k1_median": float(np.median(sig_k1_list)),
            "trial_train_rms_px": train_rms_list,
            "trial_val_rms_px": val_rms_list,
            "trial_f_abs_err_px": df_list,
        }

    out = {
        "ground_truth": {"width": WIDTH, "height": HEIGHT, "f_px": F_TRUE, "cx_px": CX_TRUE, "cy_px": CY_TRUE,
                         "k1": K1_TRUE, "corner_noise_px": NOISE_PX},
        "center_only": results_by_mode["center"],
        "full_coverage": results_by_mode["full"],
        "ratios_center_over_full": {
            "train_rms_ratio": results_by_mode["center"]["train_rms_px_mean"] / results_by_mode["full"]["train_rms_px_mean"],
            "f_abs_err_ratio": results_by_mode["center"]["f_abs_err_px_mean"] / results_by_mode["full"]["f_abs_err_px_mean"],
            "k1_abs_err_ratio": results_by_mode["center"]["k1_abs_err_mean"] / results_by_mode["full"]["k1_abs_err_mean"],
            "val_pnp_rms_ratio": results_by_mode["center"]["val_full_frame_pnp_rms_px_mean"]
            / results_by_mode["full"]["val_full_frame_pnp_rms_px_mean"],
        },
    }
    write_json(LAB / "results" / "stretch_ST3.json", out)

    # Vẽ hình so sánh 3 panel
    plt.rcParams.update({"figure.dpi": 115, "font.size": 8.5, "axes.spines.top": False, "axes.spines.right": False})
    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(10.2, 3.4))

    ax1.scatter(sample_corners["full"][:, 0], sample_corners["full"][:, 1], s=4, alpha=0.55, color="#2f6db5",
                label="Phủ đều toàn ảnh")
    ax1.scatter(sample_corners["center"][:, 0], sample_corners["center"][:, 1], s=5, alpha=0.75, color="#d1495b",
                label="Chỉ vùng giữa")
    ax1.set_xlim(0, WIDTH)
    ax1.set_ylim(HEIGHT, 0)
    ax1.set_aspect("equal", adjustable="box")
    ax1.set_xlabel("u (px)")
    ax1.set_ylabel("v (px)")
    ax1.set_title("Độ phủ góc bàn cờ (1280×720)")
    ax1.legend(frameon=False, loc="lower right", fontsize=7.5, markerscale=2)

    x_idx = np.arange(2)
    w_bar = 0.34
    tr_vals = [results_by_mode["center"]["train_rms_px_mean"], results_by_mode["full"]["train_rms_px_mean"]]
    va_vals = [results_by_mode["center"]["val_full_frame_pnp_rms_px_mean"],
               results_by_mode["full"]["val_full_frame_pnp_rms_px_mean"]]
    b1 = ax2.bar(x_idx - w_bar / 2, tr_vals, w_bar, color="#3a9d5d", label="RMS trên tập train")
    b2 = ax2.bar(x_idx + w_bar / 2, va_vals, w_bar, color="#d1495b", label="RMS ngoài mẫu (toàn khung)")
    for bars in (b1, b2):
        for bar in bars:
            h = bar.get_height()
            ax2.text(bar.get_x() + bar.get_width() / 2, h + 0.02, f"{h:.2f}", ha="center", va="bottom", fontsize=7.5)
    ax2.set_ylim(0, 0.96)
    ax2.set_xticks(x_idx, ["Vùng giữa", "Phủ đều"])
    ax2.set_ylabel("RMS tái chiếu (px)")
    ax2.set_title("RMS train thấp ≠ đúng toàn ảnh")
    ax2.legend(frameon=False, loc="upper right", fontsize=7.5)

    ax3.boxplot(
        [results_by_mode["center"]["trial_f_abs_err_px"], results_by_mode["full"]["trial_f_abs_err_px"]],
        tick_labels=["Vùng giữa", "Phủ đều"],
        patch_artist=True,
        boxprops={"facecolor": "#d9e6f5", "color": "#2f6db5"},
        medianprops={"color": "#d1495b", "linewidth": 1.6},
    )
    ax3.set_ylabel("|f_ước_lượng − f_thật| (px)")
    ax3.set_title(f"Sai số tiêu cự f ({n_trials} lượt Monte Carlo)")

    fig.tight_layout()
    fig.savefig(LAB / "results" / "fig_stretch_ST3.png")
    plt.close(fig)

    summary = {k: v for k, v in out.items() if k != "ground_truth"}
    print(json.dumps({
        "center": {k: v for k, v in results_by_mode["center"].items() if not k.startswith("trial_")},
        "full": {k: v for k, v in results_by_mode["full"].items() if not k.startswith("trial_")},
        "ratios": out["ratios_center_over_full"],
    }, indent=2, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
