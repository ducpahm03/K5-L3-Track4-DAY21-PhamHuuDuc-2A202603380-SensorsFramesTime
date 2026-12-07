# Báo cáo Stretch (ST2 & ST3) — Day 21 Track 4

MSHV: `2A202603380` · Dữ liệu: `data/my_log/` (ST2) và mô phỏng Monte Carlo độc lập (ST3).

---

## ST2 · Ước lượng τ bằng cross-correlation tốc độ quay (không dùng camera)

- **Mã nguồn:** `stretch/xcorr_offset.py`
- **Số đo:** `results/stretch_ST2.json`
- **Hình dẫn chứng:** `results/fig_stretch_ST2.png`

### Phương pháp

Để ước lượng độ lệch thời gian $\tau$ của LiDAR **mà không dùng camera và không cần biết extrinsics tĩnh $(\theta, d)$**, tôi trích xuất chuỗi tốc độ quay (yaw rate) $\omega_{\text{LiDAR}}(t)$ trực tiếp từ LiDAR theo hai cách độc lập rồi đối chiếu bằng cross-correlation chuẩn hoá (cosine & Pearson) và RMSE với tốc độ quay trung bình của odometry trên đúng cùng các khoảng thời gian $[t_1 - \tau,\, t_2 - \tau]$:

1. **Pháp tuyến tường cục bộ đối xứng (`wall_local_xcorr`):** Trong mỗi vòng quét, chọn các điểm tường (`label == 0`) nằm trong cửa sổ đối xứng $\pm 35^\circ$ quanh điểm tường gần gốc LiDAR nhất để khớp đường thẳng bằng PCA. Chọn cửa sổ đối xứng giúp triệt tiêu độ bất đối xứng của đoạn tường hữu hạn ($x \in [-10; 50]\text{ m}$) và giảm méo do skew vòng quét. Thời điểm hiệu dụng là $t_{\text{eff}}[s] = \text{scan\_stamp}[s] + \overline{t}_{\text{rel}}$ của các điểm trong cửa sổ đó; do tường đứng yên nên $\omega_{\text{LiDAR}} = -\Delta\phi / \Delta t_{\text{eff}}$.
2. **Xoay cứng 2D Kabsch trên cụm cọc (`poles_kabsch_xcorr`):** Với hai vòng quét liên tiếp có từ 2 cọc chung trở lên (`lib.poles.scan_centers`), trừ tâm khối của hai cụm cọc để khử hoàn toàn thành phần tịnh tiến rồi tính góc xoay $\Delta\text{yaw}$ giữa hai cấu hình cọc bằng phép xoay cứng 2D (Kabsch).

Vì chỉ dùng **đạo hàm/sai phân góc** $\Delta\text{yaw}/\Delta t$, mọi góc lệch lắp đặt không đổi $\theta$ giữa LiDAR và đế robot đều tự triệt tiêu hoàn toàn.

### Kết quả so với `estimate_tau` (CP5)

| Phương pháp | Số khoảng đo | $\tau$ ước lượng (ms) | Chênh lệch so với CP5 (`113,25 ms`) | Tương quan cosine đỉnh | RMSE $\omega$ cực tiểu (rad/s) |
|---|---|---|---|---|---|
| CP5 `estimate_tau` (dùng camera + calib đã sửa) | S1–S3 | **113,25** | 0,00 ms (mốc so sánh) | — | — |
| ST2 · Pháp tuyến tường cục bộ (không camera) | 206 | **112,50** | **−0,75 ms** | `0,99932` | `0,0240` |
| ST2 · Cụm cọc Kabsch 2D (không camera) | 206 | **118,00** | **+4,75 ms** | `0,99943` | `0,0221` |
| *Kiểm chứng loại trừ:* chỉ S0–S2 (không quay) | 160 | `250,00` (chạm biên) | `+136,75 ms` (hỏng) | `0,22825` | biên độ `0,0027` |
| *Kiểm chứng loại trừ:* chỉ đỉnh phẳng S3 ($\omega$ hằng) | 28 | `245,00` (hỏng) | `+131,75 ms` (hỏng) | `0,99945` (phẳng, biên độ `8,0e-5`) | biên độ `0,0037` |

*(Ghi chú kỹ thuật: ban đầu thử PCA trên **toàn bộ** điểm tường cho $\tau = 129,00\text{ ms}$, lệch `+15,75 ms` do hai đầu tường xa bất đối xứng kéo lệch trục PCA dưới tác động skew; chuyển sang cửa sổ cục bộ đối xứng $\pm 35^\circ$ đã đưa sai lệch xuống chỉ `-0,75 ms`.)*

### Vì sao cách này chỉ dùng được khi robot quay (và cụ thể là có thay đổi tốc độ quay)?

- **Khi không quay (S0–S2):** Cả $\omega_{\text{odom}}(t)$ lẫn $\omega_{\text{LiDAR}}(t)$ đều bằng $0$ cộng nhiễu trắng nhỏ, nên tích vô hướng/tương quan chỉ là tương quan giữa hai chuỗi nhiễu (đỉnh giả `0,228` tại biên `250 ms`, đồ thị xám dưới phải của `results/fig_stretch_ST2.png` phẳng hoàn toàn). Do đó không thể đo $\tau$ nếu robot chỉ đứng yên hoặc chạy thẳng.
- **Ngay cả khi quay đều với tốc độ góc hằng ($\omega = 90^\circ/\text{s}$ trên đỉnh phẳng S3):** Hai hàm hằng trượt qua nhau theo $\tau$ đều cho tương quan gần bằng `1,000` (đường đỏ đứt nét phẳng lỳ ở biểu đồ dưới trái `results/fig_stretch_ST2.png`, biên độ tương quan trên cả 300 ms chỉ là `8,05e-5`), nên không định vị được cực đại.
- **Điều kiện thực sự để đo được $\tau$ bằng cross-correlation tốc độ quay:** Cần tín hiệu có **gia tốc góc $\dot{\omega}(t) \neq 0$** — cụ thể là cạnh tăng tốc (`17,0–17,3 s`) và cạnh giảm tốc (`20,7–21,0 s`) bao quanh đoạn S3 (thể hiện rõ ở biểu đồ trên cùng của `results/fig_stretch_ST2.png`: đường LiDAR chưa bù màu đỏ trễ hơn odometry đúng `112,5 ms` trên cả hai sườn dốc, và khớp khít sau khi dịch sang trái `112,5 ms`). Điều này cho phép ước lượng $\tau$ cực nhanh, độc lập với camera và không bị lỗi calib tĩnh $\theta$ làm nhiễu như CP5.

---

## ST3 · RMS tái chiếu thấp chưa chắc calibration đúng (độ phủ bàn cờ)

- **Mã nguồn:** `stretch/calib_coverage.py`
- **Số đo:** `results/stretch_ST3.json`
- **Hình dẫn chứng:** `results/fig_stretch_ST3.png`

### Thiết lập mô phỏng

Mô phỏng hiệu chuẩn camera `1280 × 720` với tham số thật $f = 800,0\text{ px}$, $(c_x, c_y) = (640,0;\, 360,0)\text{ px}$ và méo xuyên tâm $k_1 = -0,15$ (dùng mô hình `distort` của lab) bằng bàn cờ phẳng `8 × 6` góc trong (ô `5 cm`), nhiễu định vị góc ảnh $\sigma = 0,5\text{ px}$. Thực hiện `15` lượt Monte Carlo độc lập, mỗi lượt chụp `15` góc nghiêng khác nhau và giải bài toán tối ưu phi tuyến Levenberg–Marquardt (Bundle Adjustment đồng thời cho $(f, c_x, c_y, k_1)$ và 15 pose 6-DoF) theo hai kịch bản:

1. **Vùng giữa (`center_only`):** toàn bộ góc bàn cờ chỉ nằm trong phần trung tâm ảnh (phủ `26,0%` chiều rộng × `31,8%` chiều cao khung hình).
2. **Phủ đều toàn ảnh (`full_coverage`):** bàn cờ được di chuyển phủ khắp trung tâm, bốn cạnh và bốn góc ảnh (phủ `81,6%` chiều rộng × `90,6%` chiều cao khung hình).

Để đo khả năng tổng quát hoá ngoài vùng chụp, các nội tham số ước lượng được đánh giá trên một tập **12 góc chụp kiểm định phủ toàn khung hình (không nhiễu)** bằng cách tối ưu lại riêng pose 6-DoF (PnP) và đo RMS tái chiếu ngoài mẫu.

### Kết quả (trung bình / trung vị trên 15 lượt Monte Carlo)

| Chỉ số | Chỉ vùng giữa (`center_only`) | Phủ đều toàn ảnh (`full_coverage`) | Tỷ số (`giữa / phủ đều`) |
|---|---|---|---|
| Độ phủ khung hình (rộng × cao) | `26,0% × 31,8%` | `81,6% × 90,6%` | — |
| **RMS tái chiếu trên tập train (px)** | **`0,677 ± 0,015`** | **`0,679 ± 0,016`** | **`0,998×`** (gần như bằng nhau, thậm chí vùng giữa *thấp hơn nhẹ*) |
| **RMS ngoài mẫu trên toàn khung (PnP, px)** | **`0,292`** (max `0,596`) | **`0,033`** (max `0,060`) | **`8,78×`** |
| **Sai số tiêu cự $|\hat{f} - f|$ trung bình (px / %)** | **`13,51 px` (`1,69%`)** | **`3,36 px` (`0,42%`)** | **`4,02×`** |
| Sai số tiêu cự $|\hat{f} - f|$ trung vị / lớn nhất (px) | `10,94` / **`33,55 px`** | `2,42` / `7,12 px` | `4,52×` / `4,71×` |
| Sai số hệ số méo xuyên tâm $|\hat{k}_1 - k_1|$ trung bình | **`0,0211`** | **`0,0016`** | **`13,28×`** |
| Sai số tâm ảnh $\|( \hat{c}_x, \hat{c}_y ) - (c_x, c_y)\|$ (px) | **`10,96 px`** | **`4,33 px`** | `2,53×` |
| Độ bất định Cramér–Rao lý thuyết $\sigma_f$ / $\sigma_{k_1}$ (trung vị) | `12,24 px` / `0,0361` | `4,65 px` / `0,0018` | `2,63×` / **`20,1×`** |

### Phân tích và kết luận

- **Bẫy "RMS train thấp":** Hai cách chụp đều đạt RMS tái chiếu trên tập ảnh hiệu chuẩn là **`0,68 px`** (đúng bằng sàn nhiễu 2D $\sqrt{2}\sigma \approx 0,707\text{ px}$ trừ đi bậc tự do bị khớp vào nhiễu), thậm chí cách chụp chỉ ở vùng giữa còn có RMS train hơi **thấp hơn** (`0,677` vs `0,679 px`). Nếu chỉ nhìn một con số RMS train dưới `0,7 px`, người làm kỹ thuật sẽ tưởng lầm cả hai bộ calibration đều tốt như nhau.
- **Bản chất hình học:** Khi mọi góc bàn cờ nằm gần tâm ảnh (bán kính chuẩn hoá $r^2 = x^2 + y^2$ nhỏ), hiệu ứng phối cảnh yếu nên **tiêu cự $f$ bị ghép đôi mạnh với độ sâu $t_z$** của bàn cờ, còn **hệ số méo $k_1$ gần như không quan sát được** vì số hạng $k_1 r^2$ rất nhỏ ở tâm ảnh (Cramér–Rao $\sigma_{k_1}$ phình lớn hơn **20 lần**). Kết quả là sai số tiêu cự $f$ vọt lên trung bình `13,51 px` (tối đa `33,55 px`, tức `> 4%`), sai số $k_1$ tăng `13,3×`, và khi dùng bộ tham số đó để chiếu các vật ở gần rìa ảnh (nơi người đi bộ hay xuất hiện trước khi băng qua đường), RMS ngoài mẫu vọt cao gấp **`8,78×`**.
- **Bài học thực tế:** Khi hiệu chuẩn camera, không bao giờ chỉ duyệt dựa trên RMS tái chiếu trên chính ảnh bàn cờ; bắt buộc phải kiểm tra **bản đồ độ phủ góc bàn cờ** phủ kín bốn góc/cạnh ảnh (`results/fig_stretch_ST3.png`), kiểm tra **độ bất định hiệp phương sai (std của $f, c_x, c_y, k_1$)**, và xác thực lại bằng ảnh ngoài mẫu ở vùng rìa khung hình.
