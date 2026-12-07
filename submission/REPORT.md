# Báo cáo Lab Day 21: Cảm biến, hệ toạ độ và thời gian

## 1. Dự đoán

Điền mục này **trước** khi viết mã, và không sửa lại sau đó. Bạn sẽ đối chiếu dự đoán với kết quả ở mục 6.

| # | Câu hỏi | Dự đoán và lý do |
|---|---|---|
| 1 | Robot đứng yên mà điểm LiDAR vẫn lệch khỏi cọc trong ảnh. Nguyên nhân là gì? | Sai số hiệu chuẩn ngoại tham số (extrinsics `T_B_L` / `T_B_C`), cụ thể là cảm biến LiDAR bị lắp lệch góc xoay yaw θ và/hoặc dịch ngang d so với thông số danh định trong `calib.json`. Khi robot đứng yên (v = 0, ω = 0), sai lệch thời gian không tạo dịch chuyển hình học nên sai số còn lại hoàn toàn thuộc về hình học lắp đặt. |
| 2 | Khi robot chạy, điểm LiDAR lệch thêm theo hướng chạy. Nguyên nhân là gì? | Sai lệch đồng bộ thời gian giữa đồng hồ/timestamp của LiDAR (`scan_stamp`) và thời điểm đo thật (`t_meas` của camera và pose odometry), tức độ trễ gắn nhãn thời gian τ cộng thêm việc chưa bù chuyển động robot (ego-motion) giữa thời điểm quét LiDAR và thời điểm chụp ảnh. |
| 3 | Loại lệch nào thay đổi theo khoảng cách tới vật, và thay đổi thế nào? | Lệch tịnh tiến ngang d gây độ lệch pixel Δu ≈ f·d / Z nên giảm tỷ lệ nghịch theo khoảng cách Z (vật càng gần lệch càng nhiều, vật xa lệch ít). Ngược lại, lệch góc xoay θ gây Δu ≈ f·tan(θ) gần như không phụ thuộc vào khoảng cách Z. |
| 4 | Loại lệch nào thay đổi theo vận tốc, và thay đổi thế nào? | Lệch do sai lệch thời gian τ thay đổi tuyến tính theo vận tốc chuyển động: chạy thẳng gây độ dịch không gian Δx ≈ v·τ (tốc độ giảm một nửa thì độ dịch giảm một nửa), quay tại chỗ gây góc lệch Δyaw ≈ ω·τ, còn khi đứng yên (v = 0, ω = 0) thì lệch do thời gian bằng 0. |
| 5 | Đoạn nào (S0 đứng yên, S1 chạy 1,5 m/s, S2 chạy 0,75 m/s, S3 quay 90°/s) đo độ lệch thời gian rõ nhất? | Dự đoán ban đầu là S1 (chạy thẳng nhanh nhất 1,5 m/s), vì tốc độ tịnh tiến lớn nhất sẽ tạo ra độ dịch chuyển vị trí cọc rõ nhất theo hướng chạy, lớn gấp đôi S2 (0,75 m/s), trong khi S0 đứng yên hoàn toàn không đo được τ. |
| 6 | Khi mất GNSS 30 s, nguồn nào đáng tin nhất: IMU, encoder hay giữ nguyên mẫu GNSS cuối? | Encoder đáng tin nhất vì sai số tỷ lệ tuyến tính theo quãng đường (do sai số hệ số bán kính bánh xe/trượt nhỏ). IMU tích phân hai lần gia tốc có bias nên sai số vị trí bùng nổ theo ½·b_a·t², còn giữ nguyên mẫu GNSS cuối sẽ sai đúng bằng toàn bộ quãng đường robot đi được trong 30 s. |

## 2. Cảm biến (CP1)

Lấy số từ `results/cp1_sensors.json`:

| Luồng | Tần số đo được (Hz) | Khoảng mất mẫu (thời điểm, độ dài) | Độ cũ p95 của mẫu khi có ảnh (ms) |
|---|---|---|---|
| camera | _(điền)_ | _(điền)_ | — |
| LiDAR | _(điền)_ | _(điền)_ | _(điền)_ |
| odom | _(điền)_ | _(điền)_ | _(điền)_ |
| GNSS | _(điền)_ | _(điền)_ | _(điền)_ |

Sai số vị trí sau 30 s mất GNSS (m): IMU _(điền)_, encoder _(điền)_, giữ mẫu GNSS cuối _(điền)_.

Vì sao sai số vị trí của IMU tăng theo t²: _(điền)_

## 3. Bảng chẩn đoán (CP4, CP5)

| Triệu chứng | Nguyên nhân | Phép thử để phân biệt | Số đo trên log của bạn | Cách sửa | Sửa ở đâu |
|---|---|---|---|---|---|
| Đứng yên: lệch _(điền)_ px | _(điền)_ | _(điền)_ | θ = _(điền)_°, d = _(điền)_ cm; RMS tái chiếu trước/sau khi sửa: _(điền)_ px | _(điền)_ | _(điền)_ |
| Khi chạy: lệch _(điền)_ m | _(điền)_ | _(điền)_ | τ = _(điền)_ ms; độ dịch ở S1/S2 = _(điền)_ | _(điền)_ | _(điền)_ |

Hình dẫn chứng: `results/fig_cp4_du_vs_Z.png`, `results/fig_cp5_cost.png`.

## 4. Đo được và không đo được

1. Vì sao từ dữ liệu này chỉ xác định được ᶜT_L, mà không tách được lỗi của ᴮT_L với lỗi của ᴮT_C? _(điền)_
2. Vì sao đường cost theo τ phẳng ở S0, đáy thoải ở S2 và đáy nhọn ở S3? Dẫn đường `curves.S0`–`curves.S3` trong `results/cp5_time.json` và hình cost. _(điền)_
3. Nếu chỉ có log đứng yên thì tìm được gì, không tìm được gì? Muốn hiệu chuẩn lại sau va chạm thì log cần có những đoạn chuyển động nào? _(điền)_
4. Trong `results/cp5_time.json`, τ theo calib ban đầu (`tau_initial_calib_ms`) là _(điền)_ ms. Chênh lệch ban đầu trừ đã sửa (`tau_delta_initial_minus_corrected_ms`) là _(điền)_ ms. Giải thích kết quả: _(điền)_

## 5. Bốn lỗi cài sẵn

| Lỗi | Triệu chứng (thông báo của test trước khi sửa) | Nguyên nhân | Cách sửa |
|---|---|---|---|
| B1 `camera.normalize` | _(điền)_ | _(điền)_ | _(điền)_ |
| B2 `frames.chain` | _(điền)_ | _(điền)_ | _(điền)_ |
| B3 `frames.R_B_from_C` | _(điền)_ | _(điền)_ | _(điền)_ |
| B4 `timing.camera_time` | _(điền)_ | _(điền)_ | _(điền)_ |

## 6. Đối chiếu dự đoán

Với từng dự đoán ở mục 1: đúng hay sai, và vì sao (dẫn số đo). _(điền)_

## 7. Deskew

RMS khoảng cách từ điểm tường tới đường thẳng, trước/sau deskew: _(điền)_ / _(điền)_ m (`results/cp5_deskew.json`).

Deskew sửa được gì, không sửa được gì: _(điền)_

## 8. Giới hạn

Log mô phỏng này khác robot thật ở những điểm nào, và các khác biệt đó ảnh hưởng thế nào tới kết luận của bạn? _(điền)_
