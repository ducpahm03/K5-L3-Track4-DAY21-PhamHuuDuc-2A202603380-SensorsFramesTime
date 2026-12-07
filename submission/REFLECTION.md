# Tự đánh giá (Reflection)

## Dùng AI

| Công cụ | Dùng cho việc gì | Chỗ AI gợi ý sai và cách bạn phát hiện |
|---|---|---|
| Trợ lý AI (Antigravity / Gemini) | Gợi ý cấu trúc các hàm numpy trong `starter/` (CP1–CP5), kiểm tra dấu của chuỗi biến đổi toạ độ $\{L\} \to \{B\} \to \{W\} \to \{B\} \to \{C\}$, viết khung mô phỏng cho hai bài làm thêm ST2, ST3 và rà soát đối chiếu số liệu giữa báo cáo với `results/*.json`. | Ở bài làm thêm ST2, phương án đầu tiên dùng PCA trên toàn bộ điểm tường của mỗi vòng quét để suy ra góc quay tường đã cho $\tau = 129,00\text{ ms}$, lệch tới `+15,75 ms` so với kết quả CP5 (`113,25 ms`). Khi đối chiếu lại hình học tường trong `data/generate.py` ($x \in [-10; 50]\text{ m}$ bất đối xứng so với vị trí robot ở $x \approx 11,8\text{ m}$ lúc S3) và độ méo vòng quét (skew) theo `t_rel`, tôi phát hiện hai đầu tường xa chi phối trục PCA và kéo lệch thời điểm hiệu dụng của pháp tuyến; sửa sang khớp đường thẳng cục bộ đối xứng trong vùng `±35°` quanh điểm tường gần nhất đã kéo $\tau$ về `112,50 ms` (chỉ lệch `-0,75 ms`). |

**Một kết quả đã tự kiểm chứng và cách kiểm tra:**
Tôi tự kiểm chứng độ tin cậy của `refine_extrinsics`, `estimate_tau`, `world_shift` và `deskew_scan` không chỉ trên bộ test công khai mà còn bằng hai phép kiểm tra độc lập:
1. **Kiểm tra nhất quán vật lý nội tại trên log MSHV `2A202603380`:** đối chiếu chéo $\tau$ tìm từ tối ưu chiếu pixel (`estimate_tau` = `113,25 ms`) với ba ước lượng độc lập không dùng cùng công thức: (a) từ độ dịch thế giới `world_shift` tại $\tau = 0$ cho $\tau_{S1} = 114,07\text{ ms}$ và $\tau_{S2} = 116,44\text{ ms}$; (b) từ tỷ số vận tốc $dx_{S1}/dx_{S2} = 1,958 \approx v_{S1}/v_{S2} = 2,00$; và (c) từ cross-correlation tốc độ quay tường không dùng camera ở ST2 cho `112,50 ms`. Cả bốn nguồn đều hội tụ quanh `113 ms`, đồng thời `deskew_scan` với $\tau = 113,25\text{ ms}$ kéo RMS tường từ `14,05 cm` xuống `1,68 cm`.
2. **Kiểm tra trên 20 seed ngẫu nhiên độc lập** sinh tạm bằng `data/generate.py` (nằm ngoài `tests/fixtures/`): sai số lớn nhất trên cả 20 log là $|\Delta\theta|_{\max} = 0,0072^\circ$ (ngưỡng `0,1°`), $|\Delta d|_{\max} = 0,125\text{ cm}$ (ngưỡng `1,0 cm`), $|\Delta\tau|_{\max} = 0,344\text{ ms}$ (ngưỡng `10 ms`), và RMS tường sau deskew tối đa `1,673 cm` (ngưỡng `3,0 cm`), khớp sát bảng tham chiếu trong `BENCHMARK.md`.

## Việc tốn nhiều thời gian nhất

Phần tốn nhiều thời gian và dễ nhầm dấu nhất là **CP4 & CP5**:
- Hiểu vì sao `classify_offset` cho $d = 3,84\text{ cm}$ còn `refine_extrinsics` cho $d = 2,80\text{ cm}$ (chênh ~`1,04 cm` do công thức tuyến tính $du = a + b/Z$ bỏ qua cánh tay đòn `0,3 m` theo trục $x_B$ giữa LiDAR và camera cũng như thành phần ghép đôi theo $y_L$ khi xoay góc $\theta = 1,21^\circ$).
- Giải thích định lượng sự ghép đôi giữa sai số calib tĩnh và độ lệch thời gian (`tau_initial_calib_ms = 95,25 ms` lệch `-18,00 ms` so với `113,25 ms` khi quên sửa extrinsics trước) cũng như kiểm tra chặt dấu của phép chuyển ngược $R_z(\text{yaw})^\top (p_W - t)$ và dấu của `dx = x_S1 - x_S0` trong `world_shift`.

## Một điều bạn sẽ kiểm tra ngay khi làm với robot thật

Ngay khi nhận một robot thật có LiDAR + camera + odometry, điều đầu tiên tôi sẽ kiểm tra là **mốc thời gian thực (timestamp provenance) và đồng bộ đồng hồ phần cứng (PTP/PPS)** của tất cả các cảm biến trước khi đụng vào bất kỳ ma trận calib nào: đo trực tiếp độ trễ truyền `t_recv - t_meas` của driver camera/LiDAR, kiểm tra xem LiDAR có xuất `t_rel` cho từng tia và gắn `scan_stamp` ở đầu hay cuối vòng quét không, rồi cho robot đứng yên trước các mốc gần–xa để kiểm tra extrinsics tĩnh (`RMS < 1 px`) trước khi chạy thử một đoạn quay có tăng/giảm tốc để kiểm tra $\tau$ và deskew. Nếu bỏ qua bước kiểm tra thứ tự này, lỗi thời gian và lỗi hình học sẽ che lấp lẫn nhau (như chênh lệch `−18 ms` đã thấy ở CP5).
