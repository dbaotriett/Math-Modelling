# Mô hình hóa sự tăng trưởng thể tích khối cầu đa bào V79

Bài thu hoạch học phần Các mô hình toán ứng dụng 2 (MAT3334), Khoa Toán – Cơ – Tin học,
Trường Đại học Khoa học Tự nhiên, ĐHQGHN.

Sinh viên: Đinh Bảo Triết – 23000164. Giảng viên: TS. Nguyễn Trọng Hiếu.

Báo cáo: [`docs/report.pdf`](docs/report.pdf). Slide: [`docs/slides.pdf`](docs/slides.pdf).

## Cấu trúc

```
Math-Modelling/
├── docs/
│   ├── report.pdf                    # báo cáo
│   └── slides.pdf                    # slide
├── code/
│   ├── fit_nls_pinn.py               # NLS và PINN
│   ├── montroll_ktheta_uncertainty.py  # bất định Montroll theo k.theta
│   ├── uncertainty_propagation.py    # lan truyền bất định Monte Carlo
│   ├── pinn_final_loss.py            # hàm mất mát cuối của PINN
│   ├── compare_pal.py                # đối chiếu với Pal và cộng sự
│   ├── plot_figures.py               # hình dữ liệu, NLS, PINN, hàm mất mát
│   ├── plot_qualitative.py           # hình phân tích định tính
│   ├── plot_sensitivity.py           # hình độ nhạy
│   ├── plot_uncertainty_band.py      # hình dải bất định
│   ├── plot_parameter_scatter.py     # hình phân tán tham số
│   └── plot_slide_figures.py         # hình của slide
├── data/
│   └── v79_spheroid_data.csv         # 45 phép đo thể tích
├── results/                          # xem mô tả từng file ở mục Kết quả
│   ├── fit/
│   ├── uncertainty/
│   └── pal_comparison/
├── requirements.txt
└── README.md
```

## Kết quả

Như trong báo cáo, thời gian (ngày) được dời gốc về phép đo đầu tiên ($t - 3{,}46$) và thể tích
được chia cho giá trị lớn nhất $V_{\max} = 8{,}0993$ mm³; cột có hậu tố `_goc`/`_raw` là giá trị
trên thang gốc (mm³). Khoảng tin cậy là khoảng 95%.

**`results/fit/`** – ước lượng tham số

| File | Nội dung |
|---|---|
| `bang1_tham_so.csv` | Tham số NLS của ba mô hình: $k$, $C$, $\theta$ kèm sai số chuẩn, sức chứa gốc, RSS, AICc, chênh lệch AICc (Bảng 4.1 của báo cáo) |
| `results.csv` | So sánh NLS và PINN ($\lambda = 1$): tham số, MSE toàn bộ, MSE muộn, RMSE, MAE, $R^2$, độ lệch so với nghiệm ODE, AICc |
| `pinn_loss_cuoi.csv` | Giá trị cuối của $L_{\text{data}}$, $L_{\text{phys}}$ và tham số của ba PINN |
| `loss_gompertz.csv` | Lịch sử $L_{\text{phys}}$, $L_{\text{data}}$ theo số bước huấn luyện của PINN Gompertz |
| `curves.csv` | Đường cong NLS và PINN của ba mô hình trên lưới 400 điểm thời gian |
| `mu_thuc_nghiem.csv` | Tốc độ tăng trưởng riêng thực nghiệm $\mu$ tại từng thời điểm đo |
| `bang_dai_luong_sinh_hoc.csv` | Đại lượng sinh học từ Gompertz kèm khoảng tin cậy: $r_0$, thời gian nhân đôi, $1/k$, thời điểm và thể tích tại điểm uốn, $t_{90}$, sức chứa gốc (Bảng 5.1) |

**`results/uncertainty/`** – độ bất định và độ nhạy

| File | Nội dung |
|---|---|
| `lan_truyen_bat_dinh.csv` | Lan truyền bất định Monte Carlo (10 000 mẫu) cho Gompertz và Montroll: $r_0$, thời điểm uốn, $t_{90}$, sức chứa gốc |
| `montroll_ktheta.csv` | Khoảng tin cậy của Montroll theo hai cách tham số hóa $(k, C, \theta)$ và $(k\theta, C, \theta)$ |
| `dai_bat_dinh_nls.csv` | Dải bất định của đường cong NLS: độ rộng trung bình, lớn nhất, cuối, tỉ lệ điểm đo nằm trong dải |
| `do_nhay_3_mo_hinh.csv` | Độ nhạy tương đối theo từng tham số: giá trị lớn nhất, thời điểm đạt, giá trị cuối |

**`results/pal_comparison/`**

| File | Nội dung |
|---|---|
| `ket_qua.txt` | Đối chiếu với Pal và cộng sự: tham số, MSE toàn bộ và MSE muộn của ba mô hình và của Gompertz kiểu Pal ($C = 1$) |

`bang1_tham_so.csv` và `bang_dai_luong_sinh_hoc.csv` là bảng tổng hợp, không có script tương ứng trong `code/`.

## Chạy lại code

Chạy từ thư mục gốc (thư mục chứa file này), PowerShell:

```
pip install -r requirements.txt
New-Item -ItemType Directory -Force docs/figures/report, docs/figures/slides
python code/fit_nls_pinn.py 1            # NLS và PINN (lambda = 1)
python code/montroll_ktheta_uncertainty.py
python code/uncertainty_propagation.py
python code/compare_pal.py > results/pal_comparison/ket_qua.txt
$env:KYHIEU = "V"; python code/plot_figures.py
python code/plot_qualitative.py
python code/plot_sensitivity.py
python code/plot_uncertainty_band.py
python code/plot_parameter_scatter.py
python code/plot_slide_figures.py
```
