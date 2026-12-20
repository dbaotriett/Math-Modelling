# Mô hình hóa sự tăng trưởng thể tích khối cầu đa bào V79

Bài thu hoạch học phần **Các mô hình toán ứng dụng 2 (MAT3334)**, Khoa Toán – Cơ – Tin học,
Trường Đại học Khoa học Tự nhiên, ĐHQGHN.

Sinh viên: Đinh Bảo Triết – 23000164 · Giảng viên: TS. Nguyễn Trọng Hiếu

Báo cáo: [docs/report.pdf](docs/report.pdf) · Slide: [docs/slides.pdf](docs/slides.pdf)

## Tóm tắt

Báo cáo so sánh ba mô hình tăng trưởng (Logistic, Gompertz, Montroll) trên 45 phép đo thể tích
của một khối cầu đa bào V79, ước lượng tham số bằng hai cách: bình phương tối thiểu phi tuyến
(NLS) và mạng nơ-ron tích hợp thông tin vật lý (PINN). Mô hình được chọn theo AICc; độ tin cậy
của tham số được đánh giá bằng lan truyền bất định Monte Carlo và phân tích độ nhạy.

## Dữ liệu

`data/v79_spheroid_data.csv` gồm 45 cặp (thời gian, thể tích) lấy từ Rodrigues (2024), có nguồn
gốc từ Marušić và cộng sự (1994). Trước khi khớp, gốc thời gian được dời về phép đo đầu tiên và
thể tích được chia cho giá trị lớn nhất:

$$
t \leftarrow t - 3{,}46, \qquad V \leftarrow \frac{V}{V_{\max}}, \qquad V_{\max} = 8{,}0993\ \text{mm}^3 .
$$

## Mô hình

Cả ba mô hình đều có dạng $\dfrac{dV}{dt} = r(V)\,V$, chỉ khác ở cách tốc độ tăng trưởng riêng
$r(V)$ giảm khi khối cầu lớn dần. $C$ là sức chứa, $k$ là hằng số tốc độ, $\theta$ là tham số hình dạng.

| Mô hình | Phương trình | Nghiệm giải tích | Điểm uốn $V^*$ |
|---|---|---|---|
| Logistic | $\dfrac{dV}{dt} = kV\left(1 - \dfrac{V}{C}\right)$ | $V(t) = \dfrac{C}{1 + (C/V_0 - 1)e^{-kt}}$ | $C/2$ |
| Gompertz | $\dfrac{dV}{dt} = kV\ln\dfrac{C}{V}$ | $V(t) = C\exp\left[\ln\dfrac{V_0}{C}\,e^{-kt}\right]$ | $C/e \approx 0{,}368\,C$ |
| Montroll | $\dfrac{dV}{dt} = kV\left[1 - \left(\dfrac{V}{C}\right)^{\theta}\right]$ | $V(t) = C\left[1 + \left((C/V_0)^{\theta} - 1\right)e^{-\theta k t}\right]^{-1/\theta}$ | $C(1+\theta)^{-1/\theta}$ |

Montroll trùng Logistic khi $\theta = 1$ và tiến về Gompertz khi $\theta \to 0^+$.

## Phương pháp

### Bình phương tối thiểu phi tuyến (NLS)

Khớp nghiệm giải tích với dữ liệu bằng cách cực tiểu tổng bình phương sai lệch, sau đó so sánh
các mô hình bằng AICc ($K$ là số tham số, kể cả phương sai sai số đo):

$$
\hat\beta = \arg\min_{\beta} \sum_{i=1}^{N}\big[V_i - V(t_i;\beta)\big]^2,
\qquad
\mathrm{AICc} = N\ln\frac{\mathrm{RSS}}{N} + 2K + \frac{2K(K+1)}{N-K-1}.
$$

### Mạng nơ-ron tích hợp thông tin vật lý (PINN)

Mạng nhận thời gian $t$ và trả về thể tích dự đoán $\hat V(t)$. Hàm mất mát gồm phần dữ liệu
(sai lệch với $N = 45$ phép đo) và phần vật lý (phần dư của phương trình vi phân tại $N_r$ điểm
collocation, đạo hàm tính bằng vi phân tự động):

$$
L_{\text{data}} = \frac{1}{N}\sum_{i=1}^{N}\big[\hat V(t_i) - V_i\big]^2,
\qquad
L_{\text{phys}} = \frac{1}{N_r}\sum_{j=1}^{N_r}\left[\frac{d\hat V}{dt}(t_j) - f\big(\hat V(t_j)\big)\right]^2,
$$

$$
L_{\text{total}} = L_{\text{data}} + \lambda\,L_{\text{phys}}, \qquad \lambda = 1 .
$$

Trong đó $f$ là vế phải của phương trình mô hình. Các tham số $k$, $C$, $\theta$ được học cùng
trọng số mạng. Điều kiện ban đầu được bảo đảm chính xác bằng biến đổi đầu ra
$\hat V(t) = V_0 \exp\left[\tfrac{t}{T}\,g(t)\right]$, với $g$ là đầu ra của mạng và $T = 55{,}92$ ngày.

| Thành phần | Cấu hình |
|---|---|
| Thư viện | DeepXDE 1.15.0, PyTorch 2.12 |
| Mạng | 3 lớp ẩn × 50 nơ-ron, tanh |
| Điểm tính phần dư | 50 điểm collocation + 45 điểm neo tại các thời điểm đo |
| Tối ưu | Adam, 30 000 vòng, tốc độ học $10^{-3}$ |
| Khởi tạo | $k = 0{,}1$, $C = 1$, $\theta = 0{,}5$ |

## Kết quả chính

Tham số trên thang chuẩn hóa; $C_{\text{raw}} = C\,V_{\max}$ là sức chứa theo mm³.

| Mô hình | Phương pháp | $k$ | $C$ | $\theta$ | $C_{\text{raw}}$ (mm³) | MSE | AICc |
|---|---|---|---|---|---|---|---|
| Logistic | NLS | 0,3001 | 0,8652 | – | 7,01 | 4,32·10⁻³ | −238,4 |
| | PINN | 0,2176 | 0,9053 | – | 7,33 | 6,53·10⁻⁴ | |
| Gompertz | NLS | 0,1071 | 0,9484 | – | 7,68 | 2,24·10⁻³ | −268,0 |
| | PINN | 0,1366 | 0,9356 | – | 7,58 | 5,40·10⁻⁴ | |
| Montroll | NLS | 0,6815 | 0,9171 | 0,2042 | 7,43 | 1,90·10⁻³ | **−273,0** |
| | PINN | 0,6919 | 0,9124 | 0,2647 | 7,39 | 8,11·10⁻⁴ | |

- **Chọn mô hình:** Montroll mô tả dữ liệu tốt nhất theo AICc, Gompertz thứ hai, Logistic không
  phù hợp. Khối cầu tăng nhanh nhất vào khoảng ngày thứ 17.
- **Montroll:** $k$ và $\theta$ tương quan gần như tuyệt đối (−0,998), nên dữ liệu chỉ xác định
  được tích $k\theta \approx 0{,}139$.
- **PINN và NLS:** PINN khớp 45 phép đo sát hơn NLS nhưng khớp cả sai số đo; hằng số tốc độ lệch
  khoảng 28% so với NLS. Sai số khớp nhỏ hơn không có nghĩa là tham số đáng tin hơn.

## Cấu trúc

```
Math-Modelling/
├── docs/
│   ├── report.pdf                      # báo cáo
│   └── slides.pdf                      # slide
├── code/
│   ├── fit_nls_pinn.py                 # NLS và PINN
│   ├── montroll_ktheta_uncertainty.py  # bất định Montroll theo k.theta
│   ├── uncertainty_propagation.py      # lan truyền bất định Monte Carlo
│   ├── pinn_final_loss.py              # hàm mất mát cuối của PINN
│   ├── compare_pal.py                  # đối chiếu với Pal và cộng sự
│   ├── plot_figures.py                 # hình dữ liệu, NLS, PINN, hàm mất mát
│   ├── plot_qualitative.py             # hình phân tích định tính
│   ├── plot_sensitivity.py             # hình độ nhạy
│   ├── plot_uncertainty_band.py        # hình dải bất định
│   ├── plot_parameter_scatter.py       # hình phân tán tham số
│   └── plot_slide_figures.py           # hình của slide
├── data/
│   └── v79_spheroid_data.csv           # 45 phép đo thể tích
├── results/
│   ├── fit/                            # ước lượng tham số
│   ├── uncertainty/                    # độ bất định và độ nhạy
│   └── pal_comparison/                 # đối chiếu với Pal và cộng sự
├── requirements.txt
└── README.md
```

### Các file kết quả

Giá trị trên thang chuẩn hóa; cột có hậu tố `_goc`/`_raw` là giá trị gốc (mm³). Khoảng tin cậy là
khoảng 95%.

| File | Nội dung |
|---|---|
| `fit/bang1_tham_so.csv` | Tham số NLS kèm sai số chuẩn, sức chứa gốc, RSS, AICc, chênh lệch AICc (Bảng 4.1) |
| `fit/results.csv` | So sánh NLS và PINN: tham số, MSE toàn bộ, MSE muộn, RMSE, MAE, $R^2$, độ lệch so với nghiệm ODE, AICc |
| `fit/pinn_loss_cuoi.csv` | Giá trị cuối của $L_{\text{data}}$, $L_{\text{phys}}$ và tham số của ba PINN |
| `fit/loss_gompertz.csv` | Lịch sử $L_{\text{phys}}$, $L_{\text{data}}$ theo số bước huấn luyện của PINN Gompertz |
| `fit/curves.csv` | Đường cong NLS và PINN của ba mô hình trên lưới 400 điểm thời gian |
| `fit/mu_thuc_nghiem.csv` | Tốc độ tăng trưởng riêng thực nghiệm tại từng thời điểm đo |
| `fit/bang_dai_luong_sinh_hoc.csv` | Đại lượng sinh học từ Gompertz: $r_0$, thời gian nhân đôi, $1/k$, điểm uốn, $t_{90}$, sức chứa gốc (Bảng 5.1) |
| `uncertainty/lan_truyen_bat_dinh.csv` | Lan truyền bất định Monte Carlo (10 000 mẫu) cho Gompertz và Montroll |
| `uncertainty/montroll_ktheta.csv` | Khoảng tin cậy của Montroll theo hai cách tham số hóa $(k, C, \theta)$ và $(k\theta, C, \theta)$ |
| `uncertainty/dai_bat_dinh_nls.csv` | Dải bất định của đường cong NLS: độ rộng và tỉ lệ điểm đo nằm trong dải |
| `uncertainty/do_nhay_3_mo_hinh.csv` | Độ nhạy tương đối $S_q(t) = \dfrac{q}{V}\dfrac{\partial V}{\partial q}$: giá trị lớn nhất, thời điểm đạt, giá trị cuối |
| `pal_comparison/ket_qua.txt` | MSE toàn bộ và MSE muộn của ba mô hình và của Gompertz kiểu Pal ($C = 1$) |

`bang1_tham_so.csv` và `bang_dai_luong_sinh_hoc.csv` là bảng tổng hợp, không có script tương ứng
trong `code/`.

## Chạy lại

Chạy từ thư mục gốc của repo (PowerShell):

```powershell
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

## Tài liệu tham khảo chính

1. M. Marušić, Ž. Bajzer, J. P. Freyer, S. Vuk-Pavlović (1994). Analysis of growth of multicellular
   tumour spheroids by mathematical models. *Cell Proliferation*, 27(2), 73–94.
2. J. A. Rodrigues (2024). Using Physics-Informed Neural Networks (PINNs) for tumor cell growth
   modeling. *Mathematics*, 12(8), 1195.
3. B. Pal và cộng sự (2026). Mathematical modeling of Gompertz cancer cell dynamics using real
   data-driven physics informed neural networks. *Mathematics in Medical and Life Sciences*, 3(1).
4. M. Raissi, P. Perdikaris, G. E. Karniadakis (2019). Physics-informed neural networks.
   *Journal of Computational Physics*, 378, 686–707.
5. L. Lu, X. Meng, Z. Mao, G. E. Karniadakis (2021). DeepXDE: A deep learning library for solving
   differential equations. *SIAM Review*, 63(1), 208–228.
