# Mô hình hóa sự tăng trưởng thể tích khối cầu đa bào V79

Báo cáo học phần Các mô hình toán ứng dụng 2 (MAT3334), Khoa Toán – Cơ – Tin học,
Trường Đại học Khoa học Tự nhiên, ĐHQGHN.

Báo cáo: [`bao_cao/bao_cao_v7.pdf`](bao_cao/bao_cao_v7.pdf)

## Nội dung

- Dữ liệu: 45 phép đo thể tích một khối cầu đa bào V79 (`data/v79_spheroid_data.csv`).
- Mô hình: Gompertz, Logistic, Montroll.
- Ước lượng tham số: bình phương tối thiểu phi tuyến (NLS) và mạng nơ-ron tích hợp thông tin
  vật lý (PINN, DeepXDE); chọn mô hình theo AICc.
- Phân tích độ bất định (Monte Carlo) và phân tích độ nhạy.

## Kết quả chính

| Mô hình | $k$ | $C$ (mm³) | AICc |
|---|---|---|---|
| Logistic | 0,3001 | 7,01 | −238,4 |
| Gompertz | 0,1071 | 7,68 | −268,0 |
| Montroll | 0,6815 | 7,43 | −273,0 |

- Montroll mô tả dữ liệu tốt nhất theo AICc, Gompertz thứ hai, Logistic không phù hợp.
- Khối cầu tăng nhanh nhất vào khoảng ngày thứ 17.
- Với Montroll, dữ liệu chỉ xác định được tích $k\theta$.
- PINN khớp dữ liệu huấn luyện sát hơn NLS nhưng khớp cả sai số đo; hằng số tốc độ lệch
  khoảng 28% so với NLS.

## Cấu trúc

| Thư mục | Nội dung |
|---|---|
| `bao_cao/` | Mã LaTeX, tài liệu tham khảo (`tailieu.bib`), hình và bản PDF của báo cáo |
| `code/` | Mã Python sinh kết quả và hình |
| `data/` | Dữ liệu đầu vào |
| `ketqua/` | Kết quả tính toán (CSV) |

## Chạy lại

Cài thư viện và chạy từ thư mục gốc:

```
pip install -r requirements.txt
python code/pinn_v79.py 1            # NLS và PINN (lambda = 1)
python code/montroll_ktheta.py       # khoảng bất định Montroll theo k.theta
python code/lan_truyen_bat_dinh.py   # lan truyền bất định Monte Carlo
python code/ve_hinh.py               # hình dữ liệu, NLS, PINN, hàm mất mát
python code/ve_hinh_v7.py            # hình phân tích định tính
python code/do_nhay_3_mo_hinh.py     # hình độ nhạy
python code/dai_bat_dinh.py          # hình dải bất định
python code/ve_phan_tan_bao_cao.py   # hình phân tán tham số
```

Biên dịch báo cáo bằng XeLaTeX + Biber (trong `bao_cao/`):

```
latexmk -xelatex bao_cao_v7.tex
```
