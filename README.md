# Mô hình tăng trưởng khối cầu u V79

Báo cáo môn Mô hình hóa toán học. Đối tượng: **khối cầu u** (multicellular tumour spheroid)
nuôi cấy từ dòng tế bào V79 — một khối gồm nhiều tế bào, không phải một tế bào đơn lẻ.

## Đồ án làm gì — năm câu

1. Khối cầu u V79 tăng trưởng rồi bão hòa; cần mô tả bằng một phương trình.
2. Ba mô hình ứng viên (Logistic, Gompertz, Montroll) đều nói tốc độ tăng riêng giảm khi
   khối u lớn lên, chỉ khác nhau ở **cách** giảm.
3. Khớp lên 45 phép đo bằng bình phương tối thiểu, chọn bằng AICc.
4. Từ tham số suy ra những đại lượng **không đo được**: sức chứa, điểm uốn.
5. Làm lại bước ước lượng bằng PINN để kiểm tra chéo — và phát hiện cấu hình PINN của bài
   báo gốc cho sai số nhỏ hơn nhưng tham số lệch 28%.

Mục đích **không phải** "tìm mô hình phù hợp" — đó là phương tiện. Mục đích là mô tả định
lượng tăng trưởng, suy ra đại lượng sinh học không đo trực tiếp được, và đánh giá xem các
tham số có ước lượng đáng tin được hay không.

## Dữ liệu

45 phép đo thể tích một khối cầu u V79 trong 55,92 ngày. Thể tích chạy từ 0,0158 đến 8,0993
— biên độ 513 lần. Đơn vị gốc theo Marušić 1996 là µm³ và ngày, nhưng tệp đã bị chia một hệ
số **chưa xác định được**, nên báo cáo không gắn đơn vị tuyệt đối.

## Kết quả chính

### 1. Khớp và chọn mô hình (NLS)

| Mô hình | k (1/ngày) | C_gốc | AICc | ΔAICc |
|---|---|---|---|---|
| Logistic | 0,3001 ± 0,0062 | 7,01 | −238,4 | 34,6 |
| Gompertz | 0,1071 ± 0,0027 | 7,68 | −268,0 | 5,0 |
| **Montroll** | 0,6815 ± 0,2042 | 7,43 | **−273,0** | **0** |

Montroll có AICc nhỏ nhất; AICc của Gompertz lớn hơn 5,0 đơn vị (tỉ số bằng chứng 12,2). AICc của
Logistic lớn hơn 34,6 đơn vị, nên Logistic hầu như không được dữ liệu ủng hộ.

**Nhưng mô hình có AICc nhỏ nhất lại có tham số được xác định kém nhất:** sai số chuẩn của k là 2,5% với Gompertz
và 30% với Montroll, vì k và θ tương quan −0,998. Tổ hợp xác định được là tích
k·θ = 0,139 ± 0,014.

→ Dùng **Montroll để dự báo**, **Gompertz để diễn giải**.

### 2. Đại lượng sinh học (từ Gompertz, KTC 95%)

| Đại lượng | Giá trị |
|---|---|
| Tốc độ tăng riêng ban đầu μ₀ | 0,663 /ngày (0,632–0,693) |
| Thời gian nhân đôi ban đầu † | 1,05 ngày (1,00–1,10) |
| Thời gian đặc trưng 1/k | 9,33 ngày (8,90–9,82) |
| **Thời điểm tăng nhanh nhất** | **ngày 17,0** (16,2–17,9) |
| Kích thước tại điểm uốn | 2,83 (2,73–2,92) ≈ 37% của C |
| Thời gian đạt 90% sức chứa | 38,0 ngày (36,2–40,1) |
| **Sức chứa C_gốc** | **7,68** (7,42–7,94) |

† Đại lượng ngoại suy. Hồi quy trực tiếp 10 điểm đầu cho 1,8 ngày — mô hình đánh giá pha đầu
cao hơn 1,7 lần, vì μ(p) = k·ln(C/p) → ∞ khi p → 0. Khi trình bày, dùng giá trị thực nghiệm
cho pha đầu.

**k không phải tốc độ tăng trưởng.** Tốc độ tăng riêng là μ(p) = k·ln(C/p), giảm dần; k là
tốc độ của sự giảm đó.

### 3. PINN so với NLS — kết quả quan trọng nhất

| Phương pháp | MSE | Độ lệch ODE | k | Lệch k |
|---|---|---|---|---|
| PINN cấu hình gốc (λ=1) | **0,0005** | 0,0993 | 0,1366 | **+27,5%** |
| PINN cải tiến (λ=100, log, L-BFGS) | 0,0021 | **0,0032** | 0,1064 | −0,7% |
| NLS tham chiếu | 0,0022 | 0 | 0,1071 | — |

Hai cột đầu đi **ngược chiều nhau**. Cấu hình gốc có MSE thấp nhất — thấp hơn NLS 4,1 lần —
nhưng độ lệch ODE cao nhất và tham số sai 28%. Nghiệm này khớp cả thành phần nhiễu và vi phạm
phương trình chi phối.

Mức giảm độ lệch ODE sau cải tiến: Gompertz **31 lần**, Logistic **87 lần**, Montroll
**98 lần**.

Sau cải tiến, k của PINN trùng NLS ở Gompertz (−0,7%) và Logistic (−0,0%), **nhưng không trùng
ở Montroll** (0,5017 so với 0,6815, lệch −26,4%). Đây không phải lỗi của PINN mà là hệ quả của
việc k của Montroll vốn không xác định được riêng lẻ.

### 4. Kiểm chứng ngoài mẫu — RMSE trên phần dữ liệu chưa dùng

| T_cắt (ngày) | Khớp/dự báo | Logistic | Gompertz | Montroll |
|---|---|---|---|---|
| 15 | 15/30 | 1,71 | **555** | **412** |
| 20 | 18/27 | 0,306 | 0,942 | 0,377 |
| 25 | 23/22 | 0,234 | 0,241 | 0,124 |
| 30 | 27/18 | 0,181 | 0,122 | 0,059 |
| 35 | 30/15 | 0,148 | 0,085 | **0,050** |
| 40 | 34/11 | 0,103 | 0,088 | 0,062 |

Thang chuẩn hóa, p ∈ [0;1].

**Có ngưỡng rõ rệt tại điểm uốn.** Khớp tới ngày 15 — trước điểm uốn ngày 17 — làm sai số dự báo tăng đột biến: sức chứa bị ngoại suy lên 1,6×10⁸. Khi chưa quan sát được đoạn cong lại thì dữ liệu không
chứa thông tin về sức chứa.

Montroll có sai số dự báo nhỏ nhất ở mọi mốc từ T_cắt = 25 trở đi. Nhưng thứ tự **đầy đủ** Montroll >
Gompertz > Logistic chỉ trùng thứ tự AICc **từ T_cắt = 30 trở đi**; riêng ở T_cắt = 25,
RMSE của Logistic (0,234) thấp hơn của Gompertz (0,241), nên hai tiêu chí chưa khớp hoàn toàn ở
mốc đó.

### Sợi chỉ xuyên suốt

Cả ba kết quả trên là **cùng một vấn đề — khả năng nhận dạng tham số** — nhìn từ ba góc:
tương quan tham số, sự đánh đổi trong hàm mất mát, và sự phụ thuộc vào phạm vi dữ liệu.

## Hạn chế phải nêu khi bảo vệ

1. Chỉ **một đường cong**, không lặp lại — khoảng tin cậy chỉ phản ánh sai số đo, không phản
   ánh biến thiên sinh học.
2. Kết quả PINN dựa trên **một hạt giống ngẫu nhiên**. Đây là hạn chế phương pháp lớn nhất.
3. Dữ liệu số hóa từ hình trong công bố gốc, nên giả định sai số độc lập chỉ là gần đúng.
4. Đơn vị thể tích chưa xác định.
5. Ba mô hình đều là **hiện tượng luận** — khớp hình dạng, không chứng minh cơ chế.

## Thư mục

| Thư mục | Nội dung |
|---|---|
| `bao_cao/` | `bao_cao_v3.tex` (bản nộp), `tailieu.bib`, `figures/` (6 hình h1–h6 + logo) |
| `code/` | 5 script Python |
| `data/` | dữ liệu đầu vào |
| `ketqua/` | kết quả PINN và các bảng CSV |
| `tailieu/` | PDF các bài báo tham khảo |
| `cu/` | bản cũ — xóa được sau khi nộp xong |

## Chạy lại kết quả

Chạy **từ thư mục gốc này**, không chạy từ bên trong `code/`:

```
python code/pinn_v79.py 1          # PINN cấu hình gốc  (lambda = 1)
python code/pinn_v79.py 100 log    # PINN cấu hình cải tiến
python code/ve_hinh.py             # vẽ lại 6 hình h1–h6 của báo cáo (PDF + PNG)
```

## Biên dịch báo cáo

```
xelatex bao_cao_v3  →  biber bao_cao_v3  →  xelatex  →  xelatex
```

Trên Overleaf: Menu → Compiler → **XeLaTeX**. Biber chạy tự động.

## Còn phải làm trước khi nộp

1. Điền `\sinhvien`, `\masv`, `\lophoc`, `\giangvien`, `\mahocphan` ở đầu `bao_cao_v3.tex`
   (hiện để trống; bìa ngoài có khung đôi và logo theo mẫu báo cáo Cơ sở dữ liệu).
2. Viết nội dung mục *Tuyên bố về việc sử dụng công cụ hỗ trợ trí tuệ nhân tạo*.
3. Tra và điền các trường đánh dấu `CAN KIEM TRA` trong `tailieu.bib`.
4. Điền Phụ lục B: phiên bản thư viện, thời gian chạy, cấu hình máy.

## Ghi chú

- `code/make_figures.py` là script vẽ hình cũ (bộ `fig_*`), báo cáo không dùng. Phần vẽ hình cisplatin trong đó thuộc một nhánh đã bỏ và không còn dữ
  liệu; chỉ chạy các hàm cho phần V79.
- Kết quả PINN trong báo cáo dùng **một hạt giống ngẫu nhiên**. Muốn phát biểu về tính vững
  thì chạy `code/nguong_pinn_nls.py` với nhiều hạt giống.
