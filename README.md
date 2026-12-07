# Tăng số điểm Gauss hay chia nhỏ miền tích phân?

**Bài tập lớn giữa kỳ — Tính toán khoa học (HUST)**
Mục 6.4 *Methods Based on Precision*, M. H. Holmes, *Introduction to Scientific Computing and Data Analysis* (Springer, 2016).

| Họ tên | MSSV |
|---|---|
| Lương Quốc Khánh | 20235754 |
| Nguyễn Bình An | 20225591 |
| Đặng Kim Ngân | 20225751 |
| Nguyễn Minh Quân | 20235814 |

Bản báo cáo LaTeX (10 trang, có thêm chứng minh sai số khi hàm có điểm gãy, thảo luận và phụ lục mã nguồn): [`report/report.tex`](report/report.tex) · PDF: [`report/report.pdf`](report/report.pdf)

---

## Câu hỏi và kết luận chính

**Câu hỏi:** với cùng ngân sách 16 lần tính hàm, nên dùng Gauss nhiều điểm trên toàn đoạn hay chia nhỏ miền rồi dùng Gauss ít điểm trên mỗi đoạn?

**Kết luận:** câu trả lời phụ thuộc vào độ trơn của hàm, đúng như Định lý 6.5 dự đoán.

- **Hàm trơn** ($e^{3x}$): Gauss 16 điểm cho sai số $1{,}7\cdot10^{-14}$, còn 8 đoạn × 2 điểm chỉ đạt $2{,}9\cdot10^{-5}$. Tăng số điểm thắng khoảng 9 bậc độ lớn.
- **Hàm có điểm gãy bên trong** ($|x-0{,}37|$): lợi thế của Gauss nhiều điểm biến mất. Mọi phương án đều hội tụ cỡ $N^{-2}$; sai số trung bình chỉ chênh nhau 1,25 lần. Phương án thắng tại riêng $c=0{,}37$ là do may mắn về vị trí (0,37 rất gần mép đoạn 0,375).
- **Biết vị trí điểm gãy:** đặt điểm chia tại 0,37 rồi dùng trung điểm mỗi bên, chỉ **2 lần tính hàm** đã cho sai số 0.
- **Mở rộng:** với $\sqrt{x}$ (kỳ dị tại mút) Gauss nhiều điểm vẫn thắng; với hàm Runge thì chia nhỏ thắng khi $N$ nhỏ, Gauss thắng khi $N \gtrsim 30$.

---

## 1. Dẫn nhập: lưu lượng trong ống tròn

Với dòng Poiseuille, vận tốc theo bán kính là $v(r) = v_{\max}(1 - r^2/R^2)$. Lưu lượng là

$$
Q = \int_0^R 2\pi r\, v_{\max}\left(1 - \frac{r^2}{R^2}\right) dr = \frac{\pi v_{\max} R^2}{2}.
$$

Hàm dưới dấu tích phân là đa thức bậc 3 theo $r$, nên Gauss 2 điểm (precision 3) cho kết quả đúng. Với $R = 0{,}05$ m, $v_{\max} = 2$ m/s ($Q = 7{,}854\cdot10^{-3}$ m³/s):

| Phương pháp | Số lần tính hàm | Sai số tương đối |
|---|---|---|
| Trung điểm | 1 | 50% |
| Hình thang | 2 | 100% (cả hai mút đều bằng 0) |
| Gauss 2 điểm | 2 | $4\cdot10^{-16}$ |
| Simpson | 3 | 0 |

Câu hỏi cho phần chính: nếu hàm không phải đa thức thì nên tiêu 16 lần tính hàm thế nào?

## 2. Phần toán

### 2.1 Precision (Định nghĩa 6.1)

Công thức cầu phương có dạng $\sum_{j=1}^n w_j f(z_j)$. Precision là số $m$ lớn nhất sao cho công thức đúng với mọi hàm $1, x, \dots, x^m$. Trung điểm có precision 1, Simpson có precision 3.

### 2.2 Suy ra Gauss 1 và 2 điểm bằng phương trình moment

Ép công thức đúng lần lượt với $x^0, x^1, x^2, \dots$ cho đến khi hết ẩn. Trên $[-1,1]$:

- **1 điểm:** $w_1 = 2$, $z_1 = 0$; thất bại với $x^2$ ($2/3 \ne 0$). Gauss 1 điểm chính là trung điểm, precision 1.
- **2 điểm:** giả sử hai nút $\pm q$. Từ $1$ và $x$: $w_1 = w_2 = 1$. Từ $x^2$: $2q^2 = 2/3$, nên $q = 1/\sqrt3$. Với $x^3$ hai vế đều bằng 0. Với $x^4$: $2/5 \ne 2/9$. Precision 3.

Trên đoạn con $[x_i, x_i+h]$ được công thức (6.32)–(6.33) của sách: nút $x_i + h/2 \pm h/(2\sqrt3)$, trọng số $h/2$. Nhóm giải lại hệ phi tuyến 4 ẩn bằng SymPy **không cần giả thiết đối xứng** và thu đúng nghiệm này (`derive.py`).

### 2.3 Vì sao $n$ điểm không thể vượt precision $2n-1$

Với $n$ nút bất kỳ, xét đa thức bậc $2n$

$$
p(x) = \prod_{i=1}^{n} (x - z_i)^2 .
$$

Công thức cầu phương trả về **0** vì $p$ bằng 0 tại mọi nút; tích phân thật **dương** vì $p \ge 0$ và chỉ bằng 0 tại $n$ điểm. Vậy precision $\le 2n-1$. Kiểm tra số: $n=8$, nút Gauss, công thức cho $\approx 5\cdot10^{-15}$ trong khi tích phân thật là $4{,}65\cdot10^{-5}$.

**Gauss đạt đúng $2n-1$ (phác thảo).** Chọn nút là nghiệm của đa thức Legendre $P_n$. Chia đa thức bậc $\le 2n-1$ cho $P_n$ được thương $q$ và dư $r$, cả hai bậc $< n$. Phần $qP_n$ có tích phân 0 (tính trực giao) và công thức cũng cho 0 ($P_n$ triệt tiêu tại nút). Phần $r$ được tính đúng nhờ trọng số nội suy.

### 2.4 Công thức sai số (Định lý 6.5)

$$
E_G = K\, h^{2n+1} f^{(2n)}(\eta), \qquad K = \frac{(n!)^4}{(2n+1)\,[(2n)!]^3}.
$$

1. **Chia nhỏ miền (h-refinement):** $n$ điểm trên mỗi đoạn con cho sai số tổng $O(h^{2n})$, tức giảm như $N^{-2n}$ theo ngân sách $N$.
2. **Tăng số điểm (p-refinement):** trên cả đoạn, sách đưa về (6.39)–(6.40) với $R = (b-a)e/(8n)$; khi $R<1$ thì $R^{2n}$ giảm theo hàm mũ. Điều này chỉ có ích nếu $f^{(2n)}$ không tăng quá nhanh, và định lý chỉ áp dụng khi $f \in C^{2n}$.

$|x - 0{,}37|$ không khả vi tại 0,37, nên định lý không còn bảo đảm gì cho p-refinement.

**Kiểm chứng hằng số.** SymPy cho sai số của Gauss 2 điểm với $x^4$ trên $[0,h]$ là $h^5/180$, chia cho $4! = 24$ được $K = 1/4320$, khớp Định lý 6.5 và 6.6; 1 điểm cho $K = 1/24$. So sánh công bằng theo số lần tính hàm (bước $2h$): $16/4320 = 1/270$ so với $1/90$ của Simpson, tức Gauss 2 điểm chỉ tốt hơn Simpson khoảng 3 lần.

**Kiểm chứng biên sai số với $e^{3x}$ trên $[0,1]$.** Vì $3^{2n} \le f^{(2n)} \le 3^{2n}e^3$, sai số phải nằm trong $[K\,3^{2n},\ K\,3^{2n}e^3]$:

| $n$ | Sai số thật | Cận dưới | Cận trên |
|---|---|---|---|
| 2 | 9,18e-02 | 1,87e-02 | 3,77e-01 |
| 4 | 1,75e-05 | 3,69e-06 | 7,41e-05 |
| 6 | 4,66e-10 | 1,00e-10 | 2,01e-09 |
| 8 | 1,78e-15 | 7,31e-16 | 1,47e-14 |

## 3. Phần lập trình: Golub–Welsch

1. Lập ma trận đối xứng ba đường chéo $J$ cỡ $n\times n$: đường chéo chính bằng 0, đường chéo phụ $c_i = i/\sqrt{(2i-1)(2i+1)}$, $i = 1,\dots,n-1$.
2. Trị riêng $\lambda_j$ của $J$ là nút trên $[-1,1]$ (nghiệm của $P_n$).
3. Trọng số $w_j = 2\,(v_j)_1^2$, với $v_j$ là vectơ riêng chuẩn hóa.
4. Đổi sang $[a,b]$: $z_j = \tfrac{a+b}{2} + \tfrac{b-a}{2}\lambda_j$, trọng số nhân $\tfrac{b-a}{2}$.

Lưu ý: bản PDF của sách hiển thị công thức $c_i$ (Bài tập 4.22) bị mất dấu căn. Kiểm tra với $n=2$: $c_1 = 1/\sqrt3$, trị riêng $\pm1/\sqrt3$, đúng nút Gauss 2 điểm.

```python
def golub_welsch(n):
    if n == 1:
        return np.array([0.0]), np.array([2.0])
    i = np.arange(1, n)
    c = i / np.sqrt((2*i - 1) * (2*i + 1))
    J = np.diag(c, 1) + np.diag(c, -1)
    lam, V = np.linalg.eigh(J)
    return lam, 2.0 * V[0, :]**2
```

| $n$ | Sai khác nút so với NumPy | Sai khác trọng số | Precision đo được | $2n-1$ |
|---|---|---|---|---|
| 1 | 0 | 0 | 1 | 1 |
| 2 | 1,1e-16 | 2,2e-16 | 3 | 3 |
| 3 | 1,1e-16 | 3,3e-16 | 5 | 5 |
| 4 | 1,1e-16 | 5,6e-16 | 7 | 7 |
| 8 | 3,1e-16 | 6,7e-16 | 15 | 15 |
| 16 | 5,6e-16 | 9,7e-16 | 31 | 31 |

Với $n \ge 32$ phép đo precision không còn tin cậy: sai số thật của Gauss với $x^{2n}$ giảm cỡ $4^{-n}$, nhỏ hơn ngưỡng $10^{-11}$.

**Tái hiện kết quả của sách:** Ví dụ 1 mục 6.4.3 cho $I_{2G} = 6{,}3549$ (trùng sách); Bảng 6.6 trùng đến 3 chữ số với $n = 1..7$, cột Simpson cũng trùng.

## 4. Phần thí nghiệm: ngân sách 16 lần tính hàm

### 4.1 Kết quả

| Phương án | Điểm × đoạn | Sai số $e^{3x}$ | Sai số $\lvert x-0{,}37\rvert$ |
|---|---|---|---|
| A | 16 × 1 | 1,7e-14 | 5,1e-04 |
| — | 8 × 2 | 4,4e-15 | 2,4e-04 |
| B | 4 × 4 | 3,5e-10 | 6,4e-04 |
| C | 2 × 8 | 2,9e-05 | 2,5e-05 |
| — | 1 × 16 | 9,3e-03 | 2,5e-05 |

![Hình 1](results/fig1_budget_sweep.png)

*Hình 1. Sai số theo số lần tính hàm. Trái: $e^{3x}$. Phải: $|x-0{,}37|$. Đường chấm dọc là ngân sách 16.*

### 4.2 Hàm trơn: tăng số điểm thắng

Độ dốc log–log khi chia nhỏ với 1, 2, 4 điểm/đoạn là −2,00; −4,00; −8,03, khớp $O(N^{-2n})$. Gauss toàn đoạn rơi theo hàm mũ và chạm mức làm tròn máy (~$10^{-15}$) từ $N = 8$.

### 4.3 Hàm có điểm gãy: không ai thắng, kết quả tại 0,37 là may mắn

- Trên mọi đoạn con không chứa 0,37 hàm tuyến tính nên Gauss tính đúng: **100% sai số nằm ở đoạn con chứa điểm gãy**.
- Nếu mọi nút của đoạn đó nằm cùng một phía của 0,37, sai số đúng bằng $d^2$, với $d$ là khoảng cách từ 0,37 đến mép đoạn ở phía không có nút.
- Phương án C có đoạn $[0{,}25;\ 0{,}375]$, hai nút 0,276 và 0,349 đều bên trái 0,37, nên sai số $= (0{,}375-0{,}37)^2 = 2{,}5\cdot10^{-5}$. C "thắng" chỉ vì 0,37 sát mép 3/8.

![Hình 3](results/fig3_kink_location.png)

*Hình 3. Sai số (16 lần tính hàm) khi dịch điểm gãy $c$ của $|x-c|$. Phương án tốt nhất đổi chỗ liên tục.*

Lấy 2000 vị trí $c$ ngẫu nhiên đều trên $(0,1)$:

| Phương án | Trung bình | Trung vị | Lớn nhất |
|---|---|---|---|
| A: 16 × 1 | 3,9e-04 | 3,4e-04 | 1,5e-03 |
| 8 × 2 | 3,7e-04 | 3,3e-04 | 1,4e-03 |
| B: 4 × 4 | 3,5e-04 | 3,1e-04 | 1,1e-03 |
| C: 2 × 8 | 3,1e-04 | 3,1e-04 | 7,0e-04 |
| 1 × 16 | 3,2e-04 | 2,4e-04 | 9,7e-04 |

![Hình 4](results/fig4_kink_average.png)

*Hình 4. Sai số trung bình theo $c$: mọi chiến lược nằm trên cùng đường $N^{-2}$.*

Điểm gãy **xóa lợi thế** của Gauss nhiều điểm, chứ không khiến chia nhỏ thắng rõ rệt.

### 4.4 Đặt điểm chia đúng chỗ gãy

| Cách làm | Số lần tính hàm | Sai số |
|---|---|---|
| Tốt nhất trong 5 phương án chia đều | 16 | 2,5e-05 |
| Trung điểm trên mỗi bên điểm gãy | **2** | **0** |
| Gauss 8 điểm trên mỗi bên | 16 | 1,7e-16 |

## 5. Mở rộng: "không trơn" ở đâu mới quan trọng

| Hàm | Đặc điểm | Phương án thắng | Độ dốc ($N = 16..128$) |
|---|---|---|---|
| $e^{3x}$ trên $[0,1]$ | Trơn mọi cấp | Tăng số điểm | Mũ (chạm làm tròn tại $N=8$) |
| $1/(1+25x^2)$ trên $[-1,1]$ | Cực gần trục thực ($\pm i/5$) | Chia nhỏ khi $N \lesssim 30$; tăng số điểm khi $N$ lớn | Gauss toàn đoạn ≈ −16,5 |
| $\sqrt{x}$ trên $[0,1]$ | Đạo hàm vô hạn tại mút | Tăng số điểm | ≈ −3,0 so với ≈ −1,5 |
| $\lvert x-c\rvert$ trên $[0,1]$ | Gãy bên trong | Không ai (trừ khi chia tại $c$) | ≈ −2 |

![Hình 2](results/fig2_extra_functions.png)

*Hình 2. Hàm Runge (trái) và $\sqrt{x}$ (phải). Nút Gauss dồn dày về hai mút nên xử lý kỳ dị tại mút tốt hơn lưới đều.*

## 6. Kết luận

1. **Hàm trơn:** dùng Gauss nhiều điểm trên toàn đoạn (tốt hơn 8 × 2 khoảng $10^9$ lần với cùng 16 lần tính hàm).
2. **Điểm gãy bên trong:** không cách chia đều nào thắng rõ; sai số dồn ở đoạn chứa điểm gãy và giảm cỡ $N^{-2}$.
3. **Biết chỗ gãy:** đặt ranh giới đoạn con tại đó; 2 lần tính hàm là đủ cho $|x-0{,}37|$.
4. **Không biết chỗ gãy:** cần cầu phương thích nghi (mục 6.6, ngoài phạm vi bài).

**Giới hạn:** chỉ xét Gauss–Legendre với đoạn con bằng nhau; chưa so với Clenshaw–Curtis; 4 hàm thử nên kết luận mang tính minh họa.

## 7. Mã nguồn và cách chạy

| File | Nội dung |
|---|---|
| `gauss.py` | Golub–Welsch, Gauss trên $[a,b]$, Gauss hợp, Simpson hợp, đo precision |
| `derive.py` | SymPy suy ra Gauss 1–2 điểm, hằng số $K$, minh họa giới hạn $2n-1$ |
| `experiments.py` | Mọi bảng và hình, ghi ra `results/` |
| `test_gauss.py` | Kiểm tra tự động |
| `plots_slides.py` | Vẽ bộ hình dùng cho slide và báo cáo, ghi ra `results/slides/` |
| `report/` | Báo cáo LaTeX và PDF (10 trang) |

```bash
pip install -r requirements.txt
python3 test_gauss.py      # all tests passed
python3 derive.py
python3 experiments.py     # results/results.txt + 4 hình
cd report && latexmk -xelatex report.tex
```

## Tài liệu tham khảo

- M. H. Holmes, *Introduction to Scientific Computing and Data Analysis*, Springer, 2016, mục 6.4 và Bài tập 4.22.
- G. H. Golub, J. H. Welsch, "Calculation of Gauss Quadrature Rules", *Mathematics of Computation*, 23(106), 1969.
- L. N. Trefethen, "Is Gauss Quadrature Better than Clenshaw–Curtis?", *SIAM Review*, 50(1), 2008.
