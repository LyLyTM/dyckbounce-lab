# dyckbounce-lab — Đối hợp hoán đổi area/bounce trên đường Dyck

Mô phỏng chính xác quy mô nhỏ (thư viện chuẩn Python, `Fraction`) cho bài
toán trong abstract arXiv:2612.37690, *A proposed involution exchanging
area and bounce on Dyck paths* (Einar Steingrímsson, nộp 22/12/2026).
Chỉ abstract được đọc, nên thủ tục gán phân hoạch λ(P) của bài báo
**không** được tái lập; lab tái dựng tường minh hai thống kê area/bounce
và kiểm chứng các điều kiện cần mà mọi thủ tục như vậy phải thỏa
(khẳng định của tác giả — thủ tục luôn thành công, đã kiểm n ≤ 14, n = 15
với hai trường hợp ghép lớp đơn lẻ trực tiếp — chưa tái lập).

## Mô hình tái dựng

- Đường Dyck bán độ dài n từ (0,0) tới (n,n), bước bắc/đông, nằm trên
  đường chéo y = x. Mã hoá bằng chiều cao bước đông
  Y = (Y₀, …, Y_{n−1}).
- **Area** A = Σₓ (Yₓ − x − 1): số ô vuông đầy giữa đường và đường chéo.
- **Bounce** B: đường bounce từ điểm chéo (d,d) đi bắc tới (d, Y_d) rồi
  đông tới (Y_d, Y_d); các điểm chéo d₁ < … < d_k = n cho
  B = Σ_{d_j < n} (n − d_j).
- A, B ∈ [0, C(n,2)] và A + B ≤ C(n,2), nên m = C(n,2) − A − B ≥ 0 là
  cỡ phân hoạch λ(P) trong abstract. Đối xứng (q,t)-Catalan là
  D_n[A][B] = D_n[B][A] cho số đếm chung D_n.
- Đếm chính xác bằng DP trên trạng thái (x, y, d, A, B) — d là điểm chéo
  bounce kế tiếp chưa chốt — không cần liệt kê đường; đối chiếu liệt kê
  toàn bộ và hai DP biên độc lập (chỉ area / chỉ bounce).

## Phát hiện chính (số đo của lab, không phải của bài báo)

- **Đối xứng kiểm chứng tới n = 24 bằng đếm DP** (~7 giây; n = 15 cho
  4.229 lớp, lớp lớn nhất 18.421, 264 lớp đơn lẻ, 33 lớp chéo A = B).
  Liệt kê toàn bộ chỉ tới được n = 12 (208.012 đường) trong khi DP đếm
  1,29 × 10¹² đường ở n = 24 — rào cản là số lớp (~31 nghìn), không phải
  số Catalan.
- **Ngân sách phân hoạch chạm trần đúng ở một họ lớp**: λ là phân hoạch
  của m dùng tối đa một lần mỗi lớp nên |lớp| ≤ p(m) là điều kiện cần;
  nó đúng mọi lớp n ≤ 16 đã kiểm, và **chặt tuyệt đối** ở lớp
  (C(n,2) − 2m, m) với m ≤ n − 3: cỡ lớp đúng bằng p(m)
  (m = 0..17 tại n = 20: 1, 1, 2, 3, 5, 7, 11, …, 297), tức λ buộc phải
  dùng **mọi** phân hoạch của m đúng một lần ở đó. Qua ngưỡng
  m = n − 2, hụt lần lượt 1, 3, 6, 11, 19, 31 — dãy hụt không phụ thuộc
  n trong miền đã đo (n = 10, 12, 16, 20 cho cùng dãy theo độ vượt).
- **Biên hỗ trợ cứng**: A + B = C(n,2) xảy ra đúng **một đường cho mỗi**
  A = 0..C(n,2); mọi giá trị A đều xuất hiện và với A cố định, B chạy
  liên tục không lỗ hổng (kiểm n ≤ 20). A nhỏ ép B lớn: tại n = 20,
  min A theo B = 0..10 là 190, 171, 154, 139, 126, 115, 106, 99, 93,
  87, 82.
- **Mô-men chính xác**: E[A] = E[B], Var bằng nhau, tương quan âm mạnh
  nhưng yếu dần: cov/var từ −0,923 (n = 3) lên −0,772 (n = 18);
  E[A]/n^{3/2} leo 0,27 → 0,58 (n = 3..18) trong khi E[A]/C(n,2) tụt
  0,467 → 0,290 — thang đúng của area là n^{3/2}, không phải n².
- **Nhãn trực tiếp ứng viên đều hỏng ở phía ảnh gương** (câu hỏi mở
  trong abstract: λ(P) có xác định trực tiếp từ P được không?): dãy
  area đã sắp xếp, khối bounce, chiều cao đỉnh, khe chiều cao đều va
  chạm trong lớp (216–14.273 va chạm tại n = 8..10). Đa tập chiều cao
  đã sắp xếp là ứng viên duy nhất **đơn ánh trong mọi lớp** đã kiểm
  (0 va chạm, n ≤ 10) nhưng tập ảnh của lớp (A,B) và (B,A) không bao
  giờ khớp (0/132, 0/223, 0/356 cặp lớp) — đơn ánh là chưa đủ, điều
  kiện khó là hai phía phải dùng cùng một tập nhãn.
- **Tinh chỉnh phá đối xứng**: thêm số đỉnh (peaks), số thung lũng
  (valleys) hay số lần chạm chéo (returns) vào (A,B) làm 70–90% ô tinh
  chỉnh bất đối xứng (n = 9: 1001/1112 ô peaks) — đối hợp hoán đổi
  area/bounce không thể giữ nguyên các thống kê này.
- **Đối hợp rẻ nhất đi rất xa**: ghép từ thứ k theo thứ tự từ điển của
  lớp (A,B) với từ thứ k của lớp (B,A) (lớp chéo cố định từng đường,
  như cách xử lý n = 15 trong abstract) cho khoảng cách Hamming trung
  bình 8,42/20 tại n = 10, tối đa 16/20. Lớp chéo có cỡ lẻ tồn tại mọi
  n đã đo (10 lớp lẻ tại n = 10) nên đối hợp không điểm cố định trên
  lớp chéo là không thể — điểm cố định là bắt buộc, không phải lựa
  chọn.

Bắt/sửa trong lúc dựng: công thức q-Catalan quen thuộc
(1/[n+1]_q)·C(2n,n)_q **không** cho phân phối area theo định nghĩa ở
đây (n = 2 cho 1 + q² trong khi area thật là 1 + q) nên oracle biên
được thay bằng hai DP độc lập chỉ-area/chỉ-bounce; ngưỡng va chạm
peak-heights trong test đầu đặt quá cao so số đo thật.

## Chạy

```bash
python3 -m unittest discover -s tests   # 24 test
python3 -m benchmarks.bench             # 8 bảng, ~21 giây
```

## English summary

Exact small-scale lab for the area/bounce symmetry of Dyck paths
(abstract of arXiv:2612.37690 only; the paper's labelling procedure is
not reproduced). Joint counts D_n[A][B] are computed by a DP over
(x, y, next bounce diagonal point, A, B), verifying the symmetry up to
n = 24 without enumerating paths. The partition budget |class| ≤ p(m),
m = C(n,2) − A − B, is tight exactly on the classes (C(n,2) − 2m, m)
for m ≤ n − 3, where the class size equals p(m) and any valid λ must
use every partition of m once. The boundary A + B = C(n,2) contains
exactly one path per area value; natural direct labels either collide
inside classes or never have matching image sets on mirrored classes;
peak/valley/return refinements break the symmetry in 70–90% of cells;
and the cheapest lexicographic involution moves paths a mean Hamming
distance of 8.42/20 at n = 10, with fixed points on diagonal classes
forced by odd class sizes.
