# powsum-lab — Tổng tập con tránh lũy thừa hoàn hảo

Mô phỏng chính xác bài báo **Shi-Qiang Chen, "Subset sums avoiding
perfect powers"** (arXiv:2612.28998, nộp 17/12/2026). Khi dựng lab
này, arXiv chưa có bản HTML của bài báo (trang HTML trả 404), nên lab
cài đặt từ đầu bài toán và hai định lý tiệm cận trong abstract:

```
p(N, r) = max{|A| : A ⊆ [N], Σ(A) ∩ P_r = ∅}
p(N, 2) ~ (80N/21)^(1/3)                    (bài toán của Erdős)
p(N, r) ~ (2·N^(r-1))^(1/(r+1))            (r ≥ 3 cố định)
```

`Σ(A)` là tập mọi tổng tập con của `A`, `P_r = {1^r, 2^r, …}`. Lưu ý
`1 = 1^r` nên `1 ∉ A`, và mọi lũy thừa bậc `r` cũng không thuộc `A`.
Kết quả của bài báo bác bỏ phỏng đoán Alon–Freiman ở `r = 2` và chứng
minh nó ở mọi `r ≥ 3`.

## Cài đặt những gì

Chính xác tuyệt đối, thư viện chuẩn thuần (số nguyên/bitset):

- Tổng tập con dạng bitset số nguyên Python; phần tử `x` tương thích
  với `A` iff `(sums << x) & power_mask == 0` — một phép toán bitset.
  Kiểm tra lũy thừa bằng căn nguyên nhị phân, nhân chứng (witness)
  tập con có tổng là lũy thừa bằng DP truy vết.
- **Giải chính xác `p(N, r)`** bằng branch-and-bound: rẽ nhánh trên
  ứng viên lớn nhất còn lại, nhánh nhận lọc ứng viên còn tương thích
  với tập đã lớn lên, cận `|A| + |ứng viên còn lại|`, gieo cận dưới
  bằng greedy ngẫu nhiên + khoảng tối ưu + ILS. Có ngân sách
  node/thời gian và cờ `proven` trung thực khi hết ngân sách.
  Chứng minh được tới `N = 80` (r=2), `N = 50` (r=3), `N = 40` (r=4).
- **Cận cắt cụt**: chỉ cấm tổng của ≤ `s` phần tử là lũy thừa
  (`s = 1, 2, 3, 4`), giải chính xác bằng bitset phân lớp theo cỡ
  tập con — đo xem ràng buộc ở cỡ nào thật sự "cắn".
- Oracle brute-force `2^N`, đếm chính xác số tập hợp lệ theo cỡ,
  liệt kê mọi tập tối ưu, **số bão hòa** chính xác (tập hợp lệ cực
  đại theo bao hàm nhỏ nhất) bằng DFS chỉ thăm tập hợp lệ.
- Xây dựng: khoảng liên tục dài nhất và cấp số cộng dài nhất trong
  `[N]` (quét chính xác), margin (khoảng cách gần nhất từ một tổng
  tập con tới lũy thừa, theo từng cỡ tập con), hồ sơ va chạm tổng.

Ghi rõ là heuristic (có seed): greedy thứ tự ngẫu nhiên và iterated
local search (bỏ vài phần tử, nạp lại greedy), đặc biệt ILS gieo từ
khoảng tối ưu với pool lân cận cho `N` lớn.

## Phát hiện chính (benchmark 15 bảng, ~60 giây; 28 test, ~5 giây)

- **Hội tụ về hằng số tiệm cận cực chậm.** `p(N,2)` chính xác:
  `4, 6, 7, 9, 9, 9, 10, 11` tại `N = 10…80`, tức `p^3/N` còn
  `12,2–18,2` so với giới hạn `80/21 ≈ 3,81` — gấp 3–5 lần. Ngay cả
  cận dưới heuristic tại `N = 2000` (tập cỡ 20) mới cho `p^3/N = 4,0`.
  Điểm nhảy: `p` đạt `5, 6, 7, 8, 9` lần đầu tại `N = 12, 18, 22, 34,
  40`, rồi đứng yên ở 9 suốt `N = 40…60`.
- **r ≥ 3 cũng vậy**: `p(50,3) = 13`, `p(40,4) = 13` chính xác, đại
  lượng rescale `p^(r+1)/N^(r-1)` còn `11,4` và `5,8` so với giới
  hạn `2`. Nhưng heuristic ở `N` lớn lại *dưới* tiệm cận, nhất là
  r=4: tại `N = 2000` tập tốt nhất tìm được cỡ 68 so với dự đoán
  tiệm cận `109,9` (rescale `0,18`) — xây dựng khoảng/ILS hiện tại
  không chạm được chế độ của định lý ở r=4, trong khi r=2, r=3 nó
  còn vượt tiệm cận tại `N = 2000` (20 so 19,7; 49 so 53,2 là đã
  dưới). Hằng số giới hạn vì thế gần như vô hình ở mọi `N` tính được.
- **Ràng buộc cặp rất yếu, ràng buộc cỡ 4 gần như đủ.** Tại
  `(N, r) = (50, 2)`: cấm tổng ≤1/≤2/≤3/≤4 phần tử cho cận chính xác
  `43 / 20 / 15 / 10`, trong khi `p = 9`. Mật độ xung đột cặp chỉ
  `7,4%` (N=50, r=2) và giảm như `N^-1/2`-ish; trong các bộ ba đôi
  một ổn, `6,0%` có tổng là số chính phương. Sức ép thật đến từ tổng
  của nhiều phần tử, không phải cặp.
- **Tập tối ưu gần như cấp số cộng và va chạm tổng dữ dội.** Tối ưu
  duy nhất tại `N = 40, r = 2` là `{6,11,17,22,23,28,29,34,40}`
  (đếm chính xác: đúng 1 tập cỡ 9 trong 86.848 tập hợp lệ); tại
  `N = 80` tối ưu cỡ 11 chỉ có 171 tổng tập con phân biệt trên 2048
  tập con. Margin bằng đúng 1 ở gần như mọi cỡ tập con (một tổng
  nào đó cách lũy thừa đúng 1), chỉ tổng toàn phần mới xa (margin
  6–29) — tập tối ưu "ép" sát lũy thừa ở mọi thang.
- **Khoảng là xây dựng mạnh bất ngờ, cấp số cộng không hơn.** Khoảng
  dài nhất tại `N = 1000` là `[627,642]` (16 phần tử, r=2) và
  `[854,908]` (55 phần tử, r=4); ILS gieo từ khoảng cộng thêm
  2–5 phần tử. Cấp số cộng tối ưu hóa ra chỉ là khoảng (`d = 1`) ở
  mọi ca thử trừ `(100, 4)`, nơi `{6,12,…,96}` (d=6) dài 16 thắng
  khoảng 15. Greedy giảm dần thì tệ: 7 tại `N = 100, r = 2` so với
  cận dưới 10; greedy ngẫu nhiên trung bình 7,5, tốt nhất 10/200 lần.
- **Bão hòa rẻ**: tập hợp lệ cực đại nhỏ nhất chỉ có 4 phần tử tới
  tận `N = 40, r = 2` (duy nhất: `{3,5,7,14}`), 5 phần tử tại
  `N = 50` (1163 ví dụ); greedy ngẫu nhiên cho tập cực đại trung
  bình 7,5 tại `N = 100`. Một nhúm phần tử nhỏ đã "khóa" toàn bộ
  `[N]` vì mọi phần tử còn lại đều tạo tổng chính phương với chúng.

## Chạy

```bash
python3 -m unittest discover -s tests     # 28 test
python3 benchmarks/bench_powsum.py        # 15 bảng, ~60 giây
```

```python
from powsum_lab.core import exact_p, best_interval, asymptotic
exact_p(80, 2)        # {'p': 11, 'A': [14, 19, ...], 'proven': True}
best_interval(1000, 2)  # (16, (627, 642))
asymptotic(2000, 2)   # 19.69...
```

## Giới hạn

Chỉ abstract của bài báo được đọc (không có HTML); lab không tái lập
chứng minh hay xây dựng của tác giả, chỉ tính chính xác `p(N, r)` ở
`N` vừa, các cận cắt cụt, xây dựng khoảng/AP và heuristic có seed ở
`N` lớn. Mọi con số heuristic đều là cận dưới, không phải `p`.

## English summary

Exact simulation of Chen's "Subset sums avoiding perfect powers"
(arXiv:2612.28998; abstract only — no HTML version existed when this
was built). Pure-stdlib bitset branch-and-bound proves p(N,2) up to
N=80, p(N,3) to N=50, p(N,4) to N=40; truncated bounds (only subset
sums of ≤ s elements forbidden), exact counts of valid/optimal sets,
saturation numbers, best interval and arithmetic-progression
constructions, margins, and seeded greedy/ILS lower bounds at large
N. Headlines: convergence to the asymptotic constants is extremely
slow (p^3/N is still 12–18 vs the limit 80/21 at N ≤ 80); pair
constraints are weak (bound 20 vs p=9 at N=50) while 4-element sums
nearly suffice (bound 10); optimal sets are near-arithmetic with
massive subset-sum collisions and margin exactly 1 at almost every
subset size; intervals beat greedy by a wide margin, and saturation
needs only 4 elements up to N=40 for r=2.
