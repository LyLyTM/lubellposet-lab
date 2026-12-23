# lubellposet-lab — Chặn Lubell và số Ramsey poset của (A⊊B)∥C

Lab kiểm chứng bằng census toàn bộ, branch-and-bound chính xác và số
học hữu tỉ (`fractions.Fraction`, thư viện chuẩn Python thuần) khẳng
định: họ con của `2^[n]` không chứa `∅`, `[n]` và không chứa bộ ba
phân biệt `A⊊B` với `C` không so sánh được với cả `A` lẫn `B` thì
hàm Lubell `λ_n(F) = Σ_{X∈F} 1/C(n,|X|)` bị chặn bởi `1 + 1/(n+2)`,
và số Ramsey poset cảm sinh `k` màu của bộ ba cấm là `k+2`.

## Nguồn và phạm vi — đọc kỹ trước khi dùng

- Lab này chỉ dựa trên **abstract** của arXiv:2612.37543 (Yuan Si,
  "Lubell Bounds and the Poset Ramsey Number of `(A⊊B)∥C`", nộp
  22/12/2026): với `n ≥ 4`, họ "hợp lệ" (legal) như trên thỏa
  `λ_n(F) ≤ 1 + 1/(n+2)`, và hệ quả số Ramsey poset cảm sinh `k` màu
  là `R_k = k+2` với mọi `k ≥ 2`.
- Lab **không** tái lập chứng minh của tác giả và không đọc toàn văn.
  Lab tính chính xác giá trị lớn nhất của `λ_n` cho `n = 4, 5, 6`
  bằng branch-and-bound trên siêu đồ thị bộ ba cấm (khởi tạo bằng họ
  xây dựng tường minh, nên chạy hết tìm kiếm là chứng minh không họ
  hợp lệ nào vượt họ xây dựng, đồng thời liệt kê mọi họ cực trị),
  đếm chính xác mọi họ hợp lệ cho `n ≤ 6`, và kiểm chứng Ramsey bằng
  tô màu hạng + số học Lubell + tìm kiếm tô màu tránh trực tiếp.
- Với `n ≥ 7` branch-and-bound thuần Python chưa chạy hết trong ngân
  sách đã thử (n=7: hơn 16 triệu nút chưa kết luận), nên giá trị cực
  đại ở `n ≥ 7` trong lab chỉ là **phỏng đoán** dựa trên họ xây dựng
  và tìm kiếm cục bộ có seed, ghi rõ từng chỗ. Các công thức họ dưới
  đây do lab tự khớp từ census; lab không gán chúng cho tác giả.

## Phát hiện chính (số liệu từ `benchmarks/bench.py`, 8 bảng)

### 1. Chặn của tác giả sắc đúng tại n=4; cực đại thật nhỏ hơn từ n=5

Họ xây dựng của lab: cố định cặp `P = {x, y}`, lấy
`F_P = {{x}, {y}, {x,y}} ∪ {[n]\{q} : q ∉ P}`. Họ này hợp lệ mọi
`n ≥ 4` (oracle kiểm trực tiếp) và
`λ(F_P) = 1 + 2/(n(n−1)) = 1 + 1/C(n,2)`.
Branch-and-bound chứng minh đây là cực đại toàn cục cho `n = 4, 5, 6`:

| n | max λ (chứng minh) | chặn tác giả 1+1/(n+2) | gap |
|---|---|---|---|
| 4 | 7/6 ≈ 1,1667 | 7/6 | 0 |
| 5 | 11/10 = 1,1000 | 8/7 ≈ 1,1429 | 3/70 |
| 6 | 16/15 ≈ 1,0667 | 9/8 = 1,1250 | 7/120 |

Gap có dạng đóng `(n−4)(n+1)/(n(n−1)(n+2))`: bằng 0 đúng tại `n=4`,
dương từ `n=5`, đạt đỉnh quanh `n=8` (9/140 ≈ 0,0643) rồi giảm dần.
Tức chặn `1 + 1/(n+2)` không thể cải thiện đồng loạt cho mọi `n`
(nó sắc tại `n=4`), nhưng với từng `n ≥ 5` đã kiểm, cực đại thật
thấp hơn hẳn. Lab phỏng đoán max `= 1 + 1/C(n,2)` cho mọi `n ≥ 4`
(chưa chứng minh cho `n ≥ 7`).

### 2. Họ cực trị: đúng hai loại, và chúng là một họ tổng quát

Số họ cực trị: `n=4` có 6, `n=5` có 20, `n=6` có 30 — đúng
`n(n−1)` họ từ `n=5`, gồm hai quỹ đạo dưới `S_n` mỗi quỹ đạo
`C(n,2)` họ. Cả hai loại đều thuộc họ tổng quát của lab: với
`T ⊆ [n]`, `2 ≤ |T| ≤ n−2`, họ
`F_T = {đơn tử của T} ∪ {T} ∪ {[n]\{q} : q ∉ T}` hợp lệ và
`λ(F_T) = 1 + 1/C(n,|T|)`. Cực trị là `|T| = 2` và `|T| = n−2`
(phần bù của nhau); tại `n=4` hai loại trùng thành một quỹ đạo.
Giá trị lớn thứ hai cũng khớp họ này: `n=6` á quân là `21/20 =
1 + 1/C(6,3)` với đúng 20 họ `|T| = 3`; `n=5` giá trị thứ hai là
`1` với 64 họ (bốn hàng đầy đủ chỉ là 4 trong số đó).

### 3. Ramsey R_k = k+2: cả hai phía đều sơ cấp ở quy mô đã kiểm

Cận dưới: tô màu theo hạng (mỗi màu một hàng, là phản chuỗi; `∅` và
`[n]` so sánh được với mọi tập nên không bao giờ tham gia bộ ba) cho
tô màu `k` màu của `B_{k+1}` không có bộ ba đơn sắc, kiểm trực tiếp
`k = 2..7`. Cận trên: tổng Lubell của mọi tập con không rỗng không
đầy đủ là `n−1`; tại `n = k+2`, nếu mọi lớp màu hợp lệ thì tổng
`≤ k(1 + 1/(k+4)) < k+1` (độ chùng `4/(k+4)`), mâu thuẫn — đây là
số học suy ra từ chặn của tác giả. Riêng với cực đại tự chứng minh
của lab, `R_2 = 4`, `R_3 = 5`, `R_4 = 6` được chứng minh độc lập
không cần chặn tổng quát. Kiểm trực tiếp: `k=2, n=4` có 0 tô màu
tránh trong 2^14; `k=3, n=5` tìm kiếm backtracking cạn 26.896 nút
không có tô màu tránh.

### 4. Họ hợp lệ cực hiếm và cực đại theo bao hàm rất không đều

Số họ hợp lệ chính xác: `n=3`: 30/64; `n=4`: 374/16.384 (2,3%);
`n=5`: 11.479/2^30 (≈10^-5); `n=6`: 7.977.308/2^62 (≈1,7×10^-12).
Cỡ họ hợp lệ lớn nhất là hàng giữa đầy đủ (`n=6`: 20 tập, λ=1),
cỡ trung bình `n=6` là 8,45. Tại `n=4`, 85 họ tối đại theo bao hàm
có λ trải từ `1/2` tới `7/6` và cỡ 2..6: "không thêm được nữa"
không nói gì về gần cực trị. Greedy theo trọng số giảm dần luôn cho
hàng đơn tử đầy đủ (λ=1, mọi tập lớn hơn đều bị cấm bởi hai đơn tử);
greedy thứ tự ngẫu nhiên chỉ đạt λ trung bình 0,54 (`n=7`) / 0,48
(`n=8`), và local search có seed tại `n=7` tìm được `36/35 =
1 + 1/C(7,3)` (tầng `|T|=3` của họ tổng quát) nhưng không chạm
`22/21`, tại `n=8` chỉ `47/56` — cực trị là cấu trúc rất mỏng,
tìm kiếm mù gần như không thấy.

### 5. λ là kỳ vọng số lần chạm xích tối đại, và họ cực trị chạm tối đa 3

Kiểm chứng đẳng thức Lubell–Yamamoto–Meshalkin bằng liệt kê mọi
xích tối đại: trung bình `|F ∩ xích|` bằng đúng `λ(F)` (Fraction).
Hàng đầy đủ chạm đúng 1 mọi xích. Họ cực trị `F_P` chạm 0/1/2/3 lần
với phân bố `n=6`: 192/336/144/48 trên 720 xích — 26,7% xích không
chạm lần nào, tối đa 3 lần; phần vượt 1 của λ đến từ thiểu số xích
chạm 2–3 lần. Các họ ứng viên quen thuộc đều gãy: đơn tử + đối đơn
tử (λ=2), tập chứa 0 không chứa 1 (λ=7/6 tại n=6, vượt cả cực đại
nhưng không hợp lệ), khoảng `[a,b]`, tập đa số — tất cả chứa bộ ba
cấm; xích tối đại hợp lệ nhưng λ chỉ 31/60 tại `n=6` và giảm dần.

## Cách chạy

```bash
python3 -m unittest discover -s tests   # 20 test, ~6 giây
python3 -m benchmarks.bench             # 8 bảng, ~67 giây (đếm n=6 chiếm ~43 giây)
```

`lubellposet/core.py` chứa: `forbidden_triples`, oracle độc lập
`find_forbidden`/`is_legal`, `lubell`, `construction`/`construction_t`,
đếm chính xác `count_legal`, branch-and-bound `max_lubell`, census
mask `census_bruteforce`, tô màu Ramsey `rank_coloring`/
`avoiding_coloring_search`, phân bố xích `chain_distribution`, dạng
chuẩn quỹ đạo `canonical_form`, và heuristic có seed
`greedy_maximal`/`local_search`. Không phụ thuộc ngoài thư viện chuẩn.

## English summary

Exact-census lab for the Lubell bound and induced poset Ramsey number
of `(A⊊B)∥C` (abstract of arXiv:2612.37543 only; the author's proof
is not reproduced). Branch and bound proves the maximum Lubell value
over legal families is `7/6`, `11/10`, `16/15` for `n = 4, 5, 6` —
equal to the author's bound `1 + 1/(n+2)` only at `n = 4`, and below
it afterwards (gap `(n-4)(n+1)/(n(n-1)(n+2))`). Extremal families are
exactly `n(n-1)` in number for `n = 5, 6`, in two `S_n` orbits, both
from the lab's family `F_T` = singletons of `T` plus `T` plus
co-singletons missing points outside `T`, with `lambda = 1 + 1/C(n,|T|)`;
the runner-up value at `n = 6` is `21/20` from `|T| = 3`. Rank
colouring gives `R_k > k+1` directly, Lubell arithmetic gives
`R_k <= k+2`, and the lab's own maxima prove `R_2 = 4`, `R_3 = 5`,
`R_4 = 6` independently; brute force confirms no avoiding colouring
for `(k, n) = (2, 4)` and `(3, 5)`. Legal families are vanishingly
rare (7,977,308 of `2^62` at `n = 6`), maximal-by-inclusion families
at `n = 4` range over lambda `1/2..7/6`, and seeded local search at
`n = 7` reaches only the `|T| = 3` tier `36/35`, not the conjectured
maximum `22/21` (unproved for `n >= 7`).

## Giấy phép

MIT — xem `LICENSE`.
