# aleksandrov-lab

Census exact cho **bài toán chiếu Aleksandrov** trên đa giác nguyên đối
xứng gốc: số đường thẳng song song mỗi hướng chứa điểm nguyên có xác
định duy nhất đa giác không, và ngoại lệ trông như thế nào.

Cảm hứng từ abstract của Qiushuang Liu, Ning Zhang, *The Aleksandrov
projection problem for convex lattice polygons* (arXiv:2612.38112, nộp
23/12/2026, https://arxiv.org/abs/2612.38112). Chỉ đọc abstract: lab
**không** tái lập chứng minh của tác giả. Khẳng định của tác giả (chưa
tái lập ở đây): các số đếm xác định duy nhất đa giác trừ khi số đếm
nhỏ nhất bằng năm và lớn nhất bằng mười một; khi đó đúng ba đa giác
cùng dữ liệu trong tọa độ cố định, một phép unimodular đưa chúng về ba
ví dụ của Gardner–Gronchi–Zong, đỉnh của hai nghiệm phân biệt luân
phiên trên bao lồi chung và bao này là bát giác.

Mô hình lab tự định nghĩa tường minh trong `aleksandrovlab/core.py`:
`P` biểu diễn bằng `S = P ∩ Z²` (đối xứng gốc, đóng lồi); với vector
nguyên khác 0 `u`, số đếm `c(u) = |{det(u, p) : p ∈ S}|` là số đường
thẳng song song `u` chứa điểm nguyên của `P`. Hai quan sát sơ cấp làm
hàm đếm thành đối tượng hữu hạn: nếu hướng `u` không song song hiệu
nào của hai điểm trong `S` thì `det(u, ·)` đơn ánh trên `S` nên
`c(u) = |S|` — vậy **số đếm lớn nhất bằng đúng `|S|`**, và chỉ các
hướng nguyên thủy song song một hiệu mới cho đếm nhỏ hơn; *chữ ký* của
`S` là `|S|` kèm dict các hướng ngoại lệ đó. Mọi số đếm đều lẻ (tập
giá trị det đối xứng quanh 0). Census liệt kê mọi `S` trong hộp
`[-B, B]²` bằng backtracking trên cặp đối cực với lan truyền đóng lồi
(bao gồm cặp `p, q` ép mọi điểm nguyên của `conv{±p, ±q}`), đối chiếu
liệt kê tập con vét cạn ở `B = 2`. Thư viện chuẩn thuần, số nguyên
exact, tỉ lệ là `Fraction` khi cần.

## Chạy

```bash
python3 -m unittest discover -s tests -v   # 25 test, ~6 giây
python3 -m benchmarks.bench                # 10 bảng census, ~21 giây
```

## Phát hiện (census exact, phạm vi ghi rõ)

- **Va chạm chữ ký chỉ xảy ra đúng ở ngoại lệ (5, 11)**: census
  `B = 4` có 15.474 đa giác, 15.462 chữ ký, đúng 6 lớp va chạm và cả
  6 đều là **bộ ba** với số đếm nhỏ nhất 5, lớn nhất 11 (`|S| = 11`) —
  khớp khẳng định abstract trong phạm vi hộp. Ở `B = 2` đã thấy 2 bộ
  ba trọn vẹn (165 đa giác); `B = 3` có 6 lớp nhưng 4 lớp mới có 2
  thành viên trong hộp (thành viên thứ ba nằm ngoài hộp, xuất hiện ở
  `B = 4`, ví dụ đỉnh `(±4, ±2), (0, ∓1)`).
- **Mọi thành viên ngoại lệ đều là hình bình hành** diện tích 8
  (`area2 = 16`), đúng 4 điểm biên, 7 điểm trong, và cùng hồ sơ đếm:
  3 hướng cho đếm 5, 3 hướng cho 7, 6 hướng cho 9, mọi hướng còn lại
  cho 11. Cả 18 đa giác thuộc **một quỹ đạo unimodular duy nhất**:
  BFS theo các phép sinh shear/swap/đổi dấu chạm đủ 18/18 trong 4
  bước (giới hạn hộp 6).
- **Bao lồi chung của hai nghiệm là bát giác luân phiên tuyệt đối**:
  cả 18 cặp trong các bộ ba đều cho dãy chủ đỉnh `ABABABAB` — đỉnh
  hai đa giác luân phiên nhau, đúng hình ảnh abstract mô tả.
- **Số đếm nhỏ nhất phân tầng theo `|S|`**: census `B = 4` cho min 3
  (620 đa giác, `|S|` 5–27), min 5 (2.711, `|S|` 11–45), min 7
  (6.177, `|S|` 21–63), min 9 (5.966, `|S|` 35–81). Tại `|S| = 11` có
  124 đa giác min 3 và 26 đa giác min 5, trong đó 18 thuộc bộ ba va
  chạm và 8 còn lại duy nhất.
- **Đếm 3 nghĩa là bề rộng nguyên 1**: mọi hướng đạt đếm 3 trong
  census `B = 3` đều có tập giá trị det đúng `{-1, 0, 1}`, không bao
  giờ `{-a, 0, a}` với `a ≥ 2` (820 cặp đa giác–hướng ở `B = 4`).
- **Cắt cụt hướng làm mất tính duy nhất rất lâu**: chỉ đếm hướng
  nguyên thủy trong `[-D, D]²` trên census `B = 4`: `D = 1` (4 hướng,
  gồm trục + đường chéo) còn 15.446/15.474 đa giác mơ hồ, nhóm lớn
  nhất 573; `D = 3` còn 4.139; `D = 5` còn 28; phải tới `D = 7`
  (72 hướng) mới chạm đúng 18 đa giác của các bộ ba thật. Greedy chọn
  hướng phân biệt trên census `B = 3` cần 22 hướng để đưa số cặp mơ hồ
  từ 1.633.528 xuống sàn 10 (các cặp va chạm thật), hướng đầu tiên
  greedy chọn là `(5, -6)` chứ không phải trục tọa độ.
- **Covariogram nguyên thủy không phân biệt được bộ ba**:
  `g(v) = |S ∩ (S + v)|` tại mọi shift nguyên thủy giống hệt nhau
  giữa ba thành viên (24 shift), nhưng covariogram đầy đủ khác nhau ở
  shift không nguyên thủy; hiệu cấp hai `g(0) - 2g(v) + g(2v)` tại
  `v = (0, 1)` là `4, 3, 3` — chính chỗ khác nhau đó.
- **Đồng nhất thức va chạm cặp**: tổng trên các hướng ngoại lệ của
  `Σ C(k, 2)` trên các thớ det bằng đúng `C(|S|, 2)` (mỗi cặp điểm va
  chạm ở đúng một hướng nguyên thủy), kiểm chứng toàn census `B = 3`
  cùng định lý Pick và tính lẻ của mọi số đếm.
- **Hình dạng census `B = 4`**: số đỉnh 4/6/8/10/12/14 với tần suất
  752/3.972/6.562/3.592/586/10; số hướng đạt min là 1–4 (phổ biến nhất
  1 hướng: 7.234 đa giác); mỗi đa giác có 4–88 hướng ngoại lệ.

## Giới hạn

Census chỉ trong hộp `[-4, 4]²` (benchmark) — khẳng định duy nhất
ngoài ngoại lệ (5, 11) là của tác giả, lab chỉ kiểm chứng trong hộp.
Chữ ký hữu hạn dựa trên quan sát hướng không song song hiệu nào cho
đếm `|S|`; định nghĩa đếm theo đường thẳng song song `u` là diễn giải
trực tiếp của abstract. Chưa đọc toàn văn nên chưa đối chiếu cách tác
giả khôi phục cơ sở nguyên hay lập luận covariogram.

## English summary

Exact census for the Aleksandrov projection problem for
origin-symmetric convex lattice polygons, inspired by the abstract of
arXiv:2612.38112 (abstract only; the authors' proof is not reproduced).
The count `c(u) = |{det(u, p) : p in S}|` equals `|S|` for every
direction not parallel to a difference of points of `S`, so the full
count function is a finite signature and the largest count is exactly
`|S|`. In the box `[-4, 4]^2` there are 15,474 polygons and 15,462
signatures: the only collisions are six triples with smallest count 5
and largest 11, all parallelograms of area 8 in a single unimodular
orbit, whose pairwise joint hulls are alternating octagons
(`ABABABAB`). Truncating to directions in `[-D, D]^2` needs `D = 7`
to recover uniqueness up to the true triples, and the primitive-shift
covariogram does not separate a triple. Standard library only.

## Giấy phép

MIT — xem `LICENSE`.
