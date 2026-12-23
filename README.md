# rainbowore-lab

Chu trình Hamilton cầu vồng trong hệ đồ thị dưới điều kiện kiểu Ore,
theo hướng bài "A rainbow version of Ore's theorem" của Luyi Li và
Ping Li (arXiv:2612.34874, nộp 21/12/2026). Chỉ đọc abstract nên đây
là tái dựng tường minh:

- Hệ đồ thị `G_1..G_n` cùng `n >= 3` đỉnh; chu trình Hamilton cầu
  vồng là chu trình Hamilton mà các cạnh gán được nhãn `e_1..e_n` với
  `e_i` thuộc `G_i` (mỗi màu dùng đúng một lần).
- `sigma_2(G) = min{d(x)+d(y) : xy không phải cạnh}`, bằng vô cực nếu
  `G` đầy đủ. Abstract khẳng định: `sigma_2(G_i) >= n` với mọi `i`
  thì tồn tại chu trình Hamilton cầu vồng (bản cầu vồng của định lý
  Ore, mở rộng kết quả Dirac của Joos–Kim với `delta(G_i) >= n/2`).

Lab đếm chính xác số chu trình cầu vồng (chu trình + cách gán màu)
bằng liệt kê chu trình Hamilton × DP ghép màu trên tập con, đối chiếu
oracle DP độc lập trên (tập đỉnh, đỉnh cuối, tập màu), census toàn bộ
hệ nhỏ, xây dựng biên và ủ nhiệt săn hệ cực trị. Thư viện chuẩn thuần.

## Phát hiện chính (benchmark 8 bảng, test 22 ca)

- **Định lý đúng tuyệt đối ở census toàn bộ.** `n=4`: 10 đồ thị
  thỏa Ore/màu, 10.000 hệ, 0 hệ không có chu trình cầu vồng; số
  chu trình ít nhất là 12 (42 hệ cực trị) so với 72 của hệ đầy đủ.
  `n=3` tương tự. Hệ đồng nhất: mọi đồ thị Ore `n=5` (86 đồ thị) và
  `n=6` (1.978 đồ thị) đều Hamiltonian, số chu trình Hamilton ít
  nhất 2 và 3.
- **Ngưỡng `sigma_2 >= n` là chặt, nhưng vật cản phải "đồng bộ".**
  Hạ xuống `n-1`: hệ đồng nhất mà mỗi `G_i` là đồ thị đầy đủ trừ một
  đỉnh treo (bậc 1) có `sigma_2 = n-1` và 0 chu trình cầu vồng, mọi
  `n`. Census `n=4` ở ngưỡng 3: đúng 12/234.256 hệ không có chu
  trình, và cả 12 đều là hệ đồng nhất dạng paw (tam giác + đỉnh
  treo) — không hệ trộn nào hỏng. Xoay đỉnh treo theo màu (màu `i`
  treo đỉnh `i`, vẫn `sigma_2 = n-1` mọi màu) thì chu trình quay lại
  hàng loạt: 17 / 287 / 7.776 / 307.596 / 16.553.385 tại
  `n=4..8`. Xoay tập độc lập của xây dựng join cũng vậy. Tức tính
  chặt nằm ở việc các màu chia sẻ cùng một vật cản, không nằm ở
  từng màu riêng lẻ.
- **Ore yếu hơn Dirac rất nhiều, và delta=2 là sàn cứng.**
  `sigma_2 >= n` buộc `delta >= 2` (đỉnh bậc 1 cho
  `sigma_2 <= n-1`), và sàn này đạt được: đồ thị đầy đủ trừ các
  cạnh tại một đỉnh, giữ 2 cạnh, có `sigma_2 = n` đúng bằng ngưỡng
  mà `delta = 2`. Census: đồ thị Ore-không-Dirac chiếm 60/86 tại
  `n=5` (mọi đồ thị Ore `delta=2`) nhưng chỉ 120/1.978 tại `n=6`.
  Hệ xoay đỉnh bậc 2 (màu `i` có đỉnh `i` bậc 2, `sigma_2 = n` mọi
  màu) vẫn giữ 51% / 35% / 28% / 25% / 22% số chu trình của hệ đầy
  đủ tại `n=4..8`.
- **Hệ cực trị thưa hơn nhiều so với xây dựng cổ điển.** Số cạnh ít
  nhất của đồ thị Ore: 7 tại `n=5`, 9 tại `n=6` (đồ thị cubic:
  `sigma_2 = 6` tự động), so với 12 cạnh của xây dựng join/low-degree
  tại `n=6`. Xóa cạnh tham lam giữ `sigma_2 >= n` cho hệ gần cực trị
  với trung vị 9,5 / 13 / 17 cạnh mỗi màu tại `n=6/7/8` và số chu
  trình cầu vồng chỉ còn ~6,5% / 3,8% / 1,7% của hệ đầy đủ (trung
  vị); ca ít nhất quan sát được tại `n=6` là 1.940/43.200. Ủ nhiệt
  tại ngưỡng `n-1` (nơi vật cản đồng nhất tồn tại) vẫn không xuống
  dưới 62 (`n=5`) và 1.168 (`n=6`) khi khởi tạo từ hệ trộn — một
  lần nữa vật cản cần sự đồng bộ giữa các màu.
- **Một màu yếu tùy ý vẫn cứu được, hai màu yếu giống nhau thì
  không.** Một màu chỉ chứa đúng một cạnh, các màu còn lại đầy đủ:
  vẫn có 2.880 / 86.400 / 3.628.800 chu trình tại `n=6/7/8`. Hai
  màu cùng chỉ chứa một cạnh giống hệt nhau: 0 chu trình bất kể các
  màu còn lại dày thế nào, vì cả hai màu buộc dùng cùng một cạnh.
  Điều kiện từng màu của định lý vì vậy không cần thiết cho từng
  màu riêng lẻ; nó là điều kiện đồng bộ đủ.
- **Đếm chính xác kiểm chứng chéo được.** Hệ đầy đủ có dạng đóng
  `(n-1)!/2 * n!` (khớp bộ đếm tới `n=9`, 7.315.660.800 chu trình,
  ~9 giây). Oracle DP độc lập khớp đúng 2 lần bộ đếm chính (hai
  chiều chu trình) trên mọi hệ kiểm tra. Hệ đồng nhất `G_i = G` cho
  đúng `(số chu trình Hamilton của G) * n!`.

## Chạy

```bash
python3 -m unittest discover -s tests -v   # 22 test, ~9 giây
python3 -m benchmarks.bench                # 8 bảng, ~58 giây
```

## English summary

Exact counting of rainbow Hamiltonian cycles in graph systems under
Ore-type conditions (Li & Li, arXiv:2612.34874, abstract only).
Exhaustive census at n=4 (10,000 systems) confirms the theorem with
extremal minimum 12 rainbow cycles; at sigma_2 = n-1 exactly 12 of
234,256 systems fail, all of them identical paw systems — sharpness
requires the colours to share one obstruction, since rotating the
pendant vertex restores rainbow cycles in bulk. Ore is far weaker
than Dirac (delta=2 is attainable with sigma_2=n; 60/86 Ore graphs
at n=5 are non-Dirac), extremal systems are much sparser than the
classical constructions (9 edges per colour at n=6), one arbitrary
weak colour is harmless but two identical single-edge colours block
everything. Two independent exact counters agree throughout.
