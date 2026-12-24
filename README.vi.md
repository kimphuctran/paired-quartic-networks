# Mạng bậc bốn ghép cặp

[English](README.md) · [Français](README.fr.md) · [Nederlands](README.nl.md) · **Tiếng Việt**

Mã nguồn, dữ liệu và chứng chỉ cho nghiên cứu *Directed sum-of-squares certificates and Newton comparisons for paired quartic networks*.

Kim Phuc Tran · [kim-phuc.tran@ensait.fr](mailto:kim-phuc.tran@ensait.fr)

1. Univ. Lille, ENSAIT, ULR 2461 – GEMTEX – Génie et Matériaux Textiles, F-59000 Lille, France
2. International Chair in Data Science and Explainable Artificial Intelligence, International Research Institute for Artificial Intelligence and Digital Transformation (IAD), Dong A University, Da Nang, Vietnam

## Bảng kết quả

Sau khi tải hoặc sao chép kho mã, mở [bảng kết quả](docs/results-dashboard.html) trong trình duyệt. Trang hoạt động ngoại tuyến. Chọn **Tiếng Việt** trong trình đơn ở đầu trang.

![Bảng kết quả](docs/images/interface.webp)

Ảnh xem trước của Fig2.pdf. Các tỷ lệ so sánh thời gian đo với phương pháp Newton theo khối trong thí nghiệm đã lưu. Kết quả không bảo đảm tăng tốc trên hệ thống khác.

[Lồi hóa (PDF)](Fig1.pdf) · [Thời gian tính của phương pháp Newton (PDF)](Fig2.pdf)

## Tái lập kết quả

Khi kiểm tra một bản lưu trữ cũ, dùng bản sao chưa sửa ở đúng phiên bản Git gốc. Chương trình kiểm tra SHA-256 rồi làm việc trong thư mục tạm. Lệnh đầu chỉ cần Python. Hai lệnh tiếp cài các gói tính toán số và kiểm tra đầy đủ với các bộ giải biên dịch. Cần Linux phiên bản gần đây, make và trình biên dịch C++17. Không bật tùy chọn tối ưu hóa Python. Môi trường đã ghi dùng Python 3.12.16 và GCC 14.2.

~~~sh
python -B verify_all.py --stdlib
python -m pip install -r requirements.txt
python -B verify_all.py
~~~

Lần chạy đầy đủ biên dịch lại ba thư viện, kiểm tra 2.100 điểm cuối trên 100 quỹ đạo theo ba quy trình và 225 điểm cuối bổ sung khi thay đổi hệ số ghép. Chương trình tính lại thống kê từ thời gian gốc, kiểm tra các thí nghiệm còn lại và tạo lại hình. Để đo thời gian cục bộ, dùng bản sao riêng và chạy `make` rồi `python -B compare.py` lần lượt trong `warm/`, `cold/` và `hybrid/`. Việc tạo lại có thể ghi đè các bảng.

## Cấu trúc kho mã

[gain](gain) · [envelope_demo](envelope_demo) · [gram](gram) — Kiểm tra hệ số, đường bao trên 491 điểm và ma trận Gram nguyên.

[scale](scale) · [networks](networks) · [asymmetric](asymmetric) — Mạng 10, 24 và 50 vị trí, cạnh có hoặc không có dấu và nhóm khác kích thước.

[warm](warm) · [cold](cold) · [hybrid](hybrid) — So sánh sáu phương pháp có hoặc không dùng chung điểm đầu và chín lịch kết hợp.

[bbtiny](bbtiny) · [pilot](pilot) · [verify_boundary.py](verify_boundary.py) · [figures.py](figures.py) — Phân hoạch không gian, điều khiển hạng thấp, phản ví dụ hữu tỷ và hình véc-tơ.

Trừ khi tài liệu riêng quy định khác, hệ số dấu phẩy động biểu thị đúng số nhị phân đã lưu. Ví dụ hai vị trí với cạnh 1/10 và tam giác có dấu dùng hệ số hữu tỷ. Dữ liệu là dữ liệu mô phỏng.
