
from typing import List, Tuple

ALPHABET_SIZE = 26
A_CODE = ord('A')
a_code = ord('a')

def _shift_char(ch: str, shift: int) -> str:
    """Dịch vòng 1 ký tự theo shift (Caesar). Giữ nguyên không phải chữ."""
    if 'A' <= ch <= 'Z':
        return chr(A_CODE + (ord(ch) - A_CODE + shift) % ALPHABET_SIZE)
    if 'a' <= ch <= 'z':
        return chr(a_code + (ord(ch) - a_code + shift) % ALPHABET_SIZE)
    return ch

# ====== 1) Caesar (Substitution) ======
def caesar_encode(text: str, shift: int) -> str:
    """Mã hóa Caesar: mỗi chữ cái dịch sang phải 'shift' vị trí."""
    return ''.join(_shift_char(ch, shift) for ch in text)

def caesar_decode(ciphertext: str, shift: int) -> str:
    """Giải mã Caesar: dịch ngược lại 'shift' vị trí."""
    return ''.join(_shift_char(ch, -shift) for ch in ciphertext)

# ====== 2) Affine cipher: E(x) = (a*x + b) mod 26; D(x) = a^{-1} * (y - b) mod 26 ======
def _egcd(a: int, b: int) -> Tuple[int, int, int]:
    """Thuật toán Euclid mở rộng: trả về (g, x, y) sao cho ax + by = g = gcd(a,b)."""
    if b == 0:
        return (a, 1, 0)
    g, x1, y1 = _egcd(b, a % b)
    return (g, y1, x1 - (a // b) * y1)

def _modinv(a: int, m: int) -> int:
    """Nghịch đảo modulo m, nếu tồn tại."""
    g, x, _ = _egcd(a, m)
    if g != 1:
        raise ValueError("a và 26 phải nguyên tố cùng nhau để có nghịch đảo.")
    return x % m

def _affine_map_char(ch: str, a: int, b: int) -> str:
    """Ánh xạ chữ cái theo công thức Affine ở bước mã hóa."""
    if 'A' <= ch <= 'Z':
        x = ord(ch) - A_CODE
        y = (a * x + b) % ALPHABET_SIZE
        return chr(A_CODE + y)
    if 'a' <= ch <= 'z':
        x = ord(ch) - a_code
        y = (a * x + b) % ALPHABET_SIZE
        return chr(a_code + y)
    return ch

def affine_encode(text: str, a: int, b: int) -> str:
    """Mã hóa Affine. Yêu cầu gcd(a,26)=1."""
    if math.gcd(a, ALPHABET_SIZE) != 1:
        raise ValueError("Tham số a không hợp lệ (gcd(a,26) phải = 1).")
    return ''.join(_affine_map_char(ch, a, b) for ch in text)

def affine_decode(ciphertext: str, a: int, b: int) -> str:
    """Giải mã Affine: áp dụng nghịch đảo a^{-1} và trừ b."""
    a_inv = _modinv(a, ALPHABET_SIZE)
    out = []
    for ch in ciphertext:
        if 'A' <= ch <= 'Z':
            y = ord(ch) - A_CODE
            x = (a_inv * (y - b)) % ALPHABET_SIZE
            out.append(chr(A_CODE + x))
        elif 'a' <= ch <= 'z':
            y = ord(ch) - a_code
            x = (a_inv * (y - b)) % ALPHABET_SIZE
            out.append(chr(a_code + x))
        else:
            out.append(ch)
    return ''.join(out)

# ====== 3) Vigenère ======
def _vig_shift_from_key_char(kch: str) -> int:
    """Đổi 1 ký tự khóa -> shift (A/a = 0, B/b = 1, ...)."""
    if 'A' <= kch <= 'Z':
        return ord(kch) - A_CODE
    if 'a' <= kch <= 'z':
        return ord(kch) - a_code
    raise ValueError("Khóa Vigenère chỉ nên gồm chữ cái.")

def vigenere_encode(text: str, key: str) -> str:
    """Mã hóa Vigenère: mỗi chữ dịch theo ký tự khóa tương ứng (lặp khóa)."""
    if not key:
        raise ValueError("Khóa Vigenère không được rỗng.")
    shifts = [ _vig_shift_from_key_char(k) for k in key ]
    out = []
    j = 0  # chỉ tăng khi gặp chữ cái
    for ch in text:
        if ch.isalpha():
            out.append(_shift_char(ch, shifts[j % len(shifts)]))
            j += 1
        else:
            out.append(ch)
    return ''.join(out)

def vigenere_decode(ciphertext: str, key: str) -> str:
    """Giải mã Vigenère: dịch ngược theo khóa."""
    if not key:
        raise ValueError("Khóa Vigenère không được rỗng.")
    shifts = [ _vig_shift_from_key_char(k) for k in key ]
    out = []
    j = 0
    for ch in ciphertext:
        if ch.isalpha():
            out.append(_shift_char(ch, -shifts[j % len(shifts)]))
            j += 1
        else:
            out.append(ch)
    return ''.join(out)

# ====== 4) Hill (2x2) ======
import math

def _mat2_det(a: int, b: int, c: int, d: int) -> int:
    """Định thức ma trận 2x2: ad - bc (mod 26)."""
    return (a * d - b * c) % ALPHABET_SIZE

def _mat2_inv(a: int, b: int, c: int, d: int) -> Tuple[int, int, int, int]:
    """Nghịch đảo ma trận 2x2 modulo 26, nếu tồn tại."""
    det = _mat2_det(a, b, c, d)
    if math.gcd(det, ALPHABET_SIZE) != 1:
        raise ValueError("Ma trận khóa không khả nghịch modulo 26 (det không nguyên tố cùng 26).")
    inv_det = _modinv(det, ALPHABET_SIZE)
    # Nghịch đảo: (1/det) * [[d, -b], [-c, a]]
    return (
        ( inv_det * d) % ALPHABET_SIZE,
        (-inv_det * b) % ALPHABET_SIZE,
        (-inv_det * c) % ALPHABET_SIZE,
        ( inv_det * a) % ALPHABET_SIZE
    )

def _hill_clean_pairs(text: str) -> List[Tuple[int, int, str]]:
    """
    Chuẩn hóa: lấy chỉ chữ cái, giữ thông tin vị trí để lắp lại.
    Trả về danh sách các bộ (x, y, case_mask) cho từng cặp ký tự:
      - x, y là số 0..25
      - case_mask là chuỗi 2 ký tự chứa 'U' hoặc 'L' (hoa/thường) để khôi phục đúng dạng chữ.
    Nếu số chữ lẻ -> thêm 'X' (hoặc 'x' tùy mask cuối) để đủ cặp.
    """
    letters = []
    case_mask = []
    for ch in text:
        if ch.isalpha():
            if ch.isupper():
                letters.append(ord(ch) - A_CODE)
                case_mask.append('U')
            else:
                letters.append(ord(ch) - a_code)
                case_mask.append('L')
    # Điền X nếu lẻ
    if len(letters) % 2 == 1:
        # chọn mask cuối cùng để giữ đồng nhất (mặc định chữ thường nếu rỗng)
        last_mask = case_mask[-1] if case_mask else 'L'
        letters.append(ord('X') - A_CODE)  # 23
        case_mask.append(last_mask)
    # Gom cặp
    pairs = []
    for i in range(0, len(letters), 2):
        x, y = letters[i], letters[i+1]
        pairs.append((x, y, ''.join(case_mask[i:i+2])))
    return pairs

def _apply_case(val: int, mask_ch: str) -> str:
    """Chuyển số 0..25 về chữ cái theo mask 'U' (hoa) hoặc 'L' (thường)."""
    if mask_ch == 'U':
        return chr(A_CODE + val)
    return chr(a_code + val)

def hill_encode(text: str, key: Tuple[int, int, int, int]) -> str:
    """Mã hóa Hill 2x2 với khóa (a,b,c,d). Bỏ qua ký tự không phải chữ cái."""
    a,b,c,d = key
    out = []
    pairs = _hill_clean_pairs(text)
    pi = 0
    for ch in text:
        if ch.isalpha():
            # Lấy thành phần tiếp theo trong pairs
            if pi % 2 == 0:
                x, y, mask = pairs[pi//2]
                # Nhân ma trận [[a b],[c d]] * [x;y] (mod 26)
                u = (a*x + b*y) % ALPHABET_SIZE
                v = (c*x + d*y) % ALPHABET_SIZE
                # Xuất u theo mask[0]
                out.append(_apply_case(u, mask[0]))
            else:
                # dùng cùng cặp đã tính
                x, y, mask = pairs[pi//2]
                v = (c*x + d*y) % ALPHABET_SIZE
                out.append(_apply_case(v, mask[1]))
            pi += 1
        else:
            out.append(ch)
    return ''.join(out)

def hill_decode(ciphertext: str, key: Tuple[int, int, int, int]) -> str:
    """Giải mã Hill 2x2: dùng nghịch đảo ma trận khóa."""
    a,b,c,d = key
    ai, bi, ci, di = _mat2_inv(a,b,c,d)
    out = []
    pairs = _hill_clean_pairs(ciphertext)
    pi = 0
    for ch in ciphertext:
        if ch.isalpha():
            if pi % 2 == 0:
                x, y, mask = pairs[pi//2]
                u = (ai*x + bi*y) % ALPHABET_SIZE
                v = (ci*x + di*y) % ALPHABET_SIZE
                out.append(_apply_case(u, mask[0]))
            else:
                x, y, mask = pairs[pi//2]
                v = (ci*x + di*y) % ALPHABET_SIZE
                out.append(_apply_case(v, mask[1]))
            pi += 1
        else:
            out.append(ch)
    return ''.join(out)

# ====== Dispatcher tiện lợi cho giao diện ======
def encode(cipher: str, text: str, **kwargs) -> str:
    """
    Mã hóa theo loại 'cipher': 'caesar' | 'affine' | 'vigenere' | 'hill'.
    - caesar: cần shift
    - affine: cần a, b (gcd(a,26)=1)
    - vigenere: cần key (chuỗi chữ)
    - hill: cần key=(a,b,c,d)
    """
    c = cipher.lower()
    if c == 'caesar':
        return caesar_encode(text, kwargs.get('shift', 0))
    if c == 'affine':
        return affine_encode(text, kwargs['a'], kwargs['b'])
    if c == 'vigenere':
        return vigenere_encode(text, kwargs['key'])
    if c == 'hill':
        return hill_encode(text, kwargs['key'])
    raise ValueError("Loại mã không hỗ trợ.")

def decode(cipher: str, text: str, **kwargs) -> str:
    """Tương tự encode nhưng để giải mã."""
    c = cipher.lower()
    if c == 'caesar':
        return caesar_decode(text, kwargs.get('shift', 0))
    if c == 'affine':
        return affine_decode(text, kwargs['a'], kwargs['b'])
    if c == 'vigenere':
        return vigenere_decode(text, kwargs['key'])
    if c == 'hill':
        return hill_decode(text, kwargs['key'])
    raise ValueError("Loại mã không hỗ trợ.")

# ====== Kiểm thử nhanh ======
if __name__ == "__main__":
    sample = "Hom qua em dep lam! 123"
    print("=== Caesar ===")
    c = caesar_encode(sample, 3)
    print("E:", c)
    print("D:", caesar_decode(c, 3))

    print("\n=== Affine (a=5,b=8) ===")
    c = affine_encode(sample, 5, 8)
    print("E:", c)
    print("D:", affine_decode(c, 5, 8))

    print("\n=== Vigenère (key='LEMON') ===")
    c = vigenere_encode(sample, "LEMON")
    print("E:", c)
    print("D:", vigenere_decode(c, "LEMON"))

    print("\n=== Hill 2x2 (key=(3,3,2,5)) ===")
    hill_key = (3,3,2,5)  # det = 3*5-3*2 = 9 -> gcd(9,26)=1 => hợp lệ
    c = hill_encode(sample, hill_key)
    print("E:", c)
    print("D:", hill_decode(c, hill_key))
