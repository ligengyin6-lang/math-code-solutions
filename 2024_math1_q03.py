import sympy as sp
import mpmath as mp

# ============================================================
# 2024 考研数学（一）第 3 题
# 题目：已知幂级数 Σ[n=0→∞] a_n·x^n 的和函数为 ln(2+x)，
#       则 Σ[n=0→∞] n·a_(2n) = ?
#       A. -1/6    B. -1/3    C. 1/6    D. 1/3
#
# 注意：和函数 ln(2+x) 的常数项为 a_0 = ln2（不为 0），
#       所以幂级数必须从 n = 0 写起，真题原题即为 n = 0 起。
#       求和号中 n = 0 那一项是 0·a_0 = 0，故 Σ[n=0→∞] 与
#       Σ[n=1→∞] 数值相同（都是 -1/6），但题面不能改写成 n = 1 起。
#
# 思路：和函数已知，先由
#           a_n = f^(n)(0) / n!      (n = 0, 1, 2, ...)
#       求出系数 a_n（含常数项 a_0），再专门取出下标为偶数的项算级数。
# ============================================================

x = sp.symbols("x", real=True)
n = sp.symbols("n", integer=True, positive=True)

f = sp.log(2 + x)


# ============================================================
# 第一部分：求系数 a_n
# ============================================================

NMAX = 8  # 先算前 8 个系数，用来观察规律

a = {}
for k in range(1, NMAX + 1):
    a[k] = sp.simplify(sp.diff(f, x, k).subs(x, 0) / sp.factorial(k))

print("前 8 个系数 a_n = f^(n)(0)/n! ：")
for k in range(1, NMAX + 1):
    print(f"  a_{k} = {a[k]}")

# 观察规律：a_n = (-1)^(n-1) / (n·2^n)
# 这个公式由 (ln(2+x))^(n) = (-1)^(n-1)·(n-1)! / (2+x)^n 得到
a_guess = (-1) ** (n - 1) / (n * 2 ** n)

guess_ok = all(
    sp.simplify(a[k] - a_guess.subs(n, k)) == 0
    for k in a
)
print("\n通项公式 a_n = (-1)^(n-1)/(n·2^n) 是否全部吻合：", guess_ok)
assert guess_ok

# ------------------------------------------------------------
# 独立核对：换一条路，用等比级数展开
# ln(2+x) = ln2 + ln(1 + x/2)
#         = ln2 + Σ[n=1→∞] (-1)^(n-1)·(x/2)^n / n
# 两种方法（求导法、展开法）结论一致，说明 a_n 没有算错
# ------------------------------------------------------------
series_coeffs = sp.series(f, x, 0, 101).removeO()
series_ok = all(
    sp.simplify(series_coeffs.coeff(x, k) - a_guess.subs(n, k)) == 0
    for k in range(1, 21)
)
print("用 ln(1+x/2) 展开法核对前 20 个系数：", series_ok)
assert series_ok


# ============================================================
# 第二部分：写出目标级数的通项
# ============================================================

# 题面求和从 n = 0 起，但 n = 0 项为 0·a_0 = 0，
# 所以把通项中的 n 换成 2n 再乘以 n 后，从 n = 1 起累加即可
term = sp.simplify(n * a_guess.subs(n, 2 * n))
print("\n目标级数的通项 n·a_(2n) =", term)
# 结果是 -1/(2·4^n)（n ≥ 1），即一个公比为 1/4 的等比数列

S = sp.summation(term, (n, 1, sp.oo))
print("符号求和的精确值 S =", S)
assert S == sp.Rational(-1, 6)


# ============================================================
# 第三部分：高精度数值复核
# 直接用 ln(1+x/2) 展开得到的系数累加前若干项，
# 不依赖上面的通项变形，看部分和是否收敛到 -1/6
# ============================================================

mp.mp.dps = 50

# 取展开式的前 100 个系数，a_k 的取值只用到偶数下标
# 注意：这些系数是精确有理数，必须用分子/分母分别转换，
# 若先转成浮点数再累加，误差会提前混进来
def to_mpf(value):
    """把 SymPy 的精确有理数按当前精度转成 mpmath 浮点数。"""
    q = sp.Rational(value)
    return mp.mpf(q.p) / mp.mpf(q.q)


coeff_num = {
    k: to_mpf(series_coeffs.coeff(x, k))
    for k in range(1, 101)
}

# 等比级数收敛很快，余项恰好是 1/(6·4^m)，
# 所以前 50 项的部分和已经准到 1e-31 量级
print("\n部分和 S_m = Σ[n=1→m] n·a_(2n) 的逼近过程：")
partial = mp.mpf(0)
rows = [1, 2, 5, 10, 20, 50]
for m in range(1, 51):
    partial += m * coeff_num[2 * m]
    if m in rows:
        print(
            f"  m = {m:>2}: S_m = {mp.nstr(partial, 20):<24}"
            f" 与 -1/6 之差 = {mp.nstr(partial - mp.mpf(-1) / 6, 3)}"
        )

target = mp.mpf(-1) / 6
print(f"\n-1/6 的高精度值        ：{mp.nstr(target, 30)}")
print(f"前 50 项部分和         ：{mp.nstr(partial, 30)}")
print(f"两者之差               ：{mp.nstr(partial - target, 3)}")

# 部分和与 -1/6 的差应为 1/(6·4^m)，m=50 时约为 2e-31
assert abs(partial - target) < mp.mpf("1e-29")


# ============================================================
# 第四部分：与四个选项比对
# ============================================================

options = {
    "A": sp.Rational(-1, 6),
    "B": sp.Rational(-1, 3),
    "C": sp.Rational(1, 6),
    "D": sp.Rational(1, 3),
}

answer = [k for k, v in options.items() if sp.simplify(v - S) == 0][0]

print("\n选项对照：")
for k, v in options.items():
    mark = "  ← 正确" if k == answer else ""
    print(f"  {k}. {v}{mark}")

print(f"\n结论：Σ[n=0→∞] n·a_(2n) = -1/6（n = 0 项为 0，故等于 Σ[n=1→∞]），选择 {answer}。")
