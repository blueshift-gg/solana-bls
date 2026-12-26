#!/usr/bin/env python3
"""Generates crates/bls/src/fp29_gen.rs: fully unrolled Montgomery arithmetic
for BLS12-381 Fp in 14 x 29-bit limbs (R = 2^406), product scanning (FIPS)
with lazy carries. Run from the crate root: python3 gen/fp29.py > src/fp29_gen.rs

Bound: every column accumulates at most 14 a*b and 14 m*p terms, each < 2^58,
plus a carry < 2^35, so acc < 28 * 2^58 + 2^35 < 2^63 (squaring: 7 doubled
cross terms < 2^59, one square, 14 m*p terms: < 29 * 2^58). mont_mul also
accepts one operand with limbs < 2^30 (columns < 42 * 2^58 < 2^64).

The Fp2 kernels split Montgomery multiplication into unreduced column
products (prod, prod_kara) and reductions of their combinations (redc_diff
for a0 b0 - a1 b1, signed; redc_cross for the Karatsuba cross term).

All input limbs (and the stored m digits) are read through a volatile load:
otherwise LLVM caches them in spill slots or turns product scanning into
operand scanning with spilled column sums, both of which cost extra
instructions on the two-operand SBF ISA (~25% slower).
"""

W, N = 29, 14
MASK = (1 << W) - 1
P = 0x1A0111EA397FE69A4B1BA7B6434BACD764774B84F38512BF6730D2A0F6B0F6241EABFFFEB153FFFFB9FEFFFFFFFFAAAB
PL = [(P >> (W * i)) & MASK for i in range(N)]
assert sum(l << (W * i) for i, l in enumerate(PL)) == P
PINV = (-pow(P, -1, 1 << W)) % (1 << W)


def column_terms(i, prod):
    """a*b (or square) terms of column i, plus m*p terms with j < min(i, N)."""
    terms = prod(i)
    for j in range(max(0, i - N + 1), min(i, N)):
        if i - j < N:
            terms.append(f"ld(&m, {j}) * {PL[i - j]}")
    return terms


def mul_prod(i):
    return [f"ld(a, {j}) * ld(b, {i - j})" for j in range(max(0, i - N + 1), min(i, N - 1) + 1)]


def sqr_prod(i):
    t = []
    for j in range(max(0, i - N + 1), min(i, N - 1) + 1):
        k = i - j
        if j < k:
            t.append(f"ld(&d, {j}) * ld(a, {k})")
        elif j == k:
            t.append(f"ld(a, {j}) * ld(a, {j})")
    return t


def redc_prod(i):
    return [f"ld(a, {i})"] if i < N else []


def emit(name, doc, sig, prod, pre=""):
    out = [f"/// {doc}", "#[inline(never)]", f"pub(crate) fn {name}{sig} -> [u64; {N}] {{"]
    if pre:
        out.append(pre)
    out.append("    let mut r = [0u64; 14];")
    out.append("    let mut m = [0u64; 14];")
    out.append("    let mut acc: u64 = 0;")
    for i in range(2 * N - 1):
        terms = column_terms(i, prod)
        if terms:
            out.append(f"    acc += {' + '.join(terms)};")
        if i < N:
            out.append(f"    let mi = acc.wrapping_mul({PINV}) & {MASK};")
            out.append(f"    m[{i}] = mi;")
            out.append(f"    acc += mi * {PL[0]};")
            out.append(f"    acc >>= {W};")
        else:
            out.append(f"    r[{i - N}] = acc & {MASK};")
            out.append(f"    acc >>= {W};")
    out.append(f"    r[{N - 1}] = acc;")
    out.append("    r")
    out.append("}")
    return "\n".join(out)


R = 1 << (W * N)
R2L = [((R * R % P) >> (W * i)) & MASK for i in range(N)]
R3L = [((R * R * R % P) >> (W * i)) & MASK for i in range(N)]


def from_u512_prod(i):
    """v = l + h R (l: limbs 0..13, h: limbs 14..17); columns of l R2 + h R3
    with the constants as immediates."""
    t = [f"ld(v, {j}) * {R2L[i - j]}" for j in range(max(0, i - N + 1), min(i, N - 1) + 1) if R2L[i - j]]
    t += [f"ld(v, {N + j}) * {R3L[i - j]}" for j in range(max(0, i - N + 1), min(i, 3) + 1) if R3L[i - j]]
    return t


def emit_prod(name, doc, sig, prod):
    out = [f"/// {doc}", "#[inline(never)]", f"pub(crate) fn {name}{sig} -> [u64; {2 * N - 1}] {{"]
    if prod is not None:
        out.append(f"    [")
        for i in range(2 * N - 1):
            out.append(f"        {' + '.join(prod(i))},")
        out.append("    ]")
    else:
        H = N // 2
        out.append(f"    let sa: [u64; {H}] = core::array::from_fn(|i| a[i] + a[i + {H}]);")
        out.append(f"    let sb: [u64; {H}] = core::array::from_fn(|i| b[i] + b[i + {H}]);")
        def half(x, y, ox, oy, k):
            return [f"ld(&{x}, {j + ox}) * ld(&{y}, {k - j + oy})".replace("&a,", "a,").replace("&b,", "b,") for j in range(max(0, k - H + 1), min(k, H - 1) + 1)]
        for k in range(2 * H - 1):
            out.append(f"    let lo{k} = {' + '.join(half('a', 'b', 0, 0, k))};")
            out.append(f"    let hi{k} = {' + '.join(half('a', 'b', H, H, k))};")
            out.append(f"    let md{k} = {' + '.join(half('sa', 'sb', 0, 0, k))} - lo{k} - hi{k};")
        cols = []
        for i in range(2 * N - 1):
            t = []
            if i < 2 * H - 1: t.append(f"lo{i}")
            if 0 <= i - H < 2 * H - 1: t.append(f"md{i - H}")
            if 0 <= i - 2 * H < 2 * H - 1: t.append(f"hi{i - 2 * H}")
            cols.append(" + ".join(t))
        out.append("    [")
        for c in cols:
            out.append(f"        {c},")
        out.append("    ]")
    out.append("}")
    return "\n".join(out)


def emit_redc_wide(name, ty, doc, args=None, col=None):
    args = args or f"t: &[{ty}; {2 * N - 1}]"
    col = col or (lambda i: f"ld(t, {i})")
    out = [f"/// {doc}", "#[inline(never)]", f"pub(crate) fn {name}({args}) -> [{ty}; {N}] {{"]
    out.append(f"    let mut r = [0{ty}; {N}];")
    out.append(f"    let mut m = [0{ty}; {N}];")
    out.append(f"    let mut acc: {ty} = 0;")
    for i in range(2 * N - 1):
        terms = [col(i)]
        for j in range(max(0, i - N + 1), min(i, N)):
            if i - j < N:
                terms.append(f"ld(&m, {j}) * {PL[i - j]}")
        out.append(f"    acc += {' + '.join(terms)};")
        if i < N:
            out.append(f"    let mi = acc.wrapping_mul({PINV}) & {MASK};")
            out.append(f"    m[{i}] = mi;")
            out.append(f"    acc += mi * {PL[0]};")
        else:
            out.append(f"    r[{i - N}] = acc & {MASK};")
        out.append(f"    acc >>= {W};")
    out.append(f"    r[{N - 1}] = acc;")
    out.append("    r")
    out.append("}")
    return "\n".join(out)


print("// @generated by gen/fp29.py -- do not edit by hand.")
print("//! Unrolled Montgomery kernels (14 x 29-bit limbs, R = 2^406). Inputs are")
print("//! normalized limbs of values < p; outputs are normalized and < 2p.")
print("#![allow(clippy::all, unused_parens)]")
print()
print("/// Volatile limb load: stops LLVM from caching limbs in spill slots, which")
print("/// costs an extra move per product on the two-operand SBF ISA.")
print("#[inline(always)]")
print("fn ld<T: Copy, const K: usize>(x: &[T; K], i: usize) -> T {")
print("    // SAFETY: callers pass constant in-bounds indices.")
print("    unsafe { core::ptr::read_volatile(x.as_ptr().add(i)) }")
print("}")
print()
print(f"/// p in 29-bit limbs (little-endian).")
print(f"pub(crate) const P: [u64; {N}] = {PL};")
print(f"/// -p^-1 mod 2^29.")
print(f"pub(crate) const PINV: u64 = {PINV};")
print()
print(emit("mont_mul", "a * b * R^-1 mod p (result < 2p).", "(a: &[u64; 14], b: &[u64; 14])", mul_prod))
print()
print(emit("mont_sqr", "a^2 * R^-1 mod p (result < 2p); doubled cross products.", "(a: &[u64; 14])", sqr_prod,
           pre="    let d: [u64; 14] = core::array::from_fn(|i| a[i] << 1);"))
print()
print(emit_prod("prod", "Schoolbook product columns of a * b (no carries; each < 14 * 2^58 for normalized inputs, < 14 * 2^60 for limbs < 2^30).", "(a: &[u64; 14], b: &[u64; 14])", mul_prod))
print()
print(emit_prod("prod_kara", "Karatsuba (7 x 7 split) product columns of a * b, normalized inputs.", "(a: &[u64; 14], b: &[u64; 14])", None))
print()
W27 = f"[u64; {2 * N - 1}]"
print(emit_redc_wide("redc_diff", "i64", "REDC of t0 - t1 (product columns of normalized inputs): limbs 0..12 normalized, limb 13 signed; value in (-p, 2p).",
                     f"t0: &{W27}, t1: &{W27}", lambda i: f"(ld(t0, {i}) as i64 - ld(t1, {i}) as i64)"))
print()
print(emit_redc_wide("redc_cross", "u64", "REDC of t2 - t0 - t1 where t2 = (a0 + a1)(b0 + b1): the Karatsuba cross term, columnwise non-negative and < 28 * 2^58; result < 2p normalized.",
                     f"t0: &{W27}, t1: &{W27}, t2: &{W27}", lambda i: f"(ld(t2, {i}) - ld(t0, {i}) - ld(t1, {i}))"))
print()
print(emit("mont_from_u512", "Montgomery form of a 522-bit v (18 limbs) < 2^512: (l R2 + h R3) R^-1 with v = l + h R. Columns < 32 * 2^58; result <= 2p.", "(v: &[u64; 18])", from_u512_prod))
print()
print(emit("mont_redc", "a * R^-1 mod p (result < 2p): out of Montgomery form.", "(a: &[u64; 14])", redc_prod))
