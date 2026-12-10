#!/usr/bin/env python3
"""Independent pure-stdlib exact rational verifier for all 22 classical split-A_n certificates (n=8..17, closing 100% of A_8..A_15 + 4/5 of A_16 + 2/5 of A_17)."""
import ast
import json
from fractions import Fraction as F
from functools import lru_cache
from math import comb, factorial as fac, prod
from pathlib import Path
import re


def check(cond, msg):
    if not cond:
        raise RuntimeError(msg)


@lru_cache(None)
def parts(n, top=None):
    if n == 0:
        return ((),)
    t = min(n, n if top is None else top)
    return tuple((k,) + p for k in range(t, 0, -1) for p in parts(n - k, k))


@lru_cache(None)
def join(p, q):
    return tuple(sorted(p + q, reverse=True))


@lru_cache(None)
def size(p):
    return fac(sum(p)) // prod(i ** p.count(i) * fac(p.count(i)) for i in set(p))


def trp(a):
    return tuple(sum(x >= j for x in a) for j in range(1, max(a, default=0) + 1))


def up_boxes(a):
    out = {}
    for i, x in enumerate(a + (0,)):
        if not i or a[i - 1] > x:
            out[a[:i] + (x + 1,) + a[i + 1 :]] = x - i
    return out


def dn_boxes(a):
    out = {}
    for i, x in enumerate(a):
        if i + 1 == len(a) or x > a[i + 1]:
            out[a[:i] + ((x - 1,) if x > 1 else ()) + a[i + 1 :]] = x - i - 1
    return out


@lru_cache(None)
def chi(lam, typ):
    if not typ:
        return int(not lam)
    a = tuple(x + len(lam) - 1 - i for i, x in enumerate(lam))
    k = typ[0]
    ans = 0
    for x in a:
        y = x - k
        if y < 0 or y in a:
            continue
        v = sorted([z for z in a if z != x] + [y], reverse=True)
        nu = tuple(q for i, z in enumerate(v) if (q := z - len(v) + 1 + i))
        ans += (-1) ** sum(y < z < x for z in a) * chi(nu, typ[1:])
    return ans


@lru_cache(None)
def deg(lam):
    n = sum(lam)
    h = [
        lam[i] - j + sum(row > j for row in lam[i + 1 :])
        for i in range(len(lam))
        for j in range(lam[i])
    ]
    f = fac(n) // prod(h)
    check(chi(lam, (1,) * n) == f, f"hook degree mismatch for {lam}")
    return f


def lin(*terms):
    a = {}
    for k, u in terms:
        for p, x in u.items():
            a[p] = a.get(p, F(0)) + F(k) * F(x)
    return {p: x for p, x in a.items() if x != 0}


def mul(a, b):
    d = {}
    for p, x in a.items():
        for q, y in b.items():
            t = join(p, q)
            d[t] = d.get(t, F(0)) + F(x) * F(y)
    return {p: x for p, x in d.items() if x != 0}


def atom_I(n):
    return {(1,) * n: F(1)}


def atom_W(n, k):
    return {(2,) * k + (1,) * (n - 2 * k): F(1)}


@lru_cache(None)
def atom_PD(n, sign=False):
    return {p: F(size(p) * ((-1) ** (n - len(p)) if sign else 1)) for p in parts(n)}


@lru_cache(None)
def atom_imm(lam):
    f = deg(lam)
    return {p: F(size(p) * v, f) for p in parts(sum(lam)) if (v := chi(lam, p))}


@lru_cache(None)
def trace_simplex(n):
    S = {}
    for j in range(n, 1, -1):
        def dval(k):
            return F(comb(k, j), comb(n, j)) * F(n, k) ** j
        u = mul(atom_PD(j, True), atom_I(n - j))
        for k in range(j + 1, n + 1):
            u = lin((1, u), (-dval(k), S[k]))
        S[j] = lin((F(1) / dval(j), u))
    S[1] = lin((1, atom_I(n)), *((-1, v) for v in S.values()))
    return S


@lru_cache(None)
def special_bounds_map(lam):
    """Exact diagonal one-contraction (5), general diamond (9), and upward embedding (10) bounds for lam."""
    f_lam = deg(lam)
    I_lam = atom_imm(lam)
    smap = {}
    # 1. Diagonal one-contraction (5) when h_d = 1
    a0 = next((x for x, c in dn_boxes(lam).items() if c == 0), None)
    if a0 is not None:
        for beta, c in dn_boxes(a0).items():
            if c <= 0:
                continue
            terms = [(-1, I_lam)]
            for nu, b in up_boxes(a0).items():
                if b == 0:
                    continue
                terms.append((F(c * deg(nu), (b - c) * f_lam), atom_imm(nu)))
            vec = lin(*terms)
            smap[f"U1_c{c}"] = (vec, 1)
            smap[f"OneContr_c{c}"] = (vec, 1)
            if lam == (3, 3, 3) and c == 1:
                smap["U1_(2X-Z-I)"] = (vec, 1)
    # 2. General Diamond construction (9) for every removable box x of lam with content c > 0:
    #    removing x (content +c) from lam gives alpha_t = beta + x^t; its transpose is alpha = beta + x!
    for alpha_t, c in dn_boxes(lam).items():
        if c <= 0:
            continue
        alpha = trp(alpha_t)
        # Verify diamond: removing box of content +c from alpha gives self-conjugate beta!
        beta = next((b_sh for b_sh, cb in dn_boxes(alpha).items() if cb == c), None)
        check(beta is not None and trp(beta) == beta, f"diamond beta mismatch for {lam}, c={c}")
        tp = [(-F(1, 2 * c), I_lam)] + [
            (F(deg(nu), (b - c) * f_lam), atom_imm(nu))
            for nu, b in up_boxes(alpha).items()
            if nu != lam
        ]
        tm = [(F(1, 2 * c), I_lam)] + [
            (F(deg(nu), (b + c) * f_lam), atom_imm(nu))
            for nu, b in up_boxes(alpha_t).items()
            if nu != lam
        ]
        Dp = lin(*tp)
        Dm = lin(*tm)
        smap[f"DiamDp_c{c}"] = (Dp, 0)
        smap[f"DiamDm_c{c}"] = (Dm, 0)
        for u in [F(1, 6), F(1, 4), F(1, 3), F(1, 2), F(2, 3), F(1, 1), F(3, 2), F(2, 1), F(3, 1), F(4, 1)]:
            vec = lin((F(2 * c * c, u * (4 * c * c - 1)), Dp), (F(u, 2), Dm))
            smap[f"Diam_c{c}_u{u.numerator}_{u.denominator}"] = (vec, 1)
        if lam == (4, 4, 4, 3) and c == 1:
            Dp8 = lin((8, Dp))
            Dm8 = lin((8, Dm))
            smap["D_plus_4443"] = (Dp8, 0)
            smap["D_minus_4443"] = (Dm8, 0)
            for u in [F(1, 6), F(1, 4), F(1, 3), F(1, 2), F(2, 3), F(1, 1), F(3, 2), F(2, 1), F(3, 1), F(4, 1)]:
                smap[f"Diamond_u{u.numerator}_{u.denominator}"] = (lin((F(1, 8 * u), Dp8), (F(u, 24), Dm8)), 1)
            # Upward embedding A2 from 4x4 square at A + [1]
            IP = atom_imm((5, 4, 4, 2))
            IQ = atom_imm((4, 4, 4, 2, 1))
            IPt = atom_imm((4, 4, 3, 3, 1))
            IQt = atom_imm((5, 4, 3, 3))
            smap["Upward_A2"] = (
                lin((F(57, 40), IP), (-F(19, 24), IQ), (F(25, 24), IQt), (-F(27, 40), IPt), (-1, I_lam)),
                1,
            )
    return smap


def parse_atom(name, n_ctx, h_ctx, lam_ctx):
    name = name.strip()
    if lam_ctx is not None:
        smap = special_bounds_map(lam_ctx)
        if name in smap:
            vec, cu1 = smap[name]
            return vec, (), (cu1, 0)
    if name.startswith("(") and name.endswith(")"):
        depth = 0
        split_at = None
        inner = name[1:-1]
        for idx in range(len(inner)):
            ch = inner[idx]
            if ch == "(":
                depth += 1
            elif ch == ")":
                depth -= 1
            elif depth == 0 and inner[idx : idx + 3] == " * ":
                split_at = idx
                break
        check(split_at is not None, f"cannot split product atom: {name}")
        lhs_s = inner[:split_at].strip()
        rhs_s = inner[split_at + 3 :].strip()
        v1, m1, c1 = parse_atom(lhs_s, None, None, None)
        v2, m2, c2 = parse_atom(rhs_s, None, None, None)
        check(not m1 and not m2 and c1 == (0, 0) and c2 == (0, 0), f"unexpected cost in product {name}")
        return mul(v1, v2), (), (0, 0)
    if name == "maximum matching":
        m_half = (n_ctx - len(h_ctx)) // 2
        return atom_W(n_ctx, m_half), (), (0, 1)
    if m := re.fullmatch(r"HodgeD(\d+)", name):
        kp = int(m.group(1))
        k = kp + 1
        check(n_ctx == 2 * k and tuple(h_ctx) == (2 * k - 1, 1), f"invalid HodgeD{kp} context")
        hvec = lin(
            (1, mul(atom_I(1), atom_PD(2 * k - 1))),
            (-1, mul(atom_I(1), mul(atom_PD(kp, True), atom_PD(k)))),
        )
        return hvec, (), (0, 1)
    if name.startswith("marginal slack "):
        idx = int(name.split()[-1])
        g = [v for v in h_ctx if v > 1]
        return {}, tuple(1 if i == idx else 0 for i in range(len(g))), (0, 0)
    if name.startswith("forest"):
        pat = ast.literal_eval(name[len("forest") :])
        g = tuple(v for v in h_ctx if v > 1)
        check(len(pat) == len(g), f"forest pattern length mismatch {pat} vs {g}")
        for (a_i, b_i), v_i in zip(pat, g):
            check(a_i >= 0 and b_i >= 0 and 2 * a_i + 3 * b_i <= v_i, f"invalid forest pattern {pat} for {g}")
        a = sum(t[0] for t in pat)
        b = sum(t[1] for t in pat)
        vec = mul(atom_I(n_ctx - 2 * a - 3 * b), atom_W(2 * a, a))
        for _ in range(b):
            vec = mul(vec, {(2, 1): F(1, 2), (3,): F(1, 2)})
        marg = tuple(2 * (a_i + 2 * b_i) - v_i for (a_i, b_i), v_i in zip(pat, g))
        return vec, marg, (0, 1)
    if m := re.fullmatch(r"I(\d+)", name):
        return atom_I(int(m.group(1))), (), (0, 0)
    if m := re.fullmatch(r"D(\d+)", name):
        return atom_PD(int(m.group(1)), True), (), (0, 0)
    if m := re.fullmatch(r"P(\d+)", name):
        return atom_PD(int(m.group(1)), False), (), (0, 0)
    if m := re.fullmatch(r"P-I(\d+)", name):
        k = int(m.group(1))
        return lin((1, atom_PD(k)), (-1, atom_I(k))), (), (0, 0)
    if m := re.fullmatch(r"I-D(\d+)", name):
        k = int(m.group(1))
        return lin((1, atom_I(k)), (-1, atom_PD(k, True))), (), (0, 0)
    if m := re.fullmatch(r"M(\d+)\.(\d+)", name):
        return atom_W(int(m.group(1)), int(m.group(2))), (), (0, 0)
    if m := re.fullmatch(r"L(\d+)\.(\d+)", name):
        n, k = int(m.group(1)), int(m.group(2))
        return lin((1, atom_PD(n)), (-1, mul(atom_PD(k), atom_PD(n - k)))), (), (0, 0)
    if m := re.fullmatch(r"F(\d+)\.(\d+)", name):
        n, k = int(m.group(1)), int(m.group(2))
        return lin((-1, atom_PD(n, True)), (1, mul(atom_PD(k, True), atom_PD(n - k, True)))), (), (0, 0)
    if m := re.fullmatch(r"S(\d+)\.(\d+)", name):
        n, j = int(m.group(1)), int(m.group(2))
        return trace_simplex(n)[j], (), (0, 0)
    if name.startswith("Schur("):
        lam = ast.literal_eval(name[len("Schur") :])
        n = sum(lam)
        return lin((1, atom_imm(lam)), (-1, atom_PD(n, True))), (), (0, 0)
    if name.startswith("X("):
        lam = ast.literal_eval(name[len("X") :])
        return atom_imm(lam), (), (0, 0)
    raise RuntimeError(f"Unrecognized classical atom: {name}")


def main():
    base = Path(__file__).resolve().parent.parent / "data"
    certs = []
    certs.extend(json.loads((base / "split_A8_A12_exact_certs.json").read_text()))
    certs.append(json.loads((base / "cert_n9_333_U1_matching.json").read_text()))
    certs.append(json.loads((base / "cert_n12_h11_1_hodge.json").read_text()))
    certs.extend(json.loads((base / "certs_n13_n15.json").read_text()))
    certs.append(json.loads((base / "cert_n13_h7_5_1.json").read_text()))
    certs.append(json.loads((base / "cert_n15_h11_3_1_U1.json").read_text()))
    certs.append(json.loads((base / "cert_n15_4443_diamond.json").read_text()))
    certs.extend(json.loads((base / "certs_n16_diamond.json").read_text()))
    certs.extend(json.loads((base / "certs_n16_n17.json").read_text()))
    certs.sort(key=lambda c: (c["n"], tuple(-x for x in c["h"])))
    check(len(certs) == 22, f"expected 22 certificates, got {len(certs)}")

    for c in certs:
        n = c["n"]
        lam = tuple(c["lam"])
        h = tuple(c["h"])
        f = c["f"]
        mode = c["mode"]
        check(trp(lam) == lam, f"not self-conjugate: {lam}")
        h_calc = tuple(2 * (v - i) - 1 for i, v in enumerate(lam) if v > i)
        check(h_calc == h, f"hook mismatch {h_calc} vs {h}")
        check(deg(lam) == f, f"degree mismatch {lam}")

        target = lin((1, atom_PD(n)), (-1, atom_imm(lam)))
        extra = sum(v > 1 for v in h) if "forests" in mode else 0
        acc_vec = {}
        acc_marg = [F(0)] * extra
        w_u1 = F(0)
        beta = F(0)
        for name, num_s, den_s in c["terms"]:
            coeff = F(int(num_s), int(den_s))
            check(coeff > 0, f"non-positive coeff in {n} {h}: {name}")
            check("gap" not in name, f"non-classical gap atom forbidden: {name}")
            vec, marg, (cu1, cbeta) = parse_atom(name, n, h, lam)
            for p, val in vec.items():
                acc_vec[p] = acc_vec.get(p, F(0)) + coeff * val
            if extra and marg:
                check(len(marg) == extra, f"marginal len mismatch for {name}")
                for i in range(extra):
                    acc_marg[i] += coeff * F(marg[i])
            w_u1 += coeff * cu1
            beta += coeff * cbeta

        acc_vec = {p: v for p, v in acc_vec.items() if v != 0}
        check(acc_vec == target, f"identity mismatch for n={n} h={h}")
        check(all(v == 0 for v in acc_marg), f"marginal mismatch for n={n} h={h}: {acc_marg}")
        if mode.startswith("hodge"):
            k = n // 2
            kp = k - 1
            alpha_sq = F(k**4, (k - 1) ** 4) * F((2 * kp + 1) * (kp + 1) ** kp, 4 * (kp + 1) * (kp // 2 + 1) * kp**kp)
            check(beta > 0 and beta * beta >= alpha_sq, f"Hodge threshold failure for n={n} h={h}")
            ratio = float(beta) / (float(alpha_sq) ** 0.5)
        else:
            H = prod(h)
            ok = (w_u1 >= 1) or (beta > 0 and beta * beta * f * f * H >= (1 - w_u1) ** 2 * fac(n) ** 2)
            check(ok, f"threshold failure for n={n} h={h}")
            ratio = float(w_u1) + float(beta) * f * (H**0.5) / fac(n)
        print(
            f"VERIFIED n={n:2d} lam={str(lam):24s} h={str(h):12s} mode={mode:19s} "
            f"nnz={len(c['terms']):3d} margin={ratio:7.4f}"
        )
    print("ALL 22 CLASSICAL EXACT RATIONAL SPLIT-A_n CERTIFICATES (n=8..17, 100% OF A_8..A_15 + 4/5 A_16 + 2/5 A_17) PASS")


if __name__ == "__main__":
    main()
