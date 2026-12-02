"""Outward FLINT verifier for real single-mode Fock combs and cutoff erasure."""
import argparse
from decimal import Decimal
from fractions import Fraction
import json
from math import comb
from pathlib import Path
import re
import sys

from flint import acb_mat, arb, arb_mat, ctx, fmpq


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def rational(value):
    require(type(value) in (str, int, Decimal), "channel parameters and weights must be exact numbers")
    fraction = Fraction(value)
    return fmpq(fraction.numerator, fraction.denominator)


def sparse_supports(states, modulus):
    require(type(states) is list, "states must be an array")
    residues = []
    supports = []
    for state in states:
        require(type(state) is list, "each sparse state must be an array")
        entries = {}
        for term in state:
            require(type(term) is dict, "each sparse term must be an object")
            n, amplitude = term["n"], term["amp"]
            require(type(n) is int and n >= 0 and n not in entries,
                    "sparse occupations must be distinct nonnegative integers within a state")
            require(type(amplitude) is str and re.fullmatch(r"[+-]?[0-9]+", amplitude),
                    "sparse amplitudes must be signed integer strings")
            entries[n] = int(amplitude)
        support = {n: value for n, value in sorted(entries.items()) if value}
        occupied_residues = {n % modulus for n in support}
        require(len(occupied_residues) == 1, "each sparse state must occupy a single residue modulo 4")
        residues.append(occupied_residues.pop())
        supports.append(support)
    return residues, supports


def native_supports(residues, coefficients, modulus):
    require(type(residues) is list and type(coefficients) is list and len(residues) == len(coefficients),
            "native residues and amplitude vectors must be matching arrays")
    require(all(type(r) is int and 0 <= r < modulus for r in residues), "invalid native residue")
    supports = []
    for residue, integers in zip(residues, coefficients):
        require(type(integers) is list and all(type(value) is int for value in integers),
                "native amplitudes must be exact integers")
        supports.append({modulus*j + residue: value for j, value in enumerate(integers) if value})
    return supports


def parse(path):
    data = json.loads(path.read_text(encoding="utf-8"), parse_float=Decimal)
    require(type(data) is dict, "witness must be a JSON object")
    sparse_fields = {"m", "cutoff_M", "states"}
    native_fields = {"nu", "modulus", "output_cutoff", "residues", "integer_amplitudes"}
    sparse = bool(sparse_fields & data.keys())
    if sparse:
        require(not native_fields & data.keys(), "mixed sparse and native witness fields")
        nu = rational(data["m"])
        require(nu == 1, "sparse witnesses require bath occupation m=1")
        q, cutoff = 4, data["cutoff_M"]
    else:
        nu = rational(data["nu"])
        q, cutoff = data["modulus"], data["output_cutoff"]

    eta = rational(data["eta"])
    require(0 < eta < 1 and nu > 0, "invalid channel parameters")
    require(type(cutoff) is int and cutoff >= 0 and type(q) is int and q > 0,
            "cutoff and modulus must be integers")
    require(type(data["weights"]) is list, "weights must be an array")
    weights = [rational(weight) for weight in data["weights"]]
    require(sum(weights) == 1 and all(weight > 0 for weight in weights),
            "weights must sum exactly to one")

    if sparse:
        residues, supports = sparse_supports(data["states"], q)
    else:
        residues = data["residues"]
        supports = native_supports(residues, data["integer_amplitudes"], q)

    require(len(weights) == len(residues) >= 2, "invalid component count")
    require(len(set(residues)) == len(residues), "comb supports must have distinct residues")
    vectors = []
    for weight, support in zip(weights, supports):
        norm2 = sum(value*value for value in support.values())
        require(norm2 > 0, "a comb has zero norm")
        scale = arb(weight / norm2).sqrt()
        vectors.append({n: scale*value for n, value in support.items()})
    return eta, nu, q, cutoff, weights, residues, vectors


def powers(base, n):
    result = [arb(1)]
    for _ in range(n):
        result.append(result[-1]*base)
    return result


def factor_tables(eta, nu, maximum, cutoff):
    """Pure loss indexed by (input n, survivor j); amplifier by (output m, input j)."""
    gain = 1 + (1 - eta)*nu
    tau = eta/gain
    sqrt_tau = powers(arb(tau).sqrt(), maximum)
    sqrt_loss = powers(arb(1-tau).sqrt(), maximum)
    sqrt_add = powers(arb(gain-1).sqrt(), cutoff)
    inv_sqrt_gain = powers(1/arb(gain).sqrt(), cutoff+1)
    choose = [[arb(comb(n, j)).sqrt() for j in range(n+1)]
              for n in range(max(maximum, cutoff)+1)]
    loss = [[choose[n][j] * sqrt_loss[n-j] * sqrt_tau[j] for j in range(n+1)]
            for n in range(maximum+1)]
    amp = [[choose[m][j] * sqrt_add[m-j] * inv_sqrt_gain[m+1] for j in range(m+1)]
           for m in range(cutoff+1)]
    return loss, amp


def band_output(first, second, difference, loss, amp, cutoff):
    """Map the (n,n+d) input band to the (m,m+d) output band."""
    pairs = [(n, a*second[n+difference]) for n, a in first.items() if n+difference in second]
    if not pairs:
        return None
    last = min(max(n for n, _ in pairs), cutoff-difference)
    survived = [arb(0) for _ in range(last+1)]
    for n, amplitude in pairs:
        for j in range(min(n, last)+1):
            survived[j] += amplitude * loss[n][j] * loss[n+difference][j+difference]
    return [
        sum(survived[j] * amp[m][j] * amp[m+difference][j+difference]
            for j in range(min(m, last)+1))
        for m in range(cutoff-difference+1)
    ]


def matrices(eta, nu, q, cutoff, weights, residues, vectors):
    maximum = max(max(vector) for vector in vectors)
    loss, amp = factor_tables(eta, nu, maximum, cutoff)
    output_indices = [[b for b in range(cutoff+1) if b % q == charge] for charge in range(q)]
    joint_indices = [[(r, b) for r, residue in enumerate(residues) for b in range(cutoff+1)
                      if (b-residue) % q == charge] for charge in range(q)]
    b_where = {b: (charge, idx) for charge, indices in enumerate(output_indices)
               for idx, b in enumerate(indices)}
    rb_where = {item: (charge, idx) for charge, indices in enumerate(joint_indices)
                for idx, item in enumerate(indices)}
    receiver = [arb_mat(len(indices), len(indices)) for indices in output_indices]
    joint = [arb_mat(len(indices), len(indices)) for indices in joint_indices]
    erased = [arb(w) for w in weights]
    for r, first in enumerate(vectors):
        for s, second in enumerate(vectors):
            start = 0 if r == s else 1
            for difference in range(start, cutoff+1):
                band = band_output(first, second, difference, loss, amp, cutoff)
                if band is None:
                    continue
                for m, value in enumerate(band):
                    charge, i = rb_where[r, m]
                    other_charge, j = rb_where[s, m+difference]
                    require(charge == other_charge, "unexpected cross-charge term")
                    joint[charge][i, j] = joint[charge][j, i] = value
                    if r == s:
                        bcharge, k = b_where[m]
                        b_other, l = b_where[m+difference]
                        require(bcharge == b_other, "unexpected receiver charge")
                        receiver[bcharge][k, l] += value
                        if k != l:
                            receiver[bcharge][l, k] += value
                        if difference == 0:
                            erased[r] -= value
    require(all(value > 0 for value in erased), "erasure flag not strictly positive")
    return receiver, joint, sum(erased), erased


def trace(block):
    return sum(block[i, i] for i in range(block.nrows()))


def entropy(blocks, flags, expected_count):
    log_two = arb(2).log()
    values = list(flags)
    require(sum(trace(block) for block in blocks) + sum(flags) > 0, "nonphysical trace")
    require((sum(trace(block) for block in blocks) + sum(flags)).contains(1),
            "weighted matrix trace excludes 1")
    for number, block in enumerate(blocks):
        if not block.nrows():
            continue
        matrix = acb_mat(block)
        try:
            spectrum = matrix.eig(algorithm="vdhoeven_mourrain")
        except ValueError:
            spectrum = matrix.eig(algorithm="rump")
        roots = [root.real for root in spectrum]
        roots.sort(key=lambda root: root.mid())
        require(len(roots) == block.nrows() and all(a < b for a, b in zip(roots, roots[1:])),
                f"charge {number}: missing or overlapping eigenvalue enclosures")
        require(all(root.imag.is_finite() and root.imag.contains(0) for root in spectrum),
                f"charge {number}: an eigenvalue excludes the real axis")
        require(sum(roots).overlaps(trace(block)), f"charge {number}: spectral trace mismatch")
        values.extend(roots)
    require(len(values) == expected_count, "full eigenvalue count mismatch")
    require(sum(values).contains(1), "spectral trace excludes 1")
    require(all(value.is_finite() and 0 < value and value < 1 for value in values),
            "eigenvalue or flag outside strictly positive physical range")
    return -sum(value * value.log() for value in values)/log_two


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("witness", type=Path)
    parser.add_argument("--bits", type=int, default=192)
    parser.add_argument("--floor", help="Require a strict lower rate floor")
    args = parser.parse_args()
    if args.bits < 2:
        parser.error("--bits must be at least 2")
    ctx.prec = args.bits

    try:
        eta, nu, q, cutoff, weights, residues, vectors = parse(args.witness)
        print(f"eta={eta} nu={nu} modulus={q} input_max={max(map(max,vectors))} M={cutoff} bits={args.bits}",
              flush=True)
        receiver, joint, flag_b, flags_rb = matrices(eta, nu, q, cutoff, weights, residues, vectors)
        s_b = entropy(receiver, [flag_b], cutoff+2)
        s_rb = entropy(joint, flags_rb, len(weights)*(cutoff+2))
        rate = s_b-s_rb
        print(f"erasure total = {flag_b.str(25)}")
        print(f"S(B) = {s_b.str(32)} and S(RB) = {s_rb.str(32)} bits")
        print(f"cutoff-erasure coherent information = {rate.str(32)} bits/use")
        if args.floor is not None:
            floor = arb(args.floor)
            require(floor > 0 and rate > floor, "positive strict rate floor not enclosed")
            print(f"Certified strict lower bound {args.floor} qubits/use for unassisted capacity.")
    except (ArithmeticError, ValueError, ZeroDivisionError, KeyError) as error:
        print(f"Verification failed: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
