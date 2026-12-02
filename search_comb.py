"""Numerical proposal search for single-mode real Fock combs."""
from argparse import ArgumentParser
from dataclasses import dataclass
from fractions import Fraction
import json
from math import comb
from pathlib import Path
from time import monotonic

import numpy as np
from scipy.optimize import minimize
from scipy.special import betainc


LOG_TWO = np.log(2.0)


@dataclass
class Band:
    r: int
    s: int
    d: int
    native_first: np.ndarray
    native_second: np.ndarray
    output_first: np.ndarray
    output_second: np.ndarray
    kernel: np.ndarray


class Model:
    def __init__(self, eta, nu, modulus, residues, lengths, cutoff):
        gain = 1 + (1 - eta)*nu
        tau = eta/gain
        self.residues, self.cutoff = residues, cutoff
        self.rank, self.size = len(residues), cutoff+1
        self.joint_size = self.rank*self.size
        self.lengths = lengths
        self.splits = np.cumsum([0]+lengths)
        self.numbers = [modulus*np.arange(n)+r for r, n in zip(residues, lengths)]
        self.locations = [{n: self.splits[r]+j for j, n in enumerate(nums)}
                          for r, nums in enumerate(self.numbers)]
        nmax = max(map(max, self.numbers))
        loss = np.zeros((nmax+1,nmax+1))
        amp = np.zeros((self.size,self.size))
        erasures = np.ones(nmax+1)
        cutoff_survival_tail = betainc(cutoff - np.arange(self.size) + 1,
                                      np.arange(self.size) + 1, 1-1/gain)
        for n in range(nmax+1):
            j = np.arange(n+1)
            loss[n, :n+1] = (np.sqrt([float(comb(n,k)) for k in j]) *
                            np.sqrt(1-tau)**(n-j)*np.sqrt(tau)**j)
            nret = min(n, cutoff)+1
            erasures[n] = (np.dot(loss[n,:nret]**2, cutoff_survival_tail[:nret]) +
                           np.sum(loss[n,nret:]**2))
        for m in range(self.size):
            j = np.arange(m+1)
            amp[m,:m+1] = (np.sqrt([float(comb(m,k)) for k in j]) *
                          np.sqrt(gain-1)**(m-j)/np.sqrt(gain)**(m+1))
        self.erasures = [erasures[nums] for nums in self.numbers]
        self.receiver_charges = [np.arange(c, self.size, modulus) for c in range(modulus)]
        self.joint_charges = [np.array([r*self.size+b for r, residue in enumerate(residues)
                                       for b in range(self.size) if (b-residue)%modulus == c])
                              for c in range(modulus)]
        self.bands = []
        for r, first in enumerate(self.locations):
            for s, second in enumerate(self.locations):
                for d in range(0 if r == s else 1, self.size):
                    n = np.asarray([n for n in first if n+d in second], dtype=int)
                    if not n.size:
                        continue
                    m = np.arange(self.size-d)
                    j = np.arange(min(n.max(),cutoff-d)+1)
                    L = loss[n[:,None],j] * loss[n[:,None]+d,j+d]
                    A = amp[m[:,None],j] * amp[m[:,None]+d,j+d]
                    self.bands.append(Band(r,s,d, np.array([first[i] for i in n]),
                                           np.array([second[i+d] for i in n]), m,m+d,A@L.T))

    def spectra(self, matrix, indices):
        entropy = 0.0
        gradient = np.zeros_like(matrix)
        for group in indices:
            if not len(group):
                continue
            loc = np.ix_(group, group)
            eigs, vectors = np.linalg.eigh(matrix[loc])
            if eigs[0] < -1e-12:
                raise ArithmeticError("nonphysical floating spectrum")
            logs = np.log(np.maximum(eigs, 1e-26))
            entropy -= np.dot(np.maximum(eigs,0), logs) / LOG_TWO
            gradient[loc] = (vectors*(-(1+logs)/LOG_TWO)) @ vectors.T
        return entropy, gradient

    def objective(self, raw):
        norm = np.linalg.norm(raw)
        x = raw/norm
        B = np.zeros((self.size, self.size))
        RB = np.zeros((self.joint_size, self.joint_size))
        for band in self.bands:
            m,p = band.output_first, band.output_second
            y = band.kernel @ (x[band.native_first]*x[band.native_second])
            if band.r == band.s:
                B[m,p] += y
                if band.d:
                    B[p,m] += y
            i,j = m+band.r*self.size, p+band.s*self.size
            RB[i,j] = RB[j,i] = y
        flag = np.array([np.dot(x[a:b]**2, self.erasures[r])
                         for r, (a,b) in enumerate(zip(self.splits,self.splits[1:]))])
        sb, gb = self.spectra(B, self.receiver_charges)
        sr, gr = self.spectra(RB, self.joint_charges)
        flag_total = flag.sum()
        log_flags = np.log(np.maximum(flag, 1e-300))
        flag_derivative = (log_flags - np.log(flag_total))/LOG_TWO
        rate = sb-sr+(np.dot(flag,log_flags)-flag_total*np.log(flag_total))/LOG_TWO
        grad = np.zeros_like(x)
        for band in self.bands:
            m,p = band.output_first, band.output_second
            i,j = m+band.r*self.size, p+band.s*self.size
            d = (gb[m,p] if band.r == band.s else 0)-gr[i,j]
            weighted = (1+bool(band.d))*(band.kernel.T@d)
            f,s = band.native_first, band.native_second
            np.add.at(grad, f, weighted*x[s])
            np.add.at(grad, s, weighted*x[f])
        for r, (a,b) in enumerate(zip(self.splits,self.splits[1:])):
            grad[a:b] += 2*flag_derivative[r]*self.erasures[r]*x[a:b]
        grad = (grad-np.dot(x,grad)*x)/norm
        return rate, grad


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("seed", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--eta", type=Fraction, required=True)
    parser.add_argument("--cutoff", type=int, default=115)
    parser.add_argument("--teeth", type=int, default=30)
    parser.add_argument("--maxiter", type=int, default=300)
    parser.add_argument("--perturb", type=float, default=0.0)
    parser.add_argument("--random-seed", type=int, default=0)
    parser.add_argument("--whiten", type=float, help="Positive eigenvalue floor for local Hessian preconditioning")
    args = parser.parse_args()
    if args.teeth < 2 or args.cutoff < 4 or args.maxiter < 1:
        parser.error("require positive dimensions and iteration budget")
    source = json.loads(args.seed.read_text())
    res = source["residues"]
    nu = Fraction(source["nu"])
    model = Model(float(args.eta), float(nu), source["modulus"], res,
                  [args.teeth]*len(res), args.cutoff)
    x = []
    rng = np.random.default_rng(args.random_seed)
    for weight, row in zip(source["weights"], source["integer_amplitudes"]):
        vec = np.zeros(args.teeth)
        kept = row[:args.teeth]
        vec[:len(kept)] = np.array(kept, dtype=float)
        vec /= np.linalg.norm(vec)
        x.extend(np.sqrt(float(Fraction(weight)))*vec)
    x = np.asarray(x) + args.perturb*rng.standard_normal(len(x))
    direction = rng.standard_normal(len(x))
    direction /= np.linalg.norm(direction)
    base, grad = model.objective(x)
    directional = grad @ direction
    differences = [
        (model.objective(x+eps*direction)[0]-model.objective(x-eps*direction)[0])/(2*eps)
        for eps in (1e-5, 1e-6, 1e-7)
    ]
    error = min(abs(directional-value) for value in differences)
    print(f"seed rate={base:.16g} gradient direction={directional:.8g} "
          f"finite differences={differences}", flush=True)
    if error > 5e-8 + 1e-3*abs(directional):
        raise ArithmeticError("gradient directional check failed")

    scale = 1e8
    best = [base, x.copy()]
    transform = None
    if args.whiten is not None:
        if args.whiten <= 0:
            parser.error("--whiten must be positive")
        delta = 2e-7
        axes = np.eye(x.size)
        hessian = np.column_stack([
            (model.objective(x+delta*axis)[1]-model.objective(x-delta*axis)[1])/(2*delta)
            for axis in axes
        ])
        eig, axes = np.linalg.eigh((hessian+hessian.T)/2)
        transform = axes / np.sqrt(np.maximum(np.abs(eig), args.whiten))
        print(f"local Hessian spectrum from {eig[0]:.6g} to {eig[-1]:.6g}", flush=True)

    def proposal(proposal_coordinates):
        raw = x + transform @ proposal_coordinates if transform is not None else proposal_coordinates
        rate, gradient = model.objective(raw)
        if rate > best[0]:
            best[:] = [rate,raw.copy()]
        if transform is not None:
            gradient = transform.T @ gradient
        return -scale*rate, -scale*gradient

    start = monotonic()
    initial = np.zeros_like(x) if transform is not None else x
    res = minimize(proposal, initial, method="L-BFGS-B", jac=True,
                   options={"maxiter":args.maxiter, "ftol":1e-14, "gtol":1e-7,"maxls":30})
    print(f"best={best[0]:.16g} iterations={res.nit} evaluations={res.nfev} "
          f"termination={res.message} elapsed={monotonic()-start:.3f}s", flush=True)
    coeffs = np.rint(1e13*best[1]/np.linalg.norm(best[1]))
    rows = [[int(v) for v in coeffs[a:b]] for a,b in zip(model.splits,model.splits[1:])]
    norms = [sum(v*v for v in row) for row in rows]
    payload = {"provenance": "Local L-BFGS-B refinement seeded from " + args.seed.name,
               "eta": str(args.eta), "nu": str(nu), "modulus":source["modulus"],
               "residues":source["residues"], "integer_amplitudes":rows,
               "weights":[str(Fraction(n,sum(norms))) for n in norms],
               "output_cutoff":args.cutoff}
    args.output.write_text(json.dumps(payload,indent=2)+"\n")


if __name__ == "__main__":
    main()
