# Research and verification log

## Input provenance

The original work refined the public `ν=1, η=0.7818` rank-two witness from Mele et al. through progressively longer combs. The compact follow-up starts from the exact published 0.7800 and 0.7806 states, truncates each initial vector to the target length and renormalizes it. The original signed amplitudes and weights are available in the history directory and at the pinned commit. [Mele et al. public ancillary witness](https://arxiv.org/src/2607.27449v2/anc/Supplementary_data/data/nu1_low_eta_witness_v2.json) · [Original research log](https://github.com/eprnn/bosonic-thermal-capacity-witness/blob/607d24af951cba1d7cb4a2c90575ed751c779298/log.md)

## Repeat the optional compact search

The search uses Python 3.12 or later and the pinned NumPy and SciPy versions. It applies a fixed local Hessian preconditioner and L-BFGS-B. The floating-point search can vary across platforms. The sparse witness files fix the exact states independently of that variation.

```sh
python -m pip install -r requirements.txt -r requirements-search.txt
export OPENBLAS_NUM_THREADS=1
mkdir -p reproduced
python -B native_seed.py history/eta-7800.json reproduced/seed-7800.json
python -B native_seed.py history/eta-7806.json reproduced/seed-7806.json
python -B search_comb.py reproduced/seed-7800.json reproduced/candidate-7800-M140-J42.json --eta 0.7800 --cutoff 140 --teeth 42 --maxiter 1100 --whiten 1e-7
python -B search_comb.py reproduced/seed-7806.json reproduced/candidate-7806-M125-J34.json --eta 0.7806 --cutoff 125 --teeth 34 --maxiter 1200 --whiten 1e-7
```

- **0.7800.** The search reached its limit after 1,100 iterations and 1,265 evaluations, with floating-point objective `2.2926551040 × 10⁻¹⁰`. [Raw optimizer log](search/search-7800.txt)
- **0.7806.** The search reached its limit after 1,200 iterations and 1,334 evaluations, with floating-point objective `2.8792009724 × 10⁻⁹`. [Raw optimizer log](search/search-7806.txt)

On a replay with Python 3.14.10 and the pinned NumPy and SciPy versions, both seed files matched the original seeds byte for byte. The optimizer produced different amplitude vectors and weights. At 0.7800 the line search stopped after 401 iterations and FLINT certified a strict floor of `1.4 × 10⁻¹⁰` for the replay state. At 0.7806 it reached 1,200 iterations and FLINT certified `2.7 × 10⁻⁹` for the replay state. Use the bundled sparse witnesses to reproduce the stronger bounds reported below.

The optimizer converts its last retained best state to integer amplitude vectors and rational weights. Each mixture weight is its integer vector’s squared norm divided by the total squared norm. Conversion to the sparse witness schema preserves every occupied Fock index, signed integer amplitude and rational weight.

## Independent interval verification

Using `G=1+(1−η)ν` and `τ=η/G`, the code applies the Fock-basis Kraus formulas for pure loss at transmissivity `τ` and a quantum-limited amplifier at gain `G`. Finite input support and the output cutoff give finite retained-block sums. The erasure flag receives the trace difference. Phase covariance and the distinct input residue classes make its reference block diagonal. [Mele et al., Eqs. (S150)–(S157)](https://arxiv.org/html/2607.27449v2#S3.SS2)

The implementation evaluates the retained matrices in residue blocks, encloses the eigenvalues with FLINT, and uses outward-rounded ball arithmetic for both entropies. The strict floors `2.2 × 10⁻¹⁰` at 0.7800 and `2.8 × 10⁻⁹` at 0.7806 both pass at 192 and 256 bits. The test environment is Python 3.14.10, python-flint 0.9.0, and FLINT 3.6.0. [0.7800 output](flint_output.txt) · [0.7806 output](comparison/flint-7806.txt)

## Local official checker

The 34-term 0.7806 witness at cutoff 125 completed in 119.046 seconds and gave level A, L3 within the 180-second window. The separate 42-term 0.7800 witness at cutoff 140 reached the local time limit at 180.017 seconds. Its positive bound rests on the independent interval verification. [Local 0.7806 verdict](check_output.txt)

## Scope

The exact capacity, the positivity threshold, and optimality within the comb family remain open. The record of the two published control inputs is in [baseline/README.md](baseline/README.md).
