# Research and verification log

## Input provenance

The starting point was the public `ν=1, η=0.7818` rank-two witness from Mele et al. The source vectors are represented as exact decimal rationals, scaled separately to integer vectors, then normalized. The source's odd-residue probability and its complement give the two exact mixture probabilities. [Public ancillary witness](https://arxiv.org/src/2607.27449v2/anc/Supplementary_data/data/nu1_low_eta_witness_v2.json)

Starting from that 30-term pair, a floating-point L-BFGS-B search adjusted both comb amplitudes and mixture weights. The continuation used 35 terms per comb at `η=.7815`, 40 at `η=.7810`, and 46 at `η=.7806`. The final search extended the 46-tooth state to 54 teeth per residue and used cutoff 185 at `η=.7800`. After 1,363 iterations and 1,690 evaluations, the optimizer stopped with an abnormal line-search status. Its floating-point objective was about 1.778 × 10⁻¹¹. The exact rounded state was checked independently of that termination status. The search output was converted to integer amplitude vectors and rational weights. Each weight equals its integer vector’s squared norm divided by the total squared norm.

## Reproduce the input search

The optional optimizer uses NumPy and SciPy. A different numerical library or platform can produce different search candidates. The corresponding exact witness JSON suffices for verifying each claim.

```sh
python -m pip install -r requirements-search.txt
export OPENBLAS_NUM_THREADS=1
python -B search_comb.py baseline/mele-et-al-07818.json witness-native-78150-W7.json --eta 0.7815 --cutoff 125 --teeth 35 --maxiter 850 --whiten 1e-7
python -B search_comb.py witness-native-78150-W7.json witness-native-78100-W7.json --eta 0.7810 --cutoff 145 --teeth 40 --maxiter 1500 --whiten 1e-7
python -B search_comb.py witness-native-78100-W7.json witness-native-78060-cont.json --eta 0.7806 --cutoff 165 --teeth 46 --maxiter 1800 --whiten 1e-7
python -B search_comb.py witness-native-78060-cont.json witness-native-78000-last.json --eta 0.7800 --cutoff 185 --teeth 54 --maxiter 2200 --whiten 1e-7
```

## Certificate calculation

The verification is independent of the optimizer. Using `G=1+(1−η)ν` and `τ=η/G`, the code applies the Fock-basis Kraus formulas for pure loss at transmissivity `τ` and a quantum-limited amplifier at gain `G`. Finite input support and the output cutoff give finite retained-block sums. The erasure flag receives the trace difference. Phase covariance and the distinct input residue classes make its reference block diagonal. [Mele et al., Eqs. (S150)–(S157)](https://arxiv.org/html/2607.27449v2#S3.SS2)

The implementation evaluates the retained matrices in residue blocks, encloses the eigenvalues with FLINT, and uses outward-rounded ball arithmetic for both entropies. The authoritative calculation uses the exact stronger input in `comparison/eta-7800.json`. Both 192-bit and 256-bit runs verify the strict floor `1.77 × 10⁻¹¹` qubits per use. The printed central value is about `1.77597491650147 × 10⁻¹¹`. Test environment was Python 3.14.10, python-flint 0.9.0, and FLINT 3.6.0.

## Independent cross-check

A second implementation exponentiated the number-conserving beam-splitter generator with a thermal bath. Summing bath occupations 0 through 84 omitted exactly 2⁻⁸⁵ of their probability. For the η = 0.7800 state it returned a cutoff coherent information of about 1.7760 × 10⁻¹¹ bits/use and an erased probability of 4.19378 × 10⁻¹². This floating-point calculation checks the physical construction independently. The interval proof gives the stated rigorous lower bound.

## Venue checker

The registered problem specifies a 180-second checker limit. The lighter 35-term witness at η = 0.7815 and cutoff 125 completed in that window. We supplied it in the submission directory. The larger candidates exceeded that window on the local host. The 0.7800 result is submitted for expert review with its separate, reproducible FLINT proof.

## Scope

The certificate establishes a positive capacity lower bound at the specified channel parameters. The exact capacity, the positivity threshold, and optimality within the comb family remain open. The record of the two published control inputs is in [baseline/README.md](baseline/README.md).
