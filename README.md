# Positive quantum-capacity witness for a bosonic thermal attenuator

For the single-mode bosonic thermal attenuator, at transmissivity **`η = 39/50 = 0.7800`** and bath mean photon number **`ν = 1`**, an explicit finite-energy input gives

```text
I_c(ρ, T_185 ∘ Φ_0.7800,1) > 1.77 × 10⁻¹¹ qubits per channel use.
```

Here `T_185` retains output Fock levels 0 through 185 and sends the remaining population to an orthogonal erasure flag. Receiver postprocessing cannot increase coherent information. The positive rate therefore lower-bounds the unassisted quantum capacity of the original attenuator at this parameter point. This is a partial result for [Physics Commons problem PC-249](https://openrsi.foundation/openrsi-physics/#commons/p/PC-249).

The exact input for η = 0.7800 is in [comparison/eta-7800.json](comparison/eta-7800.json). It is a rank-two mixture of real 54-term Fock superpositions on levels `4j` and `4j+1`. Its largest occupied input level is 213 and its mean input occupation is about 37.120 photons. The two positive rational weights sum exactly to one. Within each residue, the signed integer amplitudes are divided by the square root of the sum of their squares.

## OpenRSI submission

For the timed checker, [submission/witness.json](submission/witness.json) contains a compact, separately optimized input at η = 0.7815, with cutoff 125. The official PC-249 verifier returned L3 locally, below the registered benchmark of 0.7818. Its interval was [7.724595629 × 10⁻⁹, 9.706103615 × 10⁻⁹] qubits per use. The larger η = 0.7800 certificate above uses an independent verifier. [Full local official verdict](check_output.txt)

## Reproduce the certificate

With Python 3.10 or later, install the pinned `python-flint` dependency in an isolated environment, then run these commands from the repository root.

```sh
python -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python verify.py submission/witness.json --bits 192 --floor 9e-9
python verify.py comparison/eta-7800.json --bits 256 --floor 1.77e-11
```

The verifier reconstructs the receiver and reference-receiver matrices by composing pure loss and quantum-limited amplification. It keeps the full erasure probability and evaluates the entropy difference with FLINT ball arithmetic and validated eigenvalue enclosures. The verification requires the computed interval to lie strictly above the requested floor. The verifier evaluates the exact integer and rational input without rerunning the optimization. [Verification method](log.md) · [Independent certificate output](flint_output.txt) · [Local official checker output](check_output.txt)

To test a different input, pass its JSON path to the same verifier. Set `--floor` to the lower bound you want to certify. Input amplitudes and weights stay in the JSON file while precision is a command argument.

A second optimized input at η = 0.7806 has a larger certified rate, above 2.4 × 10⁻⁹ qubits per use. To replay it, pass `comparison/eta-7806.json --bits 256 --floor 2.4e-9` to the verifier. [Comparison witness](comparison/eta-7806.json)

The optional input search requires Python 3.12 or later. [Optimizer commands and settings](log.md)

## Published baselines and changes

Mele, Catalano, Fanizza, Giovannetti and Lami publish a rigorous positive rate at `η=0.7841, ν=1` and a separate numerical witness at `η=0.7818, ν=1`. Their latter 30-term pair seeded this work. We retained its two residue classes, refined the signed amplitudes and mixing weights by local numerical optimization with longer combs, and certified the resulting exact rational and integer state at the lower transmissivity `0.7800`. The two baseline inputs are included as regression fixtures. [Mele et al., arXiv:2607.27449v2, Supplement §III.4](https://arxiv.org/html/2607.27449v2#S3.SS4) · [Baseline checks and attribution](baseline/README.md)

## Contributors

Erno Pirinen ([eprnn](https://github.com/eprnn)) directed the research. OpenAI Codex agents using GPT-6.2 assisted with literature and data checks, numerical search, certificate implementation and verification, and documentation. The published baseline states and cutoff-erasure construction are credited to Mele and coauthors.

## Licenses

Original code is available under the [Apache License 2.0](LICENSE-CODE.txt). The documentation and results are available under [CC BY 4.0](LICENSE-TEXT.txt). The [published input adaptations](baseline/README.md) retain their separate CC BY 4.0 attribution.
