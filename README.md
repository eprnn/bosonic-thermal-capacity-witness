# Positive quantum-capacity witnesses for a bosonic thermal attenuator

For the single-mode bosonic thermal attenuator at transmissivity **`η=39/50=0.7800`** and bath mean photon number **`ν=1`**, an explicit finite-energy input gives

```text
I_c(ρ, T_140 ∘ Φ_0.7800,1) > 2.2 × 10⁻¹⁰ qubits per channel use.
```

Here `T_140` retains output Fock levels 0 through 140 and sends the remaining population to an orthogonal erasure flag. Receiver postprocessing cannot increase coherent information, so this rate lower-bounds the unassisted quantum capacity of the full attenuator. This is a partial result for [Physics Commons problem PC-249](https://openrsi.foundation/openrsi-physics/#commons/p/PC-249).

![Three-panel comic strip titled "Alice, Bob & Friends: Bosonic Thermal Witness": Panel 1 shows Alice and Charlie feeding a sparse Fock comb (4j, 4j+1, n <= 165) into a beam splitter (eta = 0.78, nu = 1) as Maxwell's Demon pours thermal photons into the side port; Panel 2 shows Referee #2 questioning the T_140 (0..140 + erasure) truncation filter while Bob replies that receiver postprocessing can only lower coherent information; Panel 3 shows Victor holding a certified checkmark clipboard beside I_c > 2.2 x 10^-10 qubits/use as Alice and Bob celebrate the partial lower bound on unassisted quantum capacity for PC-249.](comic/bosonic-thermal-capacity-witness.png)

*AI-generated illustration of the result (not part of the paper) — see the [0.7800 witness](comparison/eta-7800.json) and [Physics Commons PC-249](https://openrsi.foundation/openrsi-physics/#commons/p/PC-249).*

The exact [0.7800 witness](comparison/eta-7800.json) is a rank-two mixture of real 42-term Fock superpositions on levels `4j` and `4j+1`. Its largest occupied input level is 165, down from 213 in the original witness. The output cutoff decreases from 185 to 140. The mean occupation increases from 37.120 to 38.993 photons. At the respective cutoffs, independent interval checks enclose coherent information near `2.29251336 × 10⁻¹⁰` for the compact input and `1.77597492 × 10⁻¹¹` for the original, a factor of about 12.9. [Independent compact certificate](flint_output.txt) · [Original 0.7800 certificate](https://github.com/eprnn/bosonic-thermal-capacity-witness/blob/607d24af951cba1d7cb4a2c90575ed751c779298/flint_output.txt)

## Timed checker witness at 0.7806

[submission/witness.json](submission/witness.json) contains a separate rank-two witness at `η=3903/5000=0.7806`, with 34 terms per residue, maximum input occupation 133 and output cutoff 125. The local run of the official PC-249 checker returned level A, milestone L3 in 119.046 seconds, within the registered 180-second window. Its interval was `[7.050222812 × 10⁻¹⁰, 3.346044226 × 10⁻⁹]` qubits per use. The independent FLINT verifier certifies a strict floor of `2.8 × 10⁻⁹` for the same state and cutoff. The local official run of the separate 0.7800 witness timed out at 180.017 seconds. [Local official 0.7806 verdict](check_output.txt) · [Independent 0.7806 certificate](comparison/flint-7806.txt)

## Reproduce the independent certificates

With Python 3.10 or later, install the pinned `python-flint` dependency in an isolated environment, then run these commands from the repository root.

```sh
python -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python verify.py submission/witness.json --bits 256 --floor 2.8e-9
python verify.py comparison/eta-7800.json --bits 256 --floor 2.2e-10
```

The two witnesses use positive rational mixture weights that sum exactly to one. Within a residue, the signed integer amplitudes are divided by the square root of the sum of their squares. The verifier reconstructs receiver and reference-receiver output by composing pure loss and quantum-limited amplification, retains the full erasure probability, and evaluates the entropy difference with FLINT ball arithmetic and validated eigenvalue enclosures. The same strict floors also pass at 192-bit working precision. [Verification method and optimizer commands](log.md)

## Provenance and history

Mele, Catalano, Fanizza, Giovannetti and Lami publish a rigorously positive rate at `η=0.7841, ν=1` and a numerical witness at `η=0.7818, ν=1`. Their 30-term pair seeded the original continuation. This update starts from the original exact 0.7800 and 0.7806 states and refines both input amplitudes and mixing weights with shorter combs and lower output cutoffs. The two Mele inputs remain as regression fixtures. [Mele et al., arXiv:2607.27449v2, Supplement §III.4](https://arxiv.org/html/2607.27449v2#S3.SS4) · [Baseline checks and attribution](baseline/README.md) · [Original materials at commit 607d24a](history/README.md)

## Contributors and licenses

Erno Pirinen ([eprnn](https://github.com/eprnn)) directed the research. OpenAI Codex agents using GPT-6.2 assisted with literature and data checks, numerical search, certificate implementation and verification, and documentation. The published baseline states and cutoff-erasure construction are credited to Mele and coauthors.

Original code is available under the [Apache License 2.0](LICENSE-CODE.txt). The documentation and results are available under [CC BY 4.0](LICENSE-TEXT.txt). The [published input adaptations](baseline/README.md) retain their separate CC BY 4.0 attribution.
