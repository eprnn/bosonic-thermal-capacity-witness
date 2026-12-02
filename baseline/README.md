# Published control inputs

Both control states are due to Francesco Anna Mele, Giuseppe Catalano, Marco Fanizza, Vittorio Giovannetti and Ludovico Lami, *Bosonic Quantum Communication beyond the Thermal Threshold*, arXiv:2607.27449v2. The arXiv version links to the Creative Commons Attribution 4.0 International license. [arXiv v2 and license](https://arxiv.org/abs/2607.27449v2) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)

- `mele-et-al-07841.json` transcribes the compact input and cutoff in Eqs. (S164)–(S166) into this repository’s verifier format. Maximum input occupation is 37. The authors report a rigorous interval of `[1.43,1.44] × 10⁻⁷` qubits/use at `M=50`. Our verification reproduces the strict floor `1.43 × 10⁻⁷`. [Supplement §III.4](https://arxiv.org/html/2607.27449v2#S3.SS4)
- `mele-et-al-07818.json` converts each coefficient of the longer public witness from its exact decimal representation to an integer, using a common scale within each vector. The verifier then normalizes each vector. Its probability is the source decimal for the odd residue and the exact complementary decimal for the even residue. The output cutoff is 115, one of the larger cutoffs studied by the authors. Maximum input occupation is 117. The authors present this witness as numerical. Our FLINT check for the exact-decimal interpretation at this cutoff verifies more than `7.2 × 10⁻⁹` qubits/use. [Original file](https://arxiv.org/src/2607.27449v2/anc/Supplementary_data/data/nu1_low_eta_witness_v2.json) · [Authors’ data guide](https://arxiv.org/src/2607.27449v2/anc/Supplementary_data/README.txt)

Run both control checks from the repository root.

```sh
python verify.py baseline/mele-et-al-07841.json --bits 192 --floor 1.43e-7
python verify.py baseline/mele-et-al-07818.json --bits 192 --floor 7.2e-9
```

The source witness and the compact-state transcription are attributed adaptations under CC BY 4.0.

## Witness formats

The same verifier reads the sparse format used by `submission/witness.json` and the native format used by the control inputs above. In the sparse format, `m` is the bath mean occupation and must equal 1. `cutoff_M` is the inclusive output cutoff and each state is an array of distinct Fock occupations `n` with signed integer amplitudes `amp` written as strings. Each occupied state must use a single residue modulo 4, with distinct residues across states. The verifier parses transmissivity and the positive mixture weights exactly and normalizes each state by its exact squared amplitude norm.
