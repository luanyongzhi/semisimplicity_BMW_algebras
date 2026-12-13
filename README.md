# Semisimplicity of BMW algebras associated with finite Coxeter types

Shoumin Liu and Yongzhi Luan

This repository contains the finite computations used in Sections 3 and 7–9 of the paper. The diagrams, words, coefficient rings, matrices and exact calculations are generated here. No downloads, external data, precomputed matrices or other files from the research project are needed.

## Reproduce the checks

The tested environment is SageMath 10.1 with its Python 3.11.1 on Debian GNU/Linux 11, x86-64. Use Sage's Python interpreter. Keep assertions enabled and leave `PYTHONOPTIMIZE` unset. With the files together in one directory, run

```sh
sage -python -B run_all.py
```

Each group of checks runs in a separate process and the first failure stops the run. The last line of a successful run is `All proof certificates passed.` For an individual check, use the same command with the desired file, for example

```sh
sage -python -B verify_H4_column.py
```

## Proof map and expected results

| Paper | File | What to check |
| --- | --- | --- |
| Section 3 | `verify_E_columns.py` | Close the leading relations for twelve filtered columns, with no normal form input. The numbers of classes outside zero are 36, 270, 135 in E6, 63, 945, 315, 945, 135 in E7 and 120, 3780, 9450, 2025 in E8. The lower bound in the paper is separate. The verifier in the referee bundle can replay the optional derivation emitted by the enumeration and track the powers of the loop. |
| Theorem 7.1 | `verify_F4_mixed.py` | The Coxeter group has order 1152 and maximum length 24. The successive mixed-product counts are 9, 1, 0. |
| Theorem 7.1 | `verify_F4_column.py` | Check both inverse identities, the positive and inverse contractions, transports, tail actions and leading coefficients. At the indicated roots the nullities over Q(v,u) are 1, 2, 4, 8, 9 for each scalar model and 2, 4, 8, 16, 9, 9 for the two-dimensional model. |
| Theorem 8.1 | `h3_diamond.py` | In the full algebra and the quotient by E0 E2, respectively, the final systems have 157 and 148 rules, 5725 and 5109 proper overlaps, and 1045 and 1020 standard words. The bottom column has size 5. |
| Theorem 8.1 | `h3_gram.py` | Check 60 Laurent-unit pivots and four exact determinant identities. The scaling is v^a times (l(v^2−1))^15 with a = 26 for equal signs and 30 for mixed signs. |
| Proposition 9.3 and Theorem 9.8 | `verify_H4_frame_column.py` | Derive 526 rules, a closed list of 75 words, all 600 generator actions and 5625 compressions. Check all defining relations on the resulting column and recompute all 5625 products by direct action. |
| Proposition 9.4 | `verify_H4_column.py` | Enumerate 230400 triples and 57600 pairs. Two contractions remain. The 182 remaining pair states give 60 components, one per root line. |
| Theorem 9.6 | `verify_H4_singletons.py` | Compute the class sums and traces of the integer spectral projectors. Check all eight printed spectrum rows. The 17 regular determinant multiplicities of Theorem 9.2 sum to 7200. |
| Theorem 9.6 and Proposition 9.7 | `verify_H4_frames.py` | Check 960 transports, four pair orbits, the 75 frames, stabilizer order 192, and multiplicities 25, 8, 41, 1 for eigenvalues −5, −2, 3, 18. |
| Theorem 9.8 and the rank-two check in Section 3 | `verify_odd_edges.py` | Check both orientations of the rank-two matrices at edge lengths 3 and 5, including the braid, the positive and inverse contractions, the generic characteristic polynomials, the limiting permutations and all adjacent simply laced BMW identities in degree three. |
| Theorem 9.2 | `verify_H4_frame_det.py` | Verify the leading coefficient and residual quadratic, the exact ranks 1, 68 (first-derivative block), 50, 33 over Q(v), and exponents 82, 25, 42, 1 at labels 1, 4, −4, −14. |

The shared module `coxeter_roots.py` supplies signed roots and Coxeter multiplication. The frame determinant check invokes the frame column check. Each of the eleven mathematical checks in the table can also be run separately. The support and unit arguments for the regular single-cup determinant, and the passage to the global criterion in Theorem 9.1, are proved in the paper.

