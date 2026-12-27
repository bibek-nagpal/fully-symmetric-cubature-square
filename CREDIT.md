# External data and computational methods

Abdelhamid Taieb Zaidi, Mineur's Method Revisited, [paper](https://www.preprints.org/manuscript/202612.0607), especially Table 8 for centers and Table 11 for the published counts. [Repository at the precise revision](https://github.com/abdelhamidzaidi/mineur-cubature-square/tree/94cea41db89db4820a2600da988dca7bcc276ecd) and [Zenodo record](https://doi.org/10.5281/zenodo.24595689). The supplied data are credited under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original authorship of the data remains with the named creator. The local names for degrees 13 and 15 are shortened. The degree-17 data occur twice. The bytes are preserved.

| Local file | Source path in the repository | Git blob SHA-1 |
|---|---|---|
| degree11/evidence/sys_k5_0032.ms.par | exact/results/sys_k5_0032.ms.par | 6833f34da7f1651157e3ec2eaa484634703ac317 |
| degree11/evidence/sys_k5_0122.ms.par | exact/results/sys_k5_0122.ms.par | c1b274dd4f19e9796793113f74cadd43c9a44962 |
| degree11/evidence/sys_k5_0212.ms.par | exact/results/sys_k5_0212.ms.par | 629699c95ea8c703da5364021f1aff35d0c2e56e |
| degree11/evidence/sys_k5_0302.ms.par | exact/results/sys_k5_0302.ms.par | ea9fdc379211ac0e61a8ecb7022282691c466fd6 |
| degree13/witness.json | certificates/certificate_degree13.json | 2976a0de2acf35db3c7a1c9694b6d2c580ef83ed |
| degree15/witness.json | certificates/certificate_degree15.json | 3b0f1f1091c5f19ee147c7a87a0d1f8ec149597b |
| degree17/data/certificate_degree17.json | certificates/certificate_degree17.json | 382876ba3bf9c9d6684b86acb834a4b798030af6 |
| degree19/earlier/data/certificate_degree17.json | certificates/certificate_degree17.json | 382876ba3bf9c9d6684b86acb834a4b798030af6 |
| degree19/earlier/data/certificate_degree19.json | certificates/certificate_degree19.json | ef1107696d68c620ac4c78f4735b921fbd1e704d |
| degree19/earlier/data/certificate_degree21.json | certificates/certificate_degree21.json | 00169fb2ab0f1ca666941729cf883c7f6f7e9aee |
| degree19/earlier/data/certificate_degree23.json | certificates/certificate_degree23.json | b3098f7a472f46c95d204fecd5642604da8a1f03 |

The verification programs use [SymPy](https://doi.org/10.7717/peerj-cs.103), [python-flint](https://python-flint.readthedocs.io/), [FLINT](https://flintlib.org/) and [Arb](https://arxiv.org/abs/1611.02831). The two decimal expansions in CSV format come from the algebraic constructions in sections 5 and 7. OpenAI Codex and Claude Code assisted with the mathematical reductions, writing and running verification code, the literature search and drafting the manuscript.
