# Computational supplement

Orbit bounds and sharp node counts for fully symmetric cubature on the square

Bibek Nagpal · bibeknagpal2004@gmail.com

## Reproduce

Use a fresh environment with CPython 3.12. The recorded runs used 3.12.14, SymPy 1.14.0, python-flint 0.9.0 and mpmath 1.3.0. In the extracted folder run

~~~text
python -m pip install -r requirements.txt
python reproduce.py
python check_nodes.py
~~~

The first program checks SHA256SUMS if present, launches the individual verifiers and stops on any nonzero exit. Its default is all calculations. Use `python reproduce.py --part main` for degrees 11 through 19 or `python reproduce.py --part bounds` for the supplementary checks including degrees 21 and 23. The latter reruns several shared checks. Use assertions throughout. Do not set PYTHONOPTIMIZE or run individual scripts with -O. The runner needs a writable logs directory. No network access is used by verification after package installation. The two parts ran separately in about 9 and 9 minutes respectively on the preparation machine, with two local worker processes for selected problems. Memory and time depend on the underlying arithmetic libraries.

The second program is an additional standard-library check of eight finite decimal rules. It converts all decimals to rationals, expands the orbits and checks each Cartesian monomial using integers. It verifies the rounded data within a tolerance only. Exact existence rests on the spectral, recurrence or contraction arguments. The CSV weights sum to four up to rounding.

## Evidence map

| Manuscript | Supplement | Expected result |
|---|---|---|
| Sections 2 and 3 | [Rank calculation](degree19/earlier/RESULTS.md), [comparison](degree19/EXCLUSION.md) | General proof plus independent rational rank checks for layers 2 through 14 |
| Section 4.1 | [Degree 11](degree11/PROOF.md) | Two empty rows, then 12, 28, 36, 12 labeled complex solutions in table order |
| Section 4.2 | [Degree 13](degree13/PROOF.md) | Seven counts checked, three inequivalent real rules at 36 |
| Section 5 | [Degree 15](degree15/PROOF.md) | Signed 44, positive in the closed square 48 |
| Section 6 | [Degree 17](degree17/PROOF.md) | Seven exclusions including the rank-807 constant certificate |
| Section 7 | [Degree 19](degree19/PROOF.md) | Earlier four-general cases and five further exclusions, 30 moments at 68 |
| Section 8 | [Supplementary bounds](degree19/earlier/RESULTS.md), [degree 23](degree23/RESULTS.md) | Two exact degree-21 reductions and five degree-23 exclusions |

The manuscript and degrees 11, 13 and 15 use cabg, with the center first. Starting at degree 17 the programs and notes use abgc, with the center last. For example 0335 in the manuscript is 3350 in degree19. JSON configurations keep the center first. Degree 11 uses p = x²y² and the later scripts use B = 4x²y². Preliminary lists in cases.txt precede the final exclusions. In particular the degree-19 list filters four-general configurations for the positive problem only above 65. The real witness 0454 remains valid.

The directory logs contains the fresh verifier outputs, named by folder and script. Replays overwrite these logs. The copies named run.log and the top-level main.log and bounds.log preserve the preparation run. Timings and parallel output order can vary. SHA256SUMS covers the stable inputs, source and notes. Changing line endings changes checksums. 

## Credit and publication status

Abdelhamid Taieb Zaidi supplied the public data via [revision 94cea41](https://github.com/abdelhamidzaidi/mineur-cubature-square/tree/94cea41db89db4820a2600da988dca7bcc276ecd), [Zenodo](https://doi.org/10.5281/zenodo.24595689), under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The four files in degree11/evidence correspond to exact/results. The certificate_degreeN.json inputs are from certificates, renamed witness.json at degrees 13 and 15. Degree 17 is duplicated for standalone checks. These inputs are unchanged. No external script, stored numerical verdict or supplied completeness assertion is used as proof.

