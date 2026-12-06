# CENSUS exact toolchain

The CENSUS paper's exact checks run outside Gurobi, on two independent routes:

* **rational MILP route**: SCIP with exact (rational) solving, SoPlex as its exact
  LP solver, and VIPR to check the certificates SCIP writes;
* **SMT route**: Z3 and cvc5 decide the saved query, and Ethos checks cvc5's CPC
  proof against that saved query.

## Python, Gurobi and what runs without commercial software

CENSUS runs on Python 3.11 with the stoika engine (install as in the
README). The exact checkers are open source; Gurobi is used only by the
floating-point search. A Gurobi licence is needed only by the workflows that
solve with Gurobi, the rows marked "yes" below: a free academic licence
(https://www.gurobi.com/academia/academic-program-and-licenses/) or a
commercial one. Importing `gurobipy`, as the benchmark modules do, needs no
licence, and neither do the exact checks, the figure and table scripts, the
Section 5.9 reanalysis or the proof re-checks. The size-limited licence bundled
with `gurobipy` 12.0.3, the version this release pins (`gurobipy<13`), expired
on 23 November 2026, so it no longer runs even the example and the tutorials on
the E. coli core model. To install the exact Gurobi version of the paper's runs
(`gurobipy==12.0.3`) and the rest of the measured stack, use the measured
constraints file `constraints/strata-measured.txt` (it records the environment
of the STRATA measurements; the CENSUS Gurobi runs used the same gurobipy
12.0.3): add `-c constraints/strata-measured.txt` to the README install command.

| workflow | Gurobi | other requirements |
|---|---|---|
| figure and table scripts (`scripts/census/figures/`) | no solver call | plotting extra; the records of the data archive |
| numerical reliability reanalysis, S1 Appendix Section 5.9 (`scripts/census/analyze_numerical_reliability.py`) | no | standard library only; the 392 recorded evidence files it reads |
| benchmark analysis, table and figure scripts (`scripts/census/benchmark/analysis/`) | no solver call | the benchmark record; `october_exact_exclusions.py` also needs cvc5 (its SMT-LIB printer only) and the pinned Ethos |
| re-checking a saved CPC proof | no | Ethos at the commit below and the CPC signatures |
| tutorial 03 (`tutorials/census/03_certificate_check.py`) | no | exact rational arithmetic only |
| example and tutorials 01, 02 (E. coli core model) | yes, a Gurobi licence (the size-limited licence bundled with `gurobipy` 12.0.3 expired on 23 November 2026) | none |
| method runs, direct unions, curation pilot, validation campaigns (`scripts/census/method/`, `exact/`, `curation/` READMEs) | yes, a Gurobi licence without size limit for the genome-scale models | the exact toolchain below for the exact stages |
| controlled FBA/TFA benchmark campaigns (`scripts/census/benchmark/`) | the arms decide with Z3, cvc5 and Ethos; the modules import `gurobipy` (the package must be installed) | the exact toolchain below; NumPy 2.3.3 for the bit-exact family rebuild |

Tested versions of the exact SMT route used for the paper's certified
exclusions: Z3 4.15.8, cvc5 1.4.1, Ethos 0.2.5 at commit `08e4aa40` (binary
SHA-256 `4b229782…`, see Checksums). The Gurobi runs of the paper used
Gurobi 12.0.3.

No binary is distributed with this repository. This page gives the versions,
the build or install steps and the checksums of the exact toolchain the paper's
numbers were produced with, so that the toolchain can be rebuilt and compared.
The scripts find its Python packages by one rule
(`scripts/census/census_toolchain.py`, also used by the configuration files):
a toolchain folder `exact-deps`, `lpx-deps` or `scip-deps` is
`$CENSUS_TOOLCHAIN/<folder>`, where `CENSUS_TOOLCHAIN` defaults to
`~/.local/share/census-toolchain`, the prefix used below; `CENSUS_EXACT_DEPS`,
`CENSUS_LPX_DEPS` and `CENSUS_SCIP_DEPS` override one folder each. Installed
as below with the default prefix, nothing needs to be set. The Ethos binary and
the CPC signatures that the proof re-checks use are the copies deposited with
the records (`proof_tools/` folders of the data archive); the rational MILP
tools are found on `PATH`.

## Versions

| tool | version | source | how it was obtained |
|---|---|---|---|
| SCIP (exact) | 10.0.2, git `b8eaf98` | scipopt/scip | built from source, `EXACTSOLVE=ON`; PaPILO, ZIMPL, IPOPT and readline off |
| SoPlex | 8.0.2 | scipopt/soplex | built from source with GMP, MPFR and Boost 1.74, statically linked into `scip` |
| MPFR | 4.2.1 (`libmpfr.so.6.2.1`) | mpfr.org | built from source; `scip` and `viprcomp` link it |
| VIPR (`viprchk`, `viprcomp`) | `scipopt/vipr` master `30f2951` | scipopt/vipr | built from source (supersedes the archived `ambros-gleixner/VIPR`) |
| Z3 | `z3-solver==4.15.8.0` | PyPI | `pip --require-hashes` |
| cvc5 | `cvc5==1.4.1` | PyPI | `pip --require-hashes` |
| Ethos | 0.2.5, commit `08e4aa40c4f8a6e00833f10e8d8985777e424027` | https://github.com/cvc5/ethos | `git clone`, commit check, CMake Release build |
| CPC signatures | cvc5 1.4.1 `proofs/eo/cpc`, commit `2b2e84419f70817ec919a784a48806e79f677240` | https://github.com/cvc5/cvc5 (tag `cvc5-1.4.1`) | sparse checkout of `proofs/eo/cpc` |

Not part of the exact checks, but used by individual comparators in the paper:
`clingo` 5.8.0 and `clingo-lpx` 1.3.0.post1 (the aligned brave-reasoning
comparison), `PySCIPOpt` 6.2.1 (whose PyPI wheel is SCIP 10.0.2 **without**
exact support; it was not used for any exact result).

## Checksums

Binaries of the rational MILP route, as used for the paper:

```
a3ce79672f8686cb118c2f2f394c94042980877f47562d4d8e0b856350bcc9ff  bin/scip
5f3741ffd74d8861e3bd61b97ce7a98dc5771e0686d6f5da791421cac7062f36  bin/viprchk
9a8d74e9dead81b2b294b4e82c5ff7fa6e772d961fa109dcf1007595e1f7b4fa  bin/viprcomp
8129fb357676ba7404c018a13c72ec856067f06d2d8fde38adf731fd7a549ecb  lib/libmpfr.so.6.2.1
```

Ethos binary as built here (g++ 11.4.0, CMake 3.22.1, `CMAKE_BUILD_TYPE=Release`):
`4b229782327b26b6343762b8406cbc1f3625194aedbe5220c3d300caf90d566c`. The copy
deposited in the data archive is this binary: an x86-64 Linux (ELF) executable
linked dynamically to `libgmp.so.10`, `libstdc++.so.6`, `libgcc_s.so.1` and
`libc.so.6` (Debian/Ubuntu: `apt install libgmp10`). Tested boundary: the
archived Ethos executable and the current proof re-check scripts
(`scripts/census/benchmark/analysis/october_exact_exclusions.py` and the saved
CPC proof checks) were tested on x86-64 Linux only (Ubuntu 22.04, glibc 2.35).
They were not tested on macOS, Windows or ARM; there, build Ethos at the pinned
commit as below and expect a different binary digest. The Ethos
binary's digest depends on the compiler and the build path, so it is recorded,
not enforced; the source commit is enforced.

The CPC signature tree digest (the SHA-256 of the sorted list
`sha256  relative/path` of every file under `proofs/eo/cpc`) is
`f58a6e905fcdbc705f5e337a4cb1d8f436d9a1f931d913ee8fa982d485f39530`.

The Z3 and cvc5 wheels are pinned by their PyPI SHA-256 digests (one per
platform wheel), listed in `docs/census/toolchain-requirements.txt`; install them with
`pip install --no-deps --require-hashes -r docs/census/toolchain-requirements.txt`.

## Build and install

Build requirements: git, CMake >= 3.12, a C++17 compiler, GMP headers, Boost
(Debian/Ubuntu: `apt install git cmake g++ libgmp-dev libboost-dev`).

```bash
PREFIX=$HOME/.local/share/census-toolchain        # the default prefix
# any other folder works too; then also: export CENSUS_TOOLCHAIN="$PREFIX"

# Z3 and cvc5 (into their own folder, not the project environment)
python -m pip install --target "$PREFIX/exact-deps" --require-hashes -r docs/census/toolchain-requirements.txt

# optional, not hash-pinned: the brave-reasoning comparison (clingo, clingo-lpx)
# and the floating-point SCIP cross-checks (PySCIPOpt)
python -m pip install --target "$PREFIX/lpx-deps" clingo==5.8.0 clingo-lpx==1.3.0.post1
python -m pip install --target "$PREFIX/scip-deps" PySCIPOpt==6.2.1

# Ethos at the pinned commit
git clone https://github.com/cvc5/ethos.git "$PREFIX/ethos-source"
git -C "$PREFIX/ethos-source" checkout --detach 08e4aa40c4f8a6e00833f10e8d8985777e424027
cmake -S "$PREFIX/ethos-source" -B "$PREFIX/ethos-build" -DCMAKE_BUILD_TYPE=Release
cmake --build "$PREFIX/ethos-build" -j 4          # binary: $PREFIX/ethos-build/src/ethos

# CPC signatures of cvc5 1.4.1
git clone --depth 1 --branch cvc5-1.4.1 --filter=blob:none --sparse \
    https://github.com/cvc5/cvc5.git "$PREFIX/cvc5-source"
git -C "$PREFIX/cvc5-source" sparse-checkout set proofs/eo/cpc
git -C "$PREFIX/cvc5-source" rev-parse HEAD     # must print 2b2e84419f70817ec919a784a48806e79f677240

# SCIP 10.0.2 with exact solving, SoPlex 8.0.2, MPFR 4.2.1, VIPR 30f2951:
# build MPFR into $PREFIX/exact-mip, then SoPlex with GMP+MPFR+Boost, then SCIP
# with -DEXACTSOLVE=ON -DPAPILO=OFF -DZIMPL=OFF -DIPOPT=OFF -DREADLINE=OFF,
# then viprchk and viprcomp from scipopt/vipr; copy the three binaries to
# $PREFIX/exact-mip/bin and libmpfr.so.6* to $PREFIX/exact-mip/lib.
sha256sum "$PREFIX"/exact-mip/bin/* "$PREFIX"/exact-mip/lib/libmpfr.so.6.2.1   # compare with the list above
```

Before calling the rational MILP tools:

```bash
export LD_LIBRARY_PATH="$PREFIX/exact-mip/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
export PATH="$PREFIX/exact-mip/bin:$PATH"
```

## Settings used for the paper's exact checks

* SCIP: `exact/enable = TRUE`, `limits/time = 600`, `lp/threads = 1`,
  `randomization/randomseedshift = 0`. Certified arms add
  `presolving/maxrounds = 0`, `separating/maxrounds = 0`,
  `separating/maxroundsroot = 0` and `conflict/enable = FALSE`: VIPR
  certificates checked only with presolve, cuts and conflict analysis off.
  `viprcomp --threads=1` ran only when a certificate contained `lin incomplete`
  or `lin weak`; the `viprchk` limit was 600 s.
* SMT: an exclusion counts only when Z3 **and** cvc5 return UNSAT on the saved
  query and Ethos accepts cvc5's CPC proof bound to that saved query; anything
  else (timeout, unknown, a proof that fails or cannot be exported) leaves the
  reaction unresolved.

The tutorial `tutorials/census/03_certificate_check.py` shows the certificate
idea on a toy model with exact rational arithmetic only; it needs none of the
tools above.
