# Stoika

**A Python toolkit for genome-scale metabolic modelling and optimization.**

*Beyond the optimum. Explore metabolic possibilities.*

Stoika is a scientific software project developed at the **Laboratory of Computational Systems Biotechnology (LCSB), École Polytechnique Fédérale de Lausanne (EPFL)**.

It brings together computational methods for the formulation, analysis, and reduction of genome-scale metabolic models, with an emphasis on reproducibility, computational guarantees, alternative solutions, and biologically meaningful questions.

## What is Stoika?

Stoika is a research-driven Python ecosystem for constraint-based metabolic modelling.

It aims to provide reusable optimization methods, consistent computational workflows, and reproducible biological applications within a common software environment.

Rather than prescribing a single modelling approach, Stoika brings together complementary methods that address different aspects of metabolic network analysis.

### What's in the name?

The name *Stoika* is inspired by **stoichiometry**, the mathematical foundation of metabolic network models, and echoes the Stoic commitment to intellectual discipline.

It reflects a simple principle: **distinguish what a model permits, what computation establishes, and what remains unknown.**

## Why Stoika?

Genome-scale metabolic models have become established tools for studying metabolism. Mature software ecosystems already support model reconstruction, constraint-based analysis, thermodynamic modelling, and integration with experimental data.

**Why, then, another metabolic modelling toolkit?**

Because implementing an optimization problem and obtaining a numerical solution are not the same as establishing a reproducible, interpretable, and computationally justified scientific conclusion.

Several challenges motivate Stoika.

### 1. Reproducibility beyond the final result

Computational results depend not only on the biological network but also on modelling assumptions, mathematical formulations, numerical tolerances, solver configurations, and implementation choices.

Stoika aims to promote workflows in which these choices are explicit, traceable, and reproducible.

### 2. From numerical solutions to computational guarantees

A solver may identify a feasible solution, an optimal solution, or fail to resolve a problem within available computational resources.

These outcomes carry different meanings.

Stoika promotes a distinction between solutions that have been found, mathematical properties that have been established, and questions that remain computationally unresolved.

Where supported by the underlying algorithms, formal guarantees and certified approximations can provide useful information without requiring exhaustive enumeration.

### 3. Beyond a single optimal solution

Biological networks are often highly underdetermined: multiple configurations may satisfy the same constraints or achieve the same objective.

A single optimal flux distribution therefore represents only one possible outcome of the model.

Stoika emphasizes the investigation of alternative solutions, minimal structures, and the diversity of feasible metabolic configurations.

The scientific question is not always *What is the optimum?* It may instead be *What alternatives exist? Which properties are necessary? What can we rule out?*

### 4. Standardization and interoperability

Scientific methods are easier to evaluate and reuse when their assumptions, interfaces, mathematical definitions, and computational outputs follow consistent conventions.

Stoika seeks to encourage standardized workflows and interoperable components, allowing new methods to build on established metabolic modelling infrastructure.

Standardization should facilitate methodological comparison without suppressing scientifically meaningful differences between approaches.

### 5. Optimization as a language for biological questions

Optimization can do more than predict flux distributions.

Linear programming (LP) and mixed-integer linear programming (MILP) make it possible to formulate questions about feasibility, necessity, network alternatives, minimal reaction sets, and metabolic capabilities.

Stoika builds on the research tradition at EPFL-LCSB of using mathematical optimization to investigate the structure and capabilities of genome-scale metabolic networks.

The objective is not computational complexity for its own sake, but the development of formulations appropriate to the biological question being investigated.

## Research methods

Stoika is being developed around several complementary research contributions.

| Method | Scientific focus |
|---|---|
| **STRATA** | Optimization architecture and consistent formulation of constraint-based metabolic modelling problems |
| **CENSUS** | Identification of certified supersets of minimal reaction sets, providing a computational alternative to exhaustive enumeration |
| **MOPHUS** | Derivation of compact, phenotype-specific metabolic representations from genome-scale networks |

These methods address different scientific and computational objectives. Their integration into Stoika will be documented and validated individually.

## Biological applications

Beyond methodological development, Stoika is intended to support reproducible workflows for biological and biotechnological research.

Planned application areas include Chinese hamster ovary (CHO) cell metabolism, culture medium optimization, and models integrating metabolic and gene-expression constraints.

Application-specific dependencies, datasets, and modelling assumptions will be documented separately. Public release of individual workflows will depend on applicable sharing permissions.

## Relationship to existing software

Stoika is not intended to replace established tools such as COBRApy, pyTFA, or other components of the constraint-based modelling ecosystem.

Instead, it seeks to build upon compatible infrastructure while contributing complementary algorithms, optimization workflows, validation procedures, and application examples.

Its value lies in the scientific questions it enables and the transparency with which computational evidence is established.

## Project status

**Stoika is under active development.**

The initial repository establishes the software project's identity and scope. Components will be integrated progressively, with documented functionality, tests, examples, and installation instructions added as they become available.

No stable public API is guaranteed at this stage.

## Documentation and tutorials

The project aims to provide accessible documentation for both computational researchers and experimental biologists.

Planned resources include:

- Introductions to constraint-based metabolic modelling.
- Tutorials on flux balance analysis (FBA) and thermodynamics-based flux analysis (TFA).
- Mathematical formulations and worked optimization examples.
- Method-specific guides for STRATA, CENSUS, and MOPHUS.
- Reproducible biological case studies.
- Interactive notebooks and video tutorials.

Documentation will distinguish between biological assumptions, mathematical formulations, computational procedures, and interpretation of the resulting evidence.

## Scientific references

Stoika originates from research conducted at EPFL-LCSB.

Method-specific publications and citation recommendations will be provided as the corresponding components are released.

## Development and contributions

Stoika is hosted under the **EPFL-LCSB** GitHub organization.

Development guidelines, testing conventions, and contribution procedures will be established as the project evolves.

## Acknowledgements

The development of Stoika has been assisted by AI-powered coding tools, including **Claude Code (Anthropic)** and **Codex (OpenAI)**. Scientific decisions, code review, testing, and validation remain the responsibility of the project contributors.

## License

The license for Stoika is **Apache License, Version 2.0 (Apache-2.0)**.

The full license text is included in the repository's `LICENSE` file. Third-party software, models, and datasets may be subject to separate licensing terms.

---

Developed at the **Laboratory of Computational Systems Biotechnology, EPFL, Switzerland**.

## STRATA

STRATA (Joly and Hatzimanikatis, *STRATA: explicit formulation and efficient
solver model construction for genome-scale metabolic modelling*, manuscript in
preparation) keeps the three layers of a flux-analysis study apart, so that
each can be inspected, saved and edited on its own: the metabolic model
(reactions, metabolites, bounds, medium, objective), the stored optimization
problem (the variables, constraints and objective of an FBA linear program or
a TFA mixed-integer program) and the solver model built from it. It is the
first released stoika component; its engine (`src/stoika/`) is the one the
other components, such as CENSUS, build on.

### Install (Python 3.11)

```bash
git clone https://github.com/EPFL-LCSB/stoika.git
cd stoika
python3.11 -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip
python -m pip install ".[gurobi,sbml]" -c constraints/strata-measured.txt
```

On Debian and Ubuntu, `python3.11 -m venv` needs the `python3.11-venv`
package (`sudo apt install python3.11-venv`).

`constraints/strata-measured.txt` pins the versions the paper's results were
measured with (gurobipy 12.0.3, optlang 1.8.3, NumPy 2.3.3, SciPy 1.16.2,
COBRApy 0.29.1, from the lock file of the authors' environment); without `-c`
pip installs any versions `pyproject.toml` allows. Further extras (`plot`,
`scripts`, `pytfa-comparator`, `equilibrator`, `mat`, `cplex`, `test`, `all`)
are described in [docs/strata/README.md](docs/strata/README.md); the pyTFA
comparator (`pytfa-comparator`) needs pip 24.0 for its install step.

### Gurobi

STRATA solves with Gurobi through `gurobipy` (Gurobi 9.5 to 12; the paper used
12.0.3). Gurobi is commercial software: every step that calls the solver,
including the quick start below and the tutorials on the small E. coli core
model, needs a Gurobi licence, either a free academic licence
([Gurobi academic program](https://www.gurobi.com/academia/academic-program-and-licenses/))
or a commercial one. The size-limited licence bundled with `gurobipy` 12.0.3,
the version this release pins, expired on 23 November 2026 and is no longer
enough for any of them.
Without a Gurobi licence you can still read models and build the metabolic
model and the stored FBA/TFA problems (`python examples/strata/fba_layers.py
--build-only`), and redraw every figure and table of the paper from the
recorded results (`scripts/strata/figures/`, which never call a solver).
The paper's results were all obtained with Gurobi; an optional CPLEX
interface (`cplex` extra) exists but was not used for them.

### Quick start

```bash
python examples/strata/medium_bounds.py
```

This is Listing S1 of the paper. It reads the E. coli core model
(`models/e_coli/e_coli_core/model.json`), limits glucose uptake to
5 mmol/gDW/h and requires acetate secretion of at least 2 mmol/gDW/h by
editing two exchange-reaction bounds, builds the FBA problem, solves it and
prints the growth rate (0.369765 h^-1), checking it against the paper's value.

* Guide, commands and parameters, figure-to-script map and reproduction notes: [docs/strata/README.md](docs/strata/README.md)
* Reproducing the paper (inputs, code state of the records, command and expected output for every figure, table and quantitative statement; historical code states): [docs/strata/REPRODUCE.md](docs/strata/REPRODUCE.md)
* Tutorials (notebooks): [tutorials/strata/](tutorials/strata/)
* Examples: [examples/strata/](examples/strata/)
* Bundled models and their licences: [models/README.md](models/README.md), [NOTICE](NOTICE)
* How to cite: [CITATION.cff](CITATION.cff)

### How to cite and reproducibility materials

Release `v0.2.0` (2026-12-03) is published on Zenodo as
*STRATA: explicit formulation and efficient solver model construction for genome-scale metabolic modelling (software and reproducibility materials)*,
version-specific DOI [10.5281/zenodo.24800068](https://doi.org/10.5281/zenodo.24800068). To cite
this release, cite that DOI; to cite the method, cite the paper above
([CITATION.cff](CITATION.cff) gives both). The concept DOI
[10.5281/zenodo.24800067](https://doi.org/10.5281/zenodo.24800067) names all versions
of the record and resolves to the latest one; it is a general link to the
archive, not the citation of this release.

The record (https://zenodo.org/records/24800068) holds the source archive of tag `v0.2.0`
and the materials behind the paper's figures and tables: the recorded
measurements, the cohort models, the historical code states that produced
them, `REPRODUCE.md` and `SHA256SUMS`.
`python scripts/strata/fetch_data_archive.py --extract` downloads the data
files into `data/archive/` and checks them;
[docs/strata/REPRODUCE.md](docs/strata/REPRODUCE.md) gives the inputs, code
state, command and expected output of every figure, table and quantitative
statement. The software is under the Apache License 2.0; the authors' records
and documentation in the record are under CC BY 4.0, and third-party files
keep their own licences.

## CENSUS

CENSUS (Joly and Hatzimanikatis, in preparation) asks which reactions can
take part in the smallest (and near-smallest) subnetworks that perform a
metabolic task. Instead of enumerating the alternative subnetworks, it
searches directly for feasible ones that use reactions not seen yet, and
reports every reaction as confirmed, excluded or unresolved; an optional
exact procedure checks each solution and the completeness claims. It runs on
the same engine as STRATA.

```bash
python -m pip install ".[gurobi]"
python examples/census/direct_union_e_coli_core.py
```

* Guide, figure-to-script map and reproduction notes: [docs/census/README.md](docs/census/README.md)
* Reproducing the paper (inputs, command, verification level and reproduction route for every figure, table and quantitative statement; historical code states): [docs/census/REPRODUCE.md](docs/census/REPRODUCE.md)
* Tutorials: [tutorials/census/](tutorials/census/)
* Examples: [examples/census/](examples/census/)
* Data archive: [docs/census/DATA.md](docs/census/DATA.md); exact toolchain: [docs/census/TOOLCHAIN.md](docs/census/TOOLCHAIN.md)

The figure and table scripts, the reanalysis of S1 Appendix Section 5.9 and
the proof re-checks run without commercial software. The example, tutorials
01 and 02 and every new enumeration or union run call Gurobi and need a Gurobi
licence, a free academic or a commercial one: the size-limited licence bundled
with `gurobipy` 12.0.3, the version this release pins, expired on 23 November
2026 (docs/census/TOOLCHAIN.md).

### How to cite and reproducibility materials

Release `v0.3.0` (2026-12-06) is archived on Zenodo as
*CENSUS: Identifying reactions across alternative minimal and near-minimal metabolic networks (software and reproducibility materials)*,
version-specific DOI [10.5281/zenodo.24893663](https://doi.org/10.5281/zenodo.24893663). To cite
the CENSUS software and its reproducibility materials, cite that DOI; to cite
the method, cite the CENSUS paper ([CITATION.cff](CITATION.cff) gives both).
STRATA's release `v0.2.0` keeps its own record and DOI (see the STRATA section).

The record (https://zenodo.org/records/24893663) holds the source archive of tag
`v0.3.0`, the records behind the paper's figures, tables and
quantitative statements (five archives with their licence notices, the full
member list and the scrub map), `REPRODUCE.md` and `SHA256SUMS`.

```bash
python scripts/strata/fetch_data_archive.py --chapter census --extract
python scripts/strata/fetch_data_archive.py --chapter census --extract --include census_proof_artifacts.tar.gz
```

The first command downloads the data and support files into `data/archive/`,
checks them against `scripts/census/data_archive_manifest.json` and unpacks
them; the proof archive `census_proof_artifacts.tar.gz` (6.8 GB, saved queries,
proofs and certificates that no figure or table script reads) is downloaded
only with the second command (or `--all`).
[docs/census/REPRODUCE.md](docs/census/REPRODUCE.md) gives the inputs,
command, verification level and reproduction route of every figure, table and
quantitative statement. The software is under the Apache License 2.0; the
authors' records and documentation in the record are under CC BY 4.0, and
third-party files keep their own licences.
