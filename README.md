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

The license for Stoika is **Apache License, Version 2.0 (Apache-2.0)**, subject to EPFL authorization and verification of component-specific rights.

The full license text is included in the repository's `LICENSE` file. Third-party software, models, and datasets may be subject to separate licensing terms.

---

Developed at the **Laboratory of Computational Systems Biotechnology, EPFL, Switzerland**.

## STRATA

STRATA (Joly and Hatzimanikatis, in preparation) separates a flux-analysis study
into three layers that can each be inspected and edited: the metabolic model,
the stored optimization problem (FBA linear program or TFA mixed-integer
program) and the solver model. It is the first stoika component.

```bash
python -m pip install ".[gurobi]"
python examples/strata/medium_bounds.py      # Listing 1 of the paper
```

* Guide, figure-to-script map and reproduction notes: [docs/strata/README.md](docs/strata/README.md)
* Tutorials (notebooks): [tutorials/strata/](tutorials/strata/)
* Examples: [examples/strata/](examples/strata/)
* Bundled models and their licences: [models/README.md](models/README.md), [NOTICE](NOTICE)
* How to cite: [CITATION.cff](CITATION.cff)

## CENSUS

CENSUS (Joly and Hatzimanikatis, in preparation) counts the alternative
supports of a flux-analysis question (the minimum size k* and the union of
the reactions that can take part) and says for every reaction whether its
status is exact, bounded or unresolved. It runs on the same engine as STRATA.

```bash
python -m pip install ".[gurobi]"
python examples/census/direct_union_e_coli_core.py
```

* Guide, figure-to-script map and reproduction notes: [docs/census/README.md](docs/census/README.md)
* Tutorials: [tutorials/census/](tutorials/census/)
* Examples: [examples/census/](examples/census/)
* Data archive: [docs/census/DATA.md](docs/census/DATA.md); exact toolchain: [docs/census/TOOLCHAIN.md](docs/census/TOOLCHAIN.md)
