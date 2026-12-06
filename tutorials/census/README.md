# CENSUS tutorials

Three short tutorials for users who know flux balance analysis but not
CENSUS. They work on toy networks written out in the tutorial itself, so
every problem is tiny; the third tutorial needs no solver at all. The first
two call Gurobi and need a Gurobi licence (free for academic users, or
commercial): the size-limited licence bundled with `gurobipy` 12.0.3 expired
on 23 November 2026.

CENSUS asks which reactions *can* take part in a task when the active part
of the network is kept small. A **support** is the set of reactions that
carry flux in one flux vector meeting the task; the **support family** F(C)
holds every support of size at most C, its smallest size is the **minimum
size k\***, and the **union** A(C) is every reaction used by at least one
support of F(C). Tutorial 1 introduces these objects; the others build on it.

| Tutorial | What you learn |
|---|---|
| [01_support_families.py](01_support_families.py) | Find k\* on a toy network, enumerate its minimum supports, and compute the union A(k\*) directly, one query per reaction, without enumerating the family; see why a reaction that no support uses stays out. |
| [02_coverage_semantics.py](02_coverage_semantics.py) | Read the three outcomes of a union query (confirmed, excluded, unresolved), the bracket A⁻ ⊆ A(C) ⊆ A⁺ they give at every moment, and the difference between an exact and a bounded answer; resume a stopped run until it is exact. |
| [03_certificate_check.py](03_certificate_check.py) | Check certificates with exact rational arithmetic and no tolerance: a witness flux vector for a confirmed reaction, and a zero-elimination proof for an excluded one. |

## Running them

Each tutorial is a plain Python script that ends with assertions on its
results. Install the package (`pip install ".[gurobi]"` is enough), then run
them from the repository root:

```bash
python tutorials/census/01_support_families.py
python tutorials/census/02_coverage_semantics.py
python tutorials/census/03_certificate_check.py
```

The test suite runs them too (`tests/census/test_tutorials_and_examples.py`,
after `pip install ".[gurobi,test]"`).

They are also notebooks in jupytext's "percent" format (`# %%` marks a code
cell, `# %% [markdown]` a text cell). Open one as a notebook with:

```bash
pip install jupytext jupyterlab
jupytext --to ipynb tutorials/census/01_support_families.py
jupyter lab tutorials/census/01_support_families.ipynb
```

With jupytext installed, JupyterLab can also open the `.py` file directly as
a notebook (right-click, *Open With*, *Notebook*).

## Going further

`examples/census/` applies the same direct union query to the E. coli core
model. The genome-scale analyses of the paper, and the scripts that redraw
its figures from the recorded results, are described in
`docs/census/README.md`.
