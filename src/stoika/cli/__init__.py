# src/stoika/cli/__init__.py
"""stoika CLI entry points.

Submodules are imported on demand rather than eagerly: eager re-exports here
fan out into heavy workflow imports that pull in
many transitive deps and can fail with a single missing module breaking every
CLI in the package. Poetry's ``[tool.poetry.scripts]`` references the
submodules by full path, so this module need not re-export anything.
"""

__all__: list[str] = []
