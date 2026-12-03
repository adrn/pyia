See the [Scientific Python Developer Guide][spc-dev-intro] for a detailed
description of best practices for developing scientific packages.

[spc-dev-intro]: https://learn.scientific-python.org/development/

# Setting up a development environment

This project uses [uv](https://docs.astral.sh/uv/). To create a virtual
environment with the package and all development dependencies, run:

```bash
uv sync --all-groups
```

# Post setup

You should prepare pre-commit, which will help you by checking that commits pass
required checks:

```bash
uv tool install pre-commit # pre-commit and ruff are global tools, not project deps
pre-commit install # Will install a pre-commit hook into the git repo
```

You can also/alternatively run `pre-commit run` (changes only) or
`pre-commit run --all-files` to check even without installing the hook. To run
ruff directly, use `uvx ruff check .` and `uvx ruff format .`.

# Testing

Use pytest to run the unit checks:

```bash
uv run pytest
```

# Coverage

Use pytest-cov to generate coverage reports:

```bash
uv run pytest --cov=pyia
```

# Building docs

You can build the docs using:

```bash
uv run --group docs sphinx-build -b html docs docs/_build/html
```

and then open `docs/_build/html/index.html` in a browser.

# Releasing

Versions come from git tags (via hatch-vcs). To release, add the date to the
version's heading in `CHANGES.rst`, then publish a GitHub release with a new tag
(e.g., `vX.Y.Z`) on `main`. The CD workflow builds the package and uploads it to
PyPI.
