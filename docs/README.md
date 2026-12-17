# Documentation

This directory contains the documentation for the FuseFlow package.

Documentation is published on Read the Docs at
[fuseflow.readthedocs.io](https://fuseflow.readthedocs.io/). The
`.readthedocs.yaml` configuration at the repository root installs the package
with the `docs` extra and builds the Sphinx documentation from
`docs/source/conf.py`.

## Building Documentation

To build the documentation locally:

```bash
# Install documentation dependencies
pip install -e ".[docs]"

# Build the documentation
cd docs
make html

# View the documentation
open _build/html/index.html
```

## Documentation Structure

- `source/`: Source files for Sphinx documentation
- `_build/`: Generated documentation (not included in version control)
- `Makefile`: Make commands for building documentation

## Writing Documentation

We use Sphinx with reStructuredText format. Key files:

- `source/conf.py`: Sphinx configuration
- `source/index.rst`: Main documentation page
- `source/api.rst`: API reference (generated from docstrings with `autodoc`)
- `source/examples.rst`: Usage examples
- `source/cli.rst`: Command-line interface documentation
