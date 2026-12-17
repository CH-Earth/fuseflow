"""Sphinx configuration for FuseFlow documentation."""

import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))

project = "FuseFlow"
author = "Kasra Keshavarz"
copyright = "2026, Kasra Keshavarz"

_version_file = ROOT / "src" / "fuseflow" / "__init__.py"
version = re.search(
    r'^__version__\s*=\s*"([^"]+)"',
    _version_file.read_text(encoding="utf-8"),
    re.MULTILINE,
).group(1)
release = version

extensions = [
    "sphinx.ext.autodoc",
    "sphinx.ext.napoleon",
    "sphinx.ext.viewcode",
]

autodoc_member_order = "bysource"
autoclass_content = "both"
napoleon_google_docstring = False
napoleon_numpy_docstring = True

templates_path = []
exclude_patterns = ["_build", "Thumbs.db", ".DS_Store"]

html_theme = "sphinx_rtd_theme"
html_title = f"FuseFlow {release} documentation"
html_theme_options = {
    "navigation_depth": 4,
    "collapse_navigation": False,
}

pygments_style = "sphinx"
