"""
This module provides functions to generate FUSE2 control files (TOML)
using the Jinja2 templating engine.
"""
# third-party libraries
from jinja2 import (
    Environment,
    PackageLoader,
)

from typing import (
    Dict,
    List,
    Optional,
    Union,
)

# define types
try:
    from os import PathLike
except ImportError:
    PathLike = str
else:
    PathLike = Union[str, PathLike]


# constants
TEMPLATE_CONTROL = "fuse_control.toml.jinja"


# global variables and helper functions
def raise_helper(msg):
    """Jinja2 helper function to raise exceptions."""
    raise Exception(msg)


# Jinja2 environment setup
environment = Environment(
    loader=PackageLoader("fuseflow", "templates"),
    trim_blocks=True,
    lstrip_blocks=True,
    line_comment_prefix="##",
)
environment.globals["raise"] = raise_helper


def render_control_file(
    name: str,
    paths: Dict[str, PathLike],
    dates: Dict[str, str],
    model: int,
    output_variables: Optional[List[str]] = None,
    metric: str = "KGE",
    transfo: str = "1",
    sce: Optional[Dict[str, Union[int, float]]] = None,
    template_jinja_path: PathLike = TEMPLATE_CONTROL,
) -> str:
    """
    Render a FUSE2 TOML control file using the provided configuration.

    Parameters
    ----------
    name : str
        Domain/catchment name used for the output file prefix.
    paths : Dict[str, PathLike]
        Dictionary with `settings`, `input`, and `output` directory paths.
    dates : Dict[str, str]
        Start/end dates for simulation and evaluation periods.
    model : int
        FUSE model number.
    output_variables : List[str], optional
        Variables to write to the FUSE2 output NetCDF file.
    metric : str, optional
        Objective function metric for calibration.
    transfo : str, optional
        Streamflow transformation code.
    sce : Dict[str, Union[int, float]], optional
        SCE optimisation parameters (`maxn`, `kstop`, `pcento`).
    template_jinja_path : PathLike, optional
        Path to the Jinja2 template file.

    Returns
    -------
    str
        The rendered TOML control file content.
    """
    if output_variables is None:
        output_variables = []
    if sce is None:
        sce = {"maxn": 20, "kstop": 3, "pcento": 0.001}

    variables_lines = [
        f'  "{variable}"' + ("," if idx < len(output_variables) - 1 else "")
        for idx, variable in enumerate(output_variables)
    ]
    variables_toml = "[\n" + "\n".join(variables_lines) + ("\n" if variables_lines else "") + "]"

    template = environment.get_template(template_jinja_path)
    return template.render(
        name=name,
        paths=paths,
        dates=dates,
        model=model,
        variables_toml=variables_toml,
        metric=metric,
        transfo=transfo,
        sce=sce,
    )
