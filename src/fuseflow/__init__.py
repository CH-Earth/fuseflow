"""FuseFlow - A Python package for configuring FUSE2 hydrological models."""

__version__ = "0.2.0"
__author__ = "Kasra Keshavarz"
__email__ = "kasra.keshavarz1@ucalgary.ca"

from .core import FUSEWorkflow
from .cli import cli

__all__ = ['FUSEWorkflow', 'cli']
