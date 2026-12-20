"""powsum-lab: exact simulation of subset sums avoiding perfect powers."""

from .core import *  # noqa: F401,F403
from . import core as _core

__all__ = list(_core.__all__)
__version__ = "0.1.0"
