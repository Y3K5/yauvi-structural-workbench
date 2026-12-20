"""Reference-bounded conformational state and MD ensemble analysis."""

from .core import InputError, analyze, validate_reference_set, write_outputs
from .per_residue import per_residue_deviation, write_per_residue_outputs

__all__ = ["InputError", "analyze", "validate_reference_set", "write_outputs",
           "per_residue_deviation", "write_per_residue_outputs"]
__version__ = "0.2.0"
