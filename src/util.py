"""Checked tabular I/O. Legacy executable pickle inputs are unsupported."""
from .core import check, digest, read, save
from .study import paired, partition, evaluate, figure4_plan
from .workflow import load_inputs, figure5_input, future_evaluation
