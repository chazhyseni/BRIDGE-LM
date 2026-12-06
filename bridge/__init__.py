"""BRIDGE-LM: regulatory-element detection with frozen genomic sequence encoders.

A detector is a linear probe trained on the embeddings of a frozen
encoder. The same training, scanning and evaluation code runs on a k-mer
baseline, on DNA language models and on long-context sequence-to-function
trunks, so that any encoder can be compared with any other on the user's own
labelled data.
"""

__version__ = "1.0.0"
__author__ = "Chaz Hyseni"

from .encoders import REGISTRY, build_encoder
from .probe import Probe, fit_probe
from .scan import Detector, Element, ScanConfig, ScanResult, scan_sequence

__all__ = [
    "REGISTRY",
    "Detector",
    "Element",
    "Probe",
    "ScanConfig",
    "ScanResult",
    "build_encoder",
    "fit_probe",
    "scan_sequence",
]
