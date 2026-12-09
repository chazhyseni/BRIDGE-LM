"""BRIDGE-LM: regulatory elements of a genome without functional data.

A detector is a DNA sequence encoder, optionally fine-tuned, with a linear
model on its embeddings; it scores windows of a genome for one kind of
element. A combiner joins detector scores with gene models. The same
training, scanning and evaluation code runs on a k-mer baseline, on DNA
language models and on long-context sequence-to-function trunks.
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
