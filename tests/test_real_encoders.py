"""Real-encoder checks. These download model weights and are excluded from the default run:

    pytest -m slow                     # every encoder that can run on this machine
    pytest -m slow -k nt-v2-100m       # one encoder
"""

from __future__ import annotations

import pytest

from bridge.encoders import REGISTRY
from bridge.validation import validate_encoder

pytestmark = pytest.mark.slow
LEARNED = [name for name in REGISTRY if not name.startswith("kmer")]


def _has_cuda() -> bool:
    try:
        import torch
    except ImportError:
        return False
    return bool(torch.cuda.is_available())


EXTRA_PACKAGE = {"caduceus": "mamba_ssm", "evo2": "evo2", "alphagenome": "alphagenome_research",
                 "enformer": "enformer_pytorch", "borzoi": "borzoi_pytorch"}


@pytest.mark.parametrize("name", LEARNED)
def test_encoder_passes_validation(name):
    for prefix, package in EXTRA_PACKAGE.items():
        if name.startswith(prefix):
            pytest.importorskip(package)
    if name != "alphagenome":
        pytest.importorskip("torch")
    if REGISTRY[name].gpu_required and not _has_cuda():
        pytest.skip(f"{name} requires a CUDA GPU")
    report = validate_encoder(name)
    failed = [check for check in report["checks"] if not check["passed"]]
    assert report["passed"], failed
