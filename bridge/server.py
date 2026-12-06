"""A small HTTP service around one loaded detector.

The service holds a single model and runs one scan at a time. It performs no
authentication; bind it to localhost or place it behind a gateway.
"""

import threading
from typing import Any, Dict, Optional

from . import __version__, serialize
from .output import element_record, track_runs
from .scan import Detector, ScanConfig, scan_sequence
from .sequence import normalize


def create_app(detector: Detector, screen: Optional[Detector] = None, max_bases: int = 2_000_000):
    """Build the FastAPI application for ``detector``."""
    from fastapi import FastAPI, HTTPException
    from fastapi.exceptions import RequestValidationError
    from fastapi.responses import JSONResponse
    from pydantic import BaseModel, Field

    class ScanRequest(BaseModel):
        sequence: str = Field(..., min_length=1, description="DNA sequence (IUPAC codes other than ACGT become N)")
        name: str = Field("sequence", max_length=200)
        stride: Optional[int] = Field(None, ge=1)
        min_length: Optional[int] = Field(None, ge=1)
        merge_gap: Optional[int] = Field(None, ge=0)
        min_support: float = Field(0.5, gt=0, le=1)
        thresholds: Dict[str, float] = Field(default_factory=dict)

    app = FastAPI(title="BRIDGE-LM", version=__version__)
    lock = threading.Lock()

    @app.exception_handler(RequestValidationError)
    def invalid_request(_, exc: RequestValidationError) -> JSONResponse:
        # The default handler echoes offending values and cannot serialise NaN or Infinity.
        problems = [{"field": ".".join(str(part) for part in error.get("loc", ())), "message": error.get("msg", "")}
                    for error in exc.errors()]
        return JSONResponse(status_code=422, content={"detail": problems})

    @app.get("/health")
    def health() -> Dict[str, str]:
        return {"status": "ok", "version": __version__}

    @app.get("/v1/model")
    def model() -> Dict[str, Any]:
        probe = detector.probe
        return serialize.to_jsonable({
            "encoder": detector.encoder.spec(),
            "mode": detector.mode,
            "task": probe.task,
            "classes": probe.classes,
            "thresholds": probe.thresholds,
            "window": probe.meta.get("window"),
            "bin_size": probe.meta.get("bin_size"),
            "metrics": probe.meta.get("metrics"),
            "max_bases": max_bases,
        })

    @app.post("/v1/scan")
    def scan(request: ScanRequest) -> Dict[str, Any]:
        if len(request.sequence) > max_bases:
            raise HTTPException(413, f"sequence exceeds the limit of {max_bases} bp")
        try:
            sequence = normalize(request.sequence)
            if not sequence:
                raise ValueError("the sequence is empty")
            config = ScanConfig(stride=request.stride, min_length=request.min_length, merge_gap=request.merge_gap,
                                min_support=request.min_support, thresholds=request.thresholds)
            with lock:
                result = scan_sequence(detector, sequence, request.name, screen=screen, config=config)
        except ValueError as exc:
            raise HTTPException(422, str(exc)) from exc
        response = {"stats": result.stats, "elements": [element_record(e) for e in result.elements]}
        if detector.probe.is_regression:  # predicted values as (start, end, value) runs per target
            response["tracks"] = {name: [run for track in result.tracks for run in track_runs(track, column)]
                                  for column, name in enumerate(detector.probe.outputs)}
        return serialize.to_jsonable(response)

    return app
