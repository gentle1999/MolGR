"""Ranked candidate delivery and first-hit scoring for source geometries."""

from __future__ import annotations

import signal
import time
from dataclasses import dataclass, field
from itertools import islice

from rdkit import Chem


RANKED_METHOD_IDS = ("molgr_cpp", "molgr_fallback", "yarp", "arc_perceive")


def generate(conn, method, case, top_k, timeout):
    """Retain ARC deliveries across worker exits. Other adapters return a batch."""
    stream = method.method_id == "arc_perceive"
    started = time.monotonic()
    conn.send(("generating", started))
    signal.setitimer(signal.ITIMER_REAL, timeout)
    graphs = []
    error = None
    try:
        for graph in islice(method.iter_candidates(case, top_k=top_k), top_k):
            if stream:
                conn.send(("candidate", graph.ToBinary(Chem.PropertyPickleOptions.AllProps)))
            else:
                graphs.append(graph)
    except (Exception, SystemExit) as exc:
        error = repr(exc)
        graphs.clear()
    finally:
        elapsed = time.monotonic() - started
        signal.setitimer(signal.ITIMER_REAL, 0)
    status = "error" if error else "ok"
    if elapsed >= timeout:
        status, elapsed = "timeout", timeout
        graphs.clear()
    binaries = [g.ToBinary(Chem.PropertyPickleOptions.AllProps) for g in graphs]
    conn.send(("generated", (status, elapsed * 1000, error, binaries)))


@dataclass
class RankedAttempt:
    case_id: int
    graphs: list = field(default_factory=list)
    decisions: list = field(default_factory=list)
    status: str = "ok"
    method_ms: float | None = None
    error: str | None = None
    interrupted_phase: str | None = None

    @property
    def first_hit(self):
        if self.decisions and self.decisions[-1]["decision"] == "equivalent":
            return len(self.decisions)
        return None

    @property
    def needs_score(self):
        return self.first_hit is None and len(self.decisions) < len(self.graphs)

    def record(self):
        decision = None
        if self.first_hit:
            decision = "equivalent"
        elif self.decisions:
            uncertain = any(d["decision"] == "inconclusive" for d in self.decisions)
            decision = "inconclusive" if uncertain else "not_equivalent"
        return {
            "status": self.status,
            "method_ms": self.method_ms,
            "error": self.error,
            "interrupted_phase": self.interrupted_phase,
            "candidate_count": len(self.graphs),
            "first_hit": self.first_hit,
            "rank_decisions": self.decisions,
            "decision": decision,
        }
