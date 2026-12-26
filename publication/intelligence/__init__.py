"""Scientific intelligence layer: a LangGraph engine that turns the thesis repository into an
evidence-grounded framing for PLOS Computational Biology. See ../AGENTS.md for ownership and rules."""
import sys
from pathlib import Path

PUB = Path(__file__).resolve().parents[1]
REPO = PUB.parent
if str(PUB / "scripts") not in sys.path:  # reuse the existing pipeline's modules, never copy them
    sys.path.insert(0, str(PUB / "scripts"))
