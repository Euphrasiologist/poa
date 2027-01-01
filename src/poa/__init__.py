"""poa's reference builders: the Python that makes the profiles and tables the poa binary
embeds (data/pipeline/ of the repository). poa itself is the Rust binary (rust/); the Python
pipeline it was ported from is in the repository's history up to tag 0.4.0."""

from pathlib import Path

__version__ = "0.4.0"

# the reference tree the builders read and write: the repository's data/pipeline/ (so run them
# from a checkout, or an editable install of one)
PIPELINE_DIR = Path(__file__).resolve().parents[2] / "data" / "pipeline"
