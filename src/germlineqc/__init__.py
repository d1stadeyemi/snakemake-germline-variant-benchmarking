"""germlineqc: sample- and run-level QC for germline NGS pipelines.

Parses standard tool outputs (fastp, samtools, Picard, mosdepth, bcftools)
into Metric objects, evaluates them against configurable PASS/WARN/FAIL
thresholds, and reports one QC row per sample.
"""

from germlineqc.mendelian import MendelianResult
from germlineqc.metrics import Metric
from germlineqc.run import RunQC
from germlineqc.sample import SampleQC
from germlineqc.status import QCStatus
from germlineqc.thresholds import Threshold, load_thresholds

__version__ = "0.1.0"
__all__ = [
    "MendelianResult", "Metric", "QCStatus", "RunQC", "SampleQC", "Threshold", "load_thresholds",
]
