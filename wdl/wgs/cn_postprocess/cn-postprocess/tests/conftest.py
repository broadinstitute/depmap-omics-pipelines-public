"""
Shared fixtures. The `fixtures/ACH-000811/` directory holds real abs2 output for one
DepMap WGS sample: the full `solutions.tsv` (33 candidate solutions) and
`segfile_best.tsv` restricted to chr17-chr22 (269 segments) to keep the repo small.
`best_solution.tsv` is hand-built in abs2's format from that `solutions.tsv` (that run
predates the file): best purity/ploidy, confidence = LL gap to the runner-up (24.29),
warnings left empty since the overdispersion check could not be reproduced.
"""

from pathlib import Path

import pandas as pd
import pytest

from cn_postprocess.segments import read_segfile
from cn_postprocess.types import Segfile, type_data_frame

FIXTURES = Path(__file__).parent / "fixtures"
SAMPLE = "ACH-000811"


@pytest.fixture
def segfile_path() -> Path:
    return FIXTURES / SAMPLE / "segfile_best.tsv"


@pytest.fixture
def solutions_path() -> Path:
    return FIXTURES / SAMPLE / "solutions.tsv"


@pytest.fixture
def best_solution_path() -> Path:
    return FIXTURES / SAMPLE / "best_solution.tsv"


@pytest.fixture
def seg(segfile_path):
    return read_segfile(segfile_path, sample_id=SAMPLE)


def make_seg(rows: list[dict]):
    """
    Build a validated segfile from compact dicts. Each row needs `chrom`, `start`,
    `end`, `tau`; `minor`/`major` default to a tau/2 split, sigmas default to 0.01.
    """

    recs = []
    for r in rows:
        tau = r["tau"]
        minor = r.get("minor", tau / 2)
        major = r.get("major", tau - minor)
        recs.append(
            {
                "Chromosome": r["chrom"],
                "Start.bp": r["start"],
                "End.bp": r["end"],
                "length": r["end"] - r["start"],
                "tau": tau,
                "sigma.tau": r.get("sigma_tau", 0.01),
                "mu.minor": minor,
                "sigma.minor": 0.01,
                "mu.major": major,
                "sigma.major": 0.01,
            }
        )
    return type_data_frame(pd.DataFrame(recs), Segfile)
