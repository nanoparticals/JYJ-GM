"""通用夹具。每个测试写入独立临时目录，不覆盖用户计算结果。"""

from pathlib import Path

import pytest
from threadpoolctl import threadpool_limits

from utils.settings import load_config

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture(scope="session", autouse=True)
def small_matrix_threads():
    with threadpool_limits(limits=1, user_api="blas"):
        yield


@pytest.fixture
def cfg(tmp_path):
    cfg = load_config(ROOT / "config.yaml")
    cfg["search"].update(population_size=5, epochs=2)
    cfg["io"].update(
        outdir=str(tmp_path / "out"), pop_init_traj=str(tmp_path / "init.traj"), plot=False
    )
    return cfg
