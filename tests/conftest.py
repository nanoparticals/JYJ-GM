"""测试统一使用临时输出目录和单线程 BLAS。"""

import pytest
from threadpoolctl import threadpool_limits

from src.config import load_config


@pytest.fixture(scope="session", autouse=True)
def small_matrix_threads():
    with threadpool_limits(limits=1, user_api="blas"):
        yield


@pytest.fixture
def cfg(tmp_path):
    settings = load_config(out=tmp_path / "out", epochs=2)
    settings["output"]["plot"] = False
    return settings
