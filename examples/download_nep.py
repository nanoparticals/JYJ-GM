"""下载 Au–Pt 示例的 UNEP-v1 或 Pd–O 示例的 NEP89，保留已有的本地模型。"""

import argparse
from hashlib import sha256
from pathlib import Path
from urllib.request import urlopen

# GPUMD v5.9.1 中 Song 等人发表的 16 元金属势，固定版本和校验值。
BASE = (
    "https://raw.githubusercontent.com/brucefan1983/GPUMD/"
    "11ba6fbdb4d71b2cdb351b39972fa057521585b3/potentials/nep/"
)
URL = BASE + "Song-2024-UNEP-v1-AgAlAuCrCuMgMoNiPbPdPtTaTiVWZr.txt"
SHA256 = "8f97c30cc366c30e687a8672bd8d76e624a16caf4337b1277a44aa166c5bceb4"
NEP89_SHA256 = "75168ece02e840e4a32644f982b78d43cba697f5b64b4c8134ab66c7a8c28be1"
MODEL = Path(__file__).resolve().parents[1] / "models" / "nep.txt"


def main(nep89=False):
    path, url, digest = MODEL, URL, SHA256
    if nep89:
        path = MODEL.with_name("nep89.txt")
        url = BASE + "nep89_20250409/nep89_20250409.txt"
        digest = NEP89_SHA256
    if path.exists():
        if path.is_file() and sha256(path.read_bytes()).hexdigest() == digest:
            print(f"示例模型已就绪 {path}")
            return
        raise SystemExit(f"已保留现有文件 {path}，请在 calculator.model_path 中选择模型")

    with urlopen(url, timeout=60) as response:
        weights = response.read()
    if sha256(weights).hexdigest() != digest:
        raise SystemExit(f"{path.name} 文件校验失败，请重新下载")
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("xb") as stream:
        stream.write(weights)
    print(f"已保存 NEP 模型 {path}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--nep89", action="store_true", help="下载 Pd–O 算例使用的 NEP89")
    main(parser.parse_args().nep89)
