"""下载 Au₂Pt₂ / Au(111) 示例使用的 UNEP-v1 权重，保留已有的本地模型。"""

from hashlib import sha256
from pathlib import Path
from urllib.request import urlopen

# GPUMD v5.9.1 中 Song 等人发表的 16 元金属势，固定版本和校验值。
URL = (
    "https://raw.githubusercontent.com/brucefan1983/GPUMD/"
    "11ba6fbdb4d71b2cdb351b39972fa057521585b3/potentials/nep/"
    "Song-2024-UNEP-v1-AgAlAuCrCuMgMoNiPbPdPtTaTiVWZr.txt"
)
SHA256 = "8f97c30cc366c30e687a8672bd8d76e624a16caf4337b1277a44aa166c5bceb4"
MODEL = Path(__file__).resolve().parents[1] / "models" / "nep.txt"


def main():
    if MODEL.exists():
        if MODEL.is_file() and sha256(MODEL.read_bytes()).hexdigest() == SHA256:
            print(f"示例模型已就绪 {MODEL}")
            return
        raise SystemExit(f"已保留现有文件 {MODEL}，请在 calculator.model_path 中选择模型")

    with urlopen(URL, timeout=60) as response:
        weights = response.read()
    if sha256(weights).hexdigest() != SHA256:
        raise SystemExit("UNEP-v1 文件校验失败，请重新下载")
    MODEL.parent.mkdir(parents=True, exist_ok=True)
    with MODEL.open("xb") as stream:
        stream.write(weights)
    print(f"已保存 UNEP-v1 模型 {MODEL}")


if __name__ == "__main__":
    main()
