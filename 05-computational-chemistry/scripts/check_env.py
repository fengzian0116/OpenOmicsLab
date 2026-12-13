"""Run from repository root. / 从仓库根目录检查环境，不安装或修改包。"""
from importlib.metadata import PackageNotFoundError, version
from pathlib import Path
import sys


def main():
    root = Path(__file__).resolve().parents[1]
    if Path.cwd().resolve() != root.parent:
        sys.exit("ROOT: open the repository root / 请在仓库根目录运行")
    for filename in ("molecules.csv", "teaching-screen.csv"):
        if not (root / "inputs" / filename).is_file():
            sys.exit(f"INPUT: missing / 缺少 inputs/{filename}")
    if sys.prefix == sys.base_prefix or sys.version_info[:2] != (3, 11):
        sys.exit("PYTHON: use the chapter's Python 3.11 virtual environment")
    issues = []
    for line in (root / "requirements.txt").read_text(encoding="utf-8").splitlines():
        if "==" not in line or line.lstrip().startswith("#"):
            continue
        name, expected = line.strip().split("==")
        try:
            installed = version(name)
        except PackageNotFoundError:
            installed = "missing"
        if installed != expected:
            issues.append(f"{name} expected {expected}, found {installed}")
    if issues:
        sys.exit("PACKAGES: sync requirements.txt\n" + "\n".join(issues))
    # Imports also test native libraries. / 导入同时检查本机动态库是否可用。
    from common import require
    import openmm
    from pyscf import gto
    from rdkit import Chem

    platforms = [openmm.Platform.getPlatform(i).getName()
                 for i in range(openmm.Platform.getNumPlatforms())]
    if "CPU" not in platforms:
        sys.exit(f"OpenMM CPU unavailable / 未加载 CPU 插件 ({platforms}). "
                 "Check OPENMM_PLUGIN_DIR. On Windows try an ASCII-only venv path. "
                 "Windows 可改用纯英文路径下的虚拟环境，见 docs/setup.md#chemistry")
    require(gto.M(atom="H 0 0 0; H 0 0 0.74", basis="sto-3g", verbose=0).nelectron == 2,
            "H2 electron count")
    require(Chem.MolToSmiles(Chem.MolFromSmiles("OCC")) == "CCO", "canonical SMILES")
    print(f"READY | CPU | H2: 2 electrons | OCC -> CCO | Python {sys.version.split()[0]}")


if __name__ == "__main__":
    main()
