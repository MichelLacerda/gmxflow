from __future__ import annotations

import hashlib
from pathlib import Path


def cgenff_converter_directory() -> Path:
    """Locate the bundled converter or its source checkout for developers."""
    package_path = Path(__file__).resolve().parent / "_vendor"
    if (package_path / "cgenff_charmm2gmx.py").is_file():
        return package_path
    repository_root = Path(__file__).resolve().parents[2]
    return repository_root / "vendor" / "cgenff_charmm2gmx"


def cgenff_converter_path() -> Path:
    script = cgenff_converter_directory() / "cgenff_charmm2gmx.py"
    if not script.is_file():
        raise FileNotFoundError(
            "O conversor CGenFF não está presente nesta instalação do gmxflow. "
            "Reinstale o pacote a partir de uma distribuição completa."
        )
    return script


def cgenff_converter_fingerprint() -> str:
    """Return a content fingerprint without relying on Git at runtime."""
    return hashlib.sha256(cgenff_converter_path().read_bytes()).hexdigest()[:12]
