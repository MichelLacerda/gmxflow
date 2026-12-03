from __future__ import annotations

import shutil
import subprocess
import sys
from pathlib import Path

from pydantic import BaseModel, Field

from gmxflow.config import GmxFlowConfig
from gmxflow.external_tools import cgenff_converter_path
from gmxflow.forcefields import forcefield_search_paths, resolve_forcefield
from gmxflow.runner import format_command


class LigandPreparationResult(BaseModel):
    resname: str
    command: list[str]
    workdir: Path
    stdout: str
    stderr: str
    returncode: int
    warnings: list[str] = Field(default_factory=list)
    itp_path: Path
    prm_path: Path | None
    top_path: Path | None
    pdb_path: Path


def prepare_ligand(
    config: GmxFlowConfig,
    project_root: Path,
    force_field_dir: Path | None = None,
    force: bool = False,
) -> LigandPreparationResult:
    if config.input.ligand_topology_source == "external":
        if force_field_dir is not None:
            raise ValueError(
                "--force-field-dir só pode ser usado com "
                "input.ligand_topology_source = 'cgenff'."
            )
        return import_ligand_topology(config, project_root, force=force)

    project_root = project_root.expanduser().resolve()
    workdir = project_root / "work" / "ligand"

    mol2_path = _required_project_file(
        config.input.ligand_mol2,
        project_root,
        "input.ligand_mol2",
    )
    str_path = _required_project_file(
        config.input.ligand_str,
        project_root,
        "input.ligand_str",
    )
    location = resolve_forcefield(
        name=config.force_field.name,
        project_root=project_root,
        explicit=force_field_dir,
    )
    if location is None:
        searched = "\n".join(
            f"- {path}"
            for path in forcefield_search_paths(config.force_field.name, project_root)
        )
        raise FileNotFoundError(
            "Diretório de force field CHARMM não encontrado. Instale-o com "
            "`gmxflow forcefield install` ou informe --force-field-dir.\n"
            f"Buscado em:\n{searched}"
        )
    ff_dir = location.path
    resname = config.input.ligand_resname.strip()
    if not resname:
        raise ValueError("input.ligand_resname deve ser informado para ligante pequeno.")
    prefix = resname.lower()
    expected_outputs = (
        workdir / f"{prefix}.itp",
        workdir / f"{prefix}.prm",
        workdir / f"{prefix}.top",
        workdir / f"{prefix}_ini.pdb",
    )
    existing_outputs = [path for path in expected_outputs if path.exists()]
    if existing_outputs and not force:
        formatted = "\n".join(f"- {path}" for path in existing_outputs)
        raise FileExistsError(
            "Arquivos de topologia do ligante já existem; nada foi sobrescrito.\n"
            f"{formatted}\nUse --force para regenerá-los."
        )
    validation_warnings = _validate_ligand_inputs(
        mol2_path=mol2_path,
        str_path=str_path,
        expected_resname=resname,
    )

    script = cgenff_converter_path()
    command = [
        sys.executable,
        str(script),
        resname,
        str(mol2_path),
        str(str_path),
        str(ff_dir),
    ]
    workdir.mkdir(parents=True, exist_ok=True)
    completed = subprocess.run(
        command,
        cwd=workdir,
        text=True,
        capture_output=True,
        check=False,
    )

    result = LigandPreparationResult(
        resname=resname,
        command=command,
        workdir=workdir,
        stdout=completed.stdout,
        stderr=completed.stderr,
        returncode=completed.returncode,
        warnings=validation_warnings,
        itp_path=workdir / f"{prefix}.itp",
        prm_path=workdir / f"{prefix}.prm",
        top_path=workdir / f"{prefix}.top",
        pdb_path=workdir / f"{prefix}_ini.pdb",
    )
    if completed.returncode != 0:
        raise RuntimeError(
            f"Preparação do ligante falhou com codigo {completed.returncode}: "
            f"{format_command(command)}\n{completed.stderr.strip()}"
        )
    _require_outputs(result)
    _validate_generated_ligand_pdb(
        pdb_path=result.pdb_path,
        expected_atoms=len(_mol2_atom_names(mol2_path)),
    )
    _normalize_ligand_itp(result.itp_path, resname=resname)
    return result


def import_ligand_topology(
    config: GmxFlowConfig,
    project_root: Path,
    force: bool = False,
) -> LigandPreparationResult:
    project_root = project_root.expanduser().resolve()
    source_itp = _required_project_file(
        config.input.ligand_itp, project_root, "input.ligand_itp"
    )
    source_pdb = _required_project_file(
        config.input.ligand_pdb, project_root, "input.ligand_pdb"
    )
    source_prm = (
        _required_project_file(config.input.ligand_prm, project_root, "input.ligand_prm")
        if config.input.ligand_prm.strip()
        else None
    )
    expected_atom_names = _itp_atom_names(source_itp)
    molecule_name = _itp_molecule_name(source_itp)
    if molecule_name != config.input.ligand_resname:
        raise ValueError(
            f"input.ligand_resname ({config.input.ligand_resname}) deve corresponder "
            f"ao nome da seção [ moleculetype ] do ITP ({molecule_name})."
        )
    observed_atom_names = _pdb_atom_names(source_pdb)
    if expected_atom_names != observed_atom_names:
        raise ValueError(
            "A ordem e os nomes dos átomos em input.ligand_pdb devem corresponder "
            "à seção [ atoms ] de input.ligand_itp. Confira os arquivos exportados "
            "pelo CHARMM-GUI/SilcsBio."
        )

    workdir = project_root / "work" / "ligand"
    prefix = config.input.ligand_resname.strip().lower()
    outputs = {"pdb": workdir / f"{prefix}_ini.pdb"}
    existing = [path for path in outputs.values() if path.exists()]
    if existing and not force:
        formatted = "\n".join(f"- {path}" for path in existing)
        raise FileExistsError(
            "Arquivos importados do ligante já existem; nada foi sobrescrito.\n"
            f"{formatted}\nUse --force para regenerá-los."
        )

    workdir.mkdir(parents=True, exist_ok=True)
    shutil.copy2(source_pdb, outputs["pdb"])
    return LigandPreparationResult(
        resname=config.input.ligand_resname,
        command=[],
        workdir=workdir,
        stdout="",
        stderr="",
        returncode=0,
        itp_path=source_itp,
        prm_path=source_prm,
        top_path=None,
        pdb_path=outputs["pdb"],
    )


def _itp_atom_names(path: Path) -> list[str]:
    names: list[str] = []
    in_atoms = False
    for line in path.read_text(encoding="utf-8").splitlines():
        stripped = line.split(";", maxsplit=1)[0].strip()
        if stripped.startswith("[") and stripped.endswith("]"):
            in_atoms = stripped[1:-1].strip().lower() == "atoms"
            continue
        if not in_atoms or not stripped or stripped.startswith("#"):
            continue
        fields = stripped.split()
        if len(fields) < 5:
            raise ValueError(f"Linha inválida na seção [ atoms ] de {path}: {line}")
        names.append(fields[4])
    if not names:
        raise ValueError(f"Nenhum átomo encontrado na seção [ atoms ] de {path}.")
    return names


def _itp_molecule_name(path: Path) -> str:
    in_molecule_type = False
    for line in path.read_text(encoding="utf-8").splitlines():
        stripped = line.split(";", maxsplit=1)[0].strip()
        if stripped.startswith("[") and stripped.endswith("]"):
            in_molecule_type = (
                stripped[1:-1].strip().lower() == "moleculetype"
            )
            continue
        if in_molecule_type and stripped and not stripped.startswith("#"):
            return stripped.split()[0]
    raise ValueError(f"Nenhuma seção [ moleculetype ] encontrada em {path}.")


def _pdb_atom_names(path: Path) -> list[str]:
    names = [
        line[12:16].strip()
        for line in path.read_text(encoding="utf-8").splitlines()
        if line.startswith(("ATOM", "HETATM"))
    ]
    if not names:
        raise ValueError(f"Nenhum registro ATOM/HETATM encontrado em {path}.")
    return names


def _required_project_file(value: str, project_root: Path, field_name: str) -> Path:
    if not value.strip():
        raise ValueError(f"{field_name} deve ser informado para ligante pequeno.")
    path = _resolve_project_path(value, project_root)
    if not path.is_file():
        raise FileNotFoundError(f"Arquivo não encontrado em {field_name}: {path}")
    return path


def _resolve_project_path(value: str, project_root: Path) -> Path:
    path = Path(value).expanduser()
    if path.is_absolute():
        return path
    return project_root / path


def _require_outputs(result: LigandPreparationResult) -> None:
    if result.prm_path is None or result.top_path is None:
        raise RuntimeError("O conversor CGenFF não declarou todos os arquivos esperados.")
    missing = [
        path
        for path in (result.itp_path, result.prm_path, result.top_path, result.pdb_path)
        if not path.is_file()
    ]
    if missing:
        missing_text = "\n".join(f"- {path}" for path in missing)
        raise RuntimeError(
            "Conversor CGenFF finalizou, mas outputs esperados não foram encontrados:\n"
            f"{missing_text}"
        )


def _normalize_ligand_itp(path: Path, resname: str) -> None:
    lines = path.read_text(encoding="utf-8").splitlines()
    normalized: list[str] = []
    section = ""
    replace_next_moleculetype = False
    for line in lines:
        stripped = line.strip()
        if stripped.startswith("[") and stripped.endswith("]"):
            section = stripped.lower()
            replace_next_moleculetype = section == "[ moleculetype ]"
            normalized.append(line)
            continue
        if replace_next_moleculetype and stripped and not stripped.startswith(";"):
            normalized.append(_replace_first_field(line, resname))
            replace_next_moleculetype = False
            continue
        if section == "[ atoms ]" and stripped and not stripped.startswith(";"):
            normalized.append(_replace_field(line, index=3, value=resname))
            continue
        normalized.append(line)
    path.write_text("\n".join(normalized).rstrip() + "\n", encoding="utf-8")


def _replace_first_field(line: str, value: str) -> str:
    return _replace_field(line, index=0, value=value)


def _replace_field(line: str, index: int, value: str) -> str:
    body, separator, comment = line.partition(";")
    fields = body.split()
    if len(fields) <= index:
        return line
    fields[index] = value
    rewritten = " ".join(fields)
    if separator:
        return f"{rewritten} {separator}{comment}"
    return rewritten


def _validate_ligand_inputs(
    mol2_path: Path,
    str_path: Path,
    expected_resname: str,
) -> list[str]:
    _validate_stream_resname(str_path, expected_resname=expected_resname)
    mol2_atoms = _mol2_atom_names(mol2_path)
    stream_atoms = _stream_atom_names(str_path)
    if not mol2_atoms:
        raise ValueError(f"Não foi possível detectar átomos no arquivo .mol2: {mol2_path}")
    if not stream_atoms:
        raise ValueError(f"Não foi possível detectar átomos ATOM no arquivo .str: {str_path}")
    warnings = _stream_penalty_warnings(str_path)
    if mol2_atoms != stream_atoms:
        if _atom_names_compatible(mol2_atoms, stream_atoms):
            warnings.append(
                "Nomes de hidrogênios diferem entre .mol2 e .str, mas a ordem "
                "e os átomos pesados são compatíveis. Isso é comum quando Open Babel "
                "gera hidrogênios genéricos como H e CGenFF renomeia para H1, H2, ..."
            )
            return warnings
        raise ValueError(
            "A lista de átomos do .mol2 não corresponde ao arquivo .str.\n"
            f"mol2 ({len(mol2_atoms)}): {', '.join(mol2_atoms)}\n"
            f"str ({len(stream_atoms)}): {', '.join(stream_atoms)}"
        )
    return warnings


def _validate_stream_resname(str_path: Path, expected_resname: str) -> None:
    actual_resname = _stream_resname(str_path)
    if actual_resname is None:
        raise ValueError(f"Não foi possível detectar RESI no arquivo .str: {str_path}")
    if actual_resname != expected_resname:
        raise ValueError(
            "input.ligand_resname não corresponde ao RESI do arquivo .str.\n"
            f"project.toml: {expected_resname}\n"
            f"ligand.str: {actual_resname}"
        )


def _stream_resname(str_path: Path) -> str | None:
    for line in str_path.read_text(encoding="utf-8").splitlines():
        stripped = line.strip()
        if stripped.startswith("RESI "):
            parts = stripped.split()
            if len(parts) >= 2:
                return parts[1]
    return None


def _mol2_atom_names(mol2_path: Path) -> list[str]:
    atoms: list[str] = []
    in_atoms = False
    for line in mol2_path.read_text(encoding="utf-8").splitlines():
        stripped = line.strip()
        if stripped == "@<TRIPOS>ATOM":
            in_atoms = True
            continue
        if stripped.startswith("@<TRIPOS>") and in_atoms:
            break
        if not in_atoms or not stripped:
            continue
        parts = stripped.split()
        if len(parts) >= 2:
            atoms.append(parts[1])
    return atoms


def _stream_atom_names(str_path: Path) -> list[str]:
    atoms: list[str] = []
    in_residue = False
    for line in str_path.read_text(encoding="utf-8").splitlines():
        stripped = line.strip()
        if stripped.startswith("RESI "):
            in_residue = True
            continue
        if in_residue and stripped.startswith(("BOND", "DOUBLE", "IMPR", "END")):
            break
        if in_residue and stripped.startswith("ATOM "):
            parts = stripped.split()
            if len(parts) >= 2:
                atoms.append(parts[1])
    return atoms


def _atom_names_compatible(mol2_atoms: list[str], stream_atoms: list[str]) -> bool:
    if len(mol2_atoms) != len(stream_atoms):
        return False
    for mol2_atom, stream_atom in zip(mol2_atoms, stream_atoms, strict=True):
        if mol2_atom == stream_atom:
            continue
        if _atom_name_element(mol2_atom) != "H" or _atom_name_element(stream_atom) != "H":
            return False
    return True


def _atom_name_element(name: str) -> str:
    for char in name.strip():
        if char.isalpha():
            return char.upper()
    return ""


def _validate_generated_ligand_pdb(pdb_path: Path, expected_atoms: int) -> None:
    actual_atoms = sum(
        1
        for line in pdb_path.read_text(encoding="utf-8").splitlines()
        if line.startswith(("ATOM", "HETATM"))
    )
    if actual_atoms != expected_atoms:
        raise RuntimeError(
            "PDB gerado pelo conversor não corresponde ao .mol2 de entrada.\n"
            f"mol2: {expected_atoms} átomos\n"
            f"pdb: {actual_atoms} átomos\n"
            f"arquivo: {pdb_path}"
        )


def _stream_penalty_warnings(str_path: Path) -> list[str]:
    warnings: list[str] = []
    penalties: list[float] = []
    for line in str_path.read_text(encoding="utf-8").splitlines():
        lowered = line.lower()
        if "penalty" not in lowered:
            continue
        for raw in lowered.replace("=", " ").replace(":", " ").split():
            try:
                penalties.append(float(raw))
            except ValueError:
                continue
    high = [penalty for penalty in penalties if penalty >= 50]
    if high:
        warnings.append(
            "Penalties CGenFF altos detectados no .str "
            f"(máximo {max(high):.3f}). Revise a parametrização antes de interpretar resultados."
        )
    return warnings
