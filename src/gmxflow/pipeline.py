from __future__ import annotations

import os
import shutil
from collections.abc import Callable, Mapping, Sequence as SequenceABC
from copy import deepcopy
from dataclasses import dataclass, field
from pathlib import Path
from types import MappingProxyType
from typing import TYPE_CHECKING, Protocol, cast

from gmxflow.command import Command, CommandSpec, ProcessCommand
from gmxflow.command_executor import CommandResult
from gmxflow.config import GmxFlowConfig
from gmxflow.external_tools import cgenff_converter_fingerprint
from gmxflow.forcefields import resolve_forcefield
from gmxflow.runner import gmx_executable

if TYPE_CHECKING:
    from gmxflow.command_executor import CommandExecutor
    from gmxflow.executor import WorkflowExecutionReport, WorkflowStepResult


REAL_EXECUTION_STEPS = frozenset(
    {
        "prepare",
        "ligand-topology",
        "protein-topology",
        "assemble-complex",
        "topology",
        "box",
        "solvate",
        "ions-grompp",
        "ions",
        "em-grompp",
        "em",
        "nvt-grompp",
        "nvt",
        "npt-grompp",
        "npt",
        "production-grompp",
        "production",
        "thermodynamics",
        "pbc-nojump",
        "pbc-center",
        "fit",
        "analysis",
        "interaction-energy",
        "sasa",
        "plots",
        "report",
    }
)


def _path_artifact(path: Path) -> Artifact:
    resolved_path = path.expanduser().resolve()
    return Artifact(
        key=str(resolved_path),
        kind=resolved_path.suffix.lstrip(".") or "file",
        path=resolved_path,
    )


@dataclass(frozen=True)
class Artifact:
    """Artifact identity and optional project-relative or absolute file path.

    Custom Steps should set ``path`` for files used by CLI preflight and execution.
    """

    key: str
    kind: str
    path: Path | None = None

    def __post_init__(self) -> None:
        if not self.key.strip():
            raise ValueError("Artifact.key não pode ser vazio")
        if not self.kind.strip():
            raise ValueError("Artifact.kind não pode ser vazio")


class Step(Protocol):
    """Structural contract for a step in a declarative workflow."""

    id: str
    name: str
    inputs: tuple[Artifact, ...]
    outputs: tuple[Artifact, ...]
    version: str
    state: Mapping[str, object]

    def run(self, context: RunContext) -> None: ...


class RunContext(Protocol):
    """Capabilities available to a step while the executor runs it."""

    project_root: Path

    def input_path(self, artifact: Artifact) -> Path: ...

    def output_path(self, artifact: Artifact) -> Path: ...

    def run_command(
        self,
        command: Command | CommandSpec | SequenceABC[str],
        *,
        cwd: Path | None = None,
        env: Mapping[str, str] | None = None,
        stdin: str | None = None,
    ) -> CommandResult: ...


@dataclass
class GromacsCommandStep:
    """Shared command execution mechanics for concrete workflow steps."""

    id: str
    name: str
    command: tuple[str, ...]
    workdir: Path
    input_paths: tuple[Path, ...]
    output_paths: tuple[Path, ...]
    requires_gromacs: bool = True
    inputs: tuple[Artifact, ...] = field(init=False)
    outputs: tuple[Artifact, ...] = field(init=False)
    stdin: str | None = None
    env: Mapping[str, str] = field(default_factory=lambda: MappingProxyType({}))
    state: Mapping[str, object] = field(default_factory=lambda: MappingProxyType({}))
    version: str = "1"

    def __post_init__(self) -> None:
        self.inputs = tuple(_path_artifact(path) for path in self.input_paths)
        self.outputs = tuple(_path_artifact(path) for path in self.output_paths)

    def run(self, context: RunContext) -> None:
        for artifact in self.inputs:
            context.input_path(artifact)
        for artifact in self.outputs:
            context.output_path(artifact)
        for command in self.commands():
            context.run_command(command)

    def commands(self) -> tuple[ProcessCommand, ...]:
        """Build the process commands for this Step without executing them."""
        return (
            ProcessCommand(
                CommandSpec(
                    argv=self.command,
                    cwd=self.workdir,
                    env=self.env,
                    stdin=self.stdin,
                    inputs=self.input_paths,
                    outputs=self.output_paths,
                )
            ),
        )


@dataclass
class PrepareComplexStep(GromacsCommandStep):
    """Prepare receptor and optional ligand coordinates from project inputs."""

    @classmethod
    def from_config(
        cls, config: GmxFlowConfig, project_root: Path, config_path: Path
    ) -> PrepareComplexStep:
        root = project_root.expanduser().resolve()
        prep = root / "work" / "prep"
        inputs = [_resolve_from_config(config.input.receptor_pdb, root)]
        outputs = [prep / "receptor_fixed.pdb", prep / "complexo.pdb"]
        if config.input.remove_resnames:
            outputs.insert(0, prep / "receptor_filtered.pdb")
        if config.input.ligand_kind != "none":
            inputs.append(_resolve_from_config(config.input.ligand_pdb, root))
            outputs.insert(1, prep / "ligante_fixed.pdb")
        return cls(
            id="prepare",
            name=(
                "Preparar proteína sem ligante."
                if config.input.ligand_kind == "none"
                else "Preparar complexo receptor-ligante."
            ),
            command=(
                "gmxflow",
                "prepare-complex",
                "--project",
                str(config_path.expanduser().resolve()),
                "--force",
            ),
            workdir=prep,
            input_paths=tuple(inputs),
            output_paths=tuple(outputs),
            requires_gromacs=False,
            state={
                "input.ph": config.input.ph,
                "input.ligand_kind": config.input.ligand_kind,
                "input.ligand_resname": config.input.ligand_resname,
                "input.remove_resnames": config.input.remove_resnames,
                "force_field.name": config.force_field.name,
            },
        )


@dataclass
class LigandTopologyStep(GromacsCommandStep):
    """Convert CGenFF inputs or import an externally generated topology."""

    @classmethod
    def from_config(
        cls, config: GmxFlowConfig, project_root: Path, config_path: Path
    ) -> LigandTopologyStep:
        root = project_root.expanduser().resolve()
        ligand_dir = root / "work" / "ligand"
        prefix = config.input.ligand_resname.lower()
        if config.input.ligand_topology_source == "external":
            if not config.input.ligand_itp.strip():
                raise ValueError(
                    "input.ligand_itp deve apontar para o ITP externo do ligante."
                )
            if not config.input.ligand_pdb.strip():
                raise ValueError(
                    "input.ligand_pdb deve apontar para o PDB da pose do ligante."
                )
            if not config.input.ligand_resname.strip():
                raise ValueError("input.ligand_resname deve ser informado.")
            input_paths = [
                _resolve_from_config(config.input.ligand_itp, root),
                _resolve_from_config(config.input.ligand_pdb, root),
            ]
            if config.input.ligand_prm.strip():
                input_paths.append(_resolve_from_config(config.input.ligand_prm, root))
            output_paths = [ligand_dir / f"{prefix}_ini.pdb"]
            step_name = "Importar topologia externa do ligante para GROMACS."
            converter_fingerprint = None
        else:
            input_paths = [
                _resolve_from_config(config.input.ligand_mol2, root),
                _resolve_from_config(config.input.ligand_str, root),
            ]
            output_paths = [
                ligand_dir / f"{prefix}.itp",
                ligand_dir / f"{prefix}.prm",
                ligand_dir / f"{prefix}.top",
                ligand_dir / f"{prefix}_ini.pdb",
            ]
            step_name = "Converter parâmetros CGenFF do ligante para GROMACS."
            converter_fingerprint = cgenff_converter_fingerprint()
        return cls(
            id="ligand-topology",
            name=step_name,
            command=(
                "gmxflow",
                "prepare-ligand",
                "--project",
                str(config_path.expanduser().resolve()),
                "--force",
            ),
            workdir=ligand_dir,
            input_paths=tuple(input_paths),
            output_paths=tuple(output_paths),
            requires_gromacs=False,
            state={
                "input.ligand_topology_source": config.input.ligand_topology_source,
                "input.ligand_resname": config.input.ligand_resname,
                "converter_fingerprint": converter_fingerprint,
                "force_field.name": config.force_field.name,
            },
        )


@dataclass
class ProteinTopologyStep(GromacsCommandStep):
    """Build the protein-only topology for a small-molecule workflow."""

    @classmethod
    def from_config(
        cls, config: GmxFlowConfig, project_root: Path
    ) -> ProteinTopologyStep:
        root = project_root.expanduser().resolve()
        topo = root / "work" / "topo"
        return cls(
            id="protein-topology",
            name="Gerar topologia da proteína com pdb2gmx.",
            command=(
                gmx_executable(config),
                "pdb2gmx",
                "-f",
                str(root / "work" / "prep" / "receptor_fixed.pdb"),
                "-o",
                "protein.gro",
                "-p",
                "topol.top",
                "-i",
                "posre.itp",
                "-ff",
                config.force_field.name,
                "-water",
                config.force_field.water,
                "-ignh",
                "-ter",
            ),
            workdir=topo,
            input_paths=(root / "work" / "prep" / "receptor_fixed.pdb",),
            output_paths=(topo / "protein.gro", topo / "topol.top"),
            stdin=_terminal_selection_stdin(config, chains=1),
            env=_gromacs_env(config.force_field.name, root),
        )


@dataclass
class BuildTopologyStep(GromacsCommandStep):
    """Build the topology for protein-only and protein-peptide projects."""

    @classmethod
    def from_config(
        cls, config: GmxFlowConfig, project_root: Path
    ) -> BuildTopologyStep:
        root = project_root.expanduser().resolve()
        prep = root / "work" / "prep"
        topo = root / "work" / "topo"
        chains = 1 if config.input.ligand_kind == "none" else 2
        outputs = [topo / "complexo.gro", topo / "topol.top"]
        chain_ids = ("A",) if chains == 1 else ("A", "B")
        outputs.extend(topo / f"topol_Protein_chain_{chain}.itp" for chain in chain_ids)
        outputs.extend(topo / f"posre_Protein_chain_{chain}.itp" for chain in chain_ids)
        return cls(
            id="topology",
            name="Gerar topologia com pdb2gmx.",
            command=(
                gmx_executable(config),
                "pdb2gmx",
                "-f",
                str(prep / "complexo.pdb"),
                "-o",
                "complexo.gro",
                "-p",
                "topol.top",
                "-i",
                "posre.itp",
                "-ff",
                config.force_field.name,
                "-water",
                config.force_field.water,
                "-ignh",
                "-ter",
                "-chainsep",
                "ter",
                "-merge",
                "no",
            ),
            workdir=topo,
            input_paths=(prep / "complexo.pdb",),
            output_paths=tuple(outputs),
            stdin=_terminal_selection_stdin(config, chains=chains),
            env=_gromacs_env(config.force_field.name, root),
            state={
                "input.ph": config.input.ph,
                "force_field.name": config.force_field.name,
            },
        )


@dataclass
class AssembleComplexStep(GromacsCommandStep):
    """Assemble protein and ligand while preserving the protein topology."""

    @classmethod
    def from_config(
        cls, config: GmxFlowConfig, project_root: Path, config_path: Path
    ) -> AssembleComplexStep:
        root = project_root.expanduser().resolve()
        topo = root / "work" / "topo"
        ligand_dir = root / "work" / "ligand"
        prefix = config.input.ligand_resname.lower()
        if config.input.ligand_topology_source == "external":
            ligand_inputs = [
                _resolve_from_config(config.input.ligand_itp, root),
                ligand_dir / f"{prefix}_ini.pdb",
            ]
            if config.input.ligand_prm.strip():
                ligand_inputs.append(_resolve_from_config(config.input.ligand_prm, root))
        else:
            ligand_inputs = [
                ligand_dir / f"{prefix}.itp",
                ligand_dir / f"{prefix}.prm",
                ligand_dir / f"{prefix}_ini.pdb",
            ]
        return cls(
            id="assemble-complex",
            name="Montar complexo proteína-ligante pequeno.",
            command=(
                "gmxflow",
                "assemble-complex",
                "--project",
                str(config_path.expanduser().resolve()),
                "--topology-output",
                str(topo / "topol_complex.top"),
                "--force",
            ),
            workdir=topo,
            input_paths=(
                topo / "protein.gro",
                topo / "topol.top",
                *ligand_inputs,
            ),
            output_paths=(
                topo / "complexo.gro",
                topo / "topol_complex.top",
                topo / ".small_molecule_complex.ok",
            ),
            requires_gromacs=False,
            state={
                "input.ligand_resname": config.input.ligand_resname,
                "solvent.positive_ion": config.solvent.positive_ion,
                "solvent.negative_ion": config.solvent.negative_ion,
            },
        )


@dataclass
class CreateBoxStep(GromacsCommandStep):
    """Create the periodic simulation box around the prepared complex."""

    @classmethod
    def from_config(cls, config: GmxFlowConfig, project_root: Path) -> CreateBoxStep:
        root = project_root.expanduser().resolve()
        topo = root / "work" / "topo"
        box = root / "work" / "box"
        return cls(
            id="box",
            name="Criar caixa de simulação.",
            command=(
                gmx_executable(config),
                "editconf",
                "-f",
                str(topo / "complexo.gro"),
                "-o",
                "box.gro",
                "-c",
                "-d",
                str(config.box.distance_nm),
                "-bt",
                config.box.type,
            ),
            workdir=box,
            input_paths=(topo / "complexo.gro",),
            output_paths=(box / "box.gro",),
            env=_gromacs_env(config.force_field.name, root),
        )


@dataclass
class SolvateSystemStep(GromacsCommandStep):
    """Add solvent while preserving the input topology as a separate file."""

    @classmethod
    def from_config(
        cls, config: GmxFlowConfig, project_root: Path, config_path: Path
    ) -> SolvateSystemStep:
        root = project_root.expanduser().resolve()
        resolved_config = config_path.expanduser().resolve()
        topo = root / "work" / "topo"
        box = root / "work" / "box"
        input_topology = (
            topo / "topol_complex.top"
            if config.input.ligand_kind == "small_molecule"
            else topo / "topol.top"
        )
        output_topology = topo / "topol_solvated.top"
        return cls(
            id="solvate",
            name="Adicionar solvente.",
            command=(
                "gmxflow",
                "solvate-system",
                "--project",
                str(resolved_config),
                "--topology-input",
                str(input_topology),
                "--topology-output",
                str(output_topology),
                "--force",
            ),
            workdir=box,
            input_paths=(box / "box.gro", input_topology),
            output_paths=(box / "solv.gro", output_topology),
            env=_gromacs_env(config.force_field.name, root),
            state={
                "solvent.water_structure": config.solvent.water_structure,
                "solvent.positive_ion": config.solvent.positive_ion,
                "solvent.negative_ion": config.solvent.negative_ion,
                "solvent.salt_concentration_m": config.solvent.salt_concentration_m,
                "solvent.neutralize": config.solvent.neutralize,
            },
        )


@dataclass
class PrepareIonsStep(GromacsCommandStep):
    """Generate the binary input required by GROMACS genion."""

    @classmethod
    def from_config(cls, config: GmxFlowConfig, project_root: Path) -> PrepareIonsStep:
        root = project_root.expanduser().resolve()
        box = root / "work" / "box"
        topology = root / "work" / "topo" / "topol_solvated.top"
        gmx = gmx_executable(config)
        return cls(
            id="ions-grompp",
            name="Preparar entrada binária para adição de íons.",
            command=(
                gmx,
                "grompp",
                "-f",
                "ions.mdp",
                "-c",
                "solv.gro",
                "-p",
                str(topology),
                "-o",
                "ions.tpr",
            ),
            workdir=box,
            input_paths=(box / "ions.mdp", box / "solv.gro", topology),
            output_paths=(box / "ions.tpr", box / "mdout.mdp"),
            env=_gromacs_env(config.force_field.name, root),
        )


@dataclass
class AddIonsStep(GromacsCommandStep):
    """Add ions to the solvated system using the generated GROMACS input."""

    @classmethod
    def from_config(
        cls, config: GmxFlowConfig, project_root: Path, config_path: Path
    ) -> AddIonsStep:
        root = project_root.expanduser().resolve()
        resolved_config = config_path.expanduser().resolve()
        box = root / "work" / "box"
        input_topology = root / "work" / "topo" / "topol_solvated.top"
        output_topology = root / "work" / "topo" / "topol_ions.top"
        return cls(
            id="ions",
            name="Adicionar íons e neutralizar o sistema.",
            command=(
                "gmxflow",
                "genion-system",
                "--project",
                str(resolved_config),
                "--topology-input",
                str(input_topology),
                "--topology-output",
                str(output_topology),
                "--force",
            ),
            workdir=box,
            input_paths=(box / "ions.tpr", input_topology),
            output_paths=(box / "ions.gro", output_topology),
            env=_gromacs_env(config.force_field.name, root),
        )


@dataclass
class PrepareEnergyMinimizationStep(GromacsCommandStep):
    """Prepare the GROMACS run input for energy minimization."""

    @classmethod
    def from_config(
        cls, config: GmxFlowConfig, project_root: Path
    ) -> PrepareEnergyMinimizationStep:
        root = project_root.expanduser().resolve()
        em = root / "work" / "em"
        box = root / "work" / "box"
        topology = root / "work" / "topo" / "topol_ions.top"
        return cls(
            id="em-grompp",
            name="Preparar minimização de energia.",
            command=(
                gmx_executable(config),
                "grompp",
                "-f",
                "em.mdp",
                "-c",
                str(box / "ions.gro"),
                "-p",
                str(topology),
                "-o",
                "em.tpr",
            ),
            workdir=em,
            input_paths=(em / "em.mdp", box / "ions.gro", topology),
            output_paths=(em / "em.tpr", em / "mdout.mdp"),
            env=_gromacs_env(config.force_field.name, root),
        )


@dataclass
class EnergyMinimizationStep(GromacsCommandStep):
    """Run the configured GROMACS energy-minimization job."""

    @classmethod
    def from_config(
        cls, config: GmxFlowConfig, project_root: Path
    ) -> EnergyMinimizationStep:
        root = project_root.expanduser().resolve()
        em = root / "work" / "em"
        return cls(
            id="em",
            name="Executar minimização de energia.",
            command=tuple(_mdrun_command(config, gmx_executable(config), "em")),
            workdir=em,
            input_paths=(em / "em.tpr",),
            output_paths=(
                em / "em.gro",
                em / "em.edr",
                em / "em.log",
                em / "em.trr",
            ),
            env=_gromacs_env(config.force_field.name, root),
        )


@dataclass
class PrepareNvtStep(GromacsCommandStep):
    """Prepare the GROMACS run input for NVT equilibration."""

    @classmethod
    def from_config(cls, config: GmxFlowConfig, project_root: Path) -> PrepareNvtStep:
        root = project_root.expanduser().resolve()
        em = root / "work" / "em"
        nvt = root / "work" / "nvt"
        topology = root / "work" / "topo" / "topol_ions.top"
        return cls(
            id="nvt-grompp",
            name="Preparar equilíbrio NVT.",
            command=(
                gmx_executable(config),
                "grompp",
                "-f",
                "nvt.mdp",
                "-c",
                str(em / "em.gro"),
                "-r",
                str(em / "em.gro"),
                "-p",
                str(topology),
                "-o",
                "nvt.tpr",
            ),
            workdir=nvt,
            input_paths=(nvt / "nvt.mdp", em / "em.gro", topology),
            output_paths=(nvt / "nvt.tpr", nvt / "mdout.mdp"),
            env=_gromacs_env(config.force_field.name, root),
        )


@dataclass
class NvtEquilibrationStep(GromacsCommandStep):
    """Run NVT equilibration and retain its restart checkpoint."""

    @classmethod
    def from_config(
        cls, config: GmxFlowConfig, project_root: Path
    ) -> NvtEquilibrationStep:
        root = project_root.expanduser().resolve()
        nvt = root / "work" / "nvt"
        return cls(
            id="nvt",
            name="Executar equilíbrio NVT.",
            command=tuple(_mdrun_command(config, gmx_executable(config), "nvt")),
            workdir=nvt,
            input_paths=(nvt / "nvt.tpr",),
            output_paths=(
                nvt / "nvt.gro",
                nvt / "nvt.cpt",
                nvt / "nvt.edr",
                nvt / "nvt.log",
                nvt / "nvt.trr",
            ),
            env=_gromacs_env(config.force_field.name, root),
        )


@dataclass
class PrepareNptStep(GromacsCommandStep):
    """Prepare the GROMACS run input for NPT equilibration."""

    @classmethod
    def from_config(cls, config: GmxFlowConfig, project_root: Path) -> PrepareNptStep:
        root = project_root.expanduser().resolve()
        nvt = root / "work" / "nvt"
        npt = root / "work" / "npt"
        topology = root / "work" / "topo" / "topol_ions.top"
        return cls(
            id="npt-grompp",
            name="Preparar equilíbrio NPT.",
            command=(
                gmx_executable(config),
                "grompp",
                "-f",
                "npt.mdp",
                "-c",
                str(nvt / "nvt.gro"),
                "-t",
                str(nvt / "nvt.cpt"),
                "-r",
                str(nvt / "nvt.gro"),
                "-p",
                str(topology),
                "-o",
                "npt.tpr",
            ),
            workdir=npt,
            input_paths=(
                npt / "npt.mdp",
                nvt / "nvt.gro",
                nvt / "nvt.cpt",
                topology,
            ),
            output_paths=(npt / "npt.tpr", npt / "mdout.mdp"),
            env=_gromacs_env(config.force_field.name, root),
        )


@dataclass
class NptEquilibrationStep(GromacsCommandStep):
    """Run NPT equilibration and retain its restart checkpoint."""

    @classmethod
    def from_config(
        cls, config: GmxFlowConfig, project_root: Path
    ) -> NptEquilibrationStep:
        root = project_root.expanduser().resolve()
        npt = root / "work" / "npt"
        return cls(
            id="npt",
            name="Executar equilíbrio NPT.",
            command=tuple(_mdrun_command(config, gmx_executable(config), "npt")),
            workdir=npt,
            input_paths=(npt / "npt.tpr",),
            output_paths=(
                npt / "npt.gro",
                npt / "npt.cpt",
                npt / "npt.edr",
                npt / "npt.log",
                npt / "npt.trr",
            ),
            env=_gromacs_env(config.force_field.name, root),
        )


@dataclass
class PrepareProductionStep(GromacsCommandStep):
    """Prepare the GROMACS run input for production molecular dynamics."""

    @classmethod
    def from_config(
        cls, config: GmxFlowConfig, project_root: Path
    ) -> PrepareProductionStep:
        root = project_root.expanduser().resolve()
        npt = root / "work" / "npt"
        prod = root / "work" / "prod"
        topology = root / "work" / "topo" / "topol_ions.top"
        return cls(
            id="production-grompp",
            name="Preparar produção MD.",
            command=(
                gmx_executable(config),
                "grompp",
                "-f",
                "md.mdp",
                "-c",
                str(npt / "npt.gro"),
                "-t",
                str(npt / "npt.cpt"),
                "-p",
                str(topology),
                "-o",
                "md.tpr",
            ),
            workdir=prod,
            input_paths=(
                prod / "md.mdp",
                npt / "npt.gro",
                npt / "npt.cpt",
                topology,
            ),
            output_paths=(prod / "md.tpr", prod / "mdout.mdp"),
            env=_gromacs_env(config.force_field.name, root),
        )


@dataclass
class ProductionStep(GromacsCommandStep):
    """Run the configured production molecular-dynamics simulation."""

    @classmethod
    def from_config(cls, config: GmxFlowConfig, project_root: Path) -> ProductionStep:
        root = project_root.expanduser().resolve()
        prod = root / "work" / "prod"
        return cls(
            id="production",
            name="Executar produção MD.",
            command=tuple(_mdrun_command(config, gmx_executable(config), "md")),
            workdir=prod,
            input_paths=(prod / "md.tpr",),
            output_paths=(
                prod / "md.xtc",
                prod / "md.gro",
                prod / "md.cpt",
                prod / "md.edr",
                prod / "md.log",
            ),
            env=_gromacs_env(config.force_field.name, root),
        )


@dataclass
class RemovePeriodicJumpsStep(GromacsCommandStep):
    """Unwrap the production trajectory to remove periodic jumps."""

    @classmethod
    def from_config(
        cls, config: GmxFlowConfig, project_root: Path
    ) -> RemovePeriodicJumpsStep:
        root = project_root.expanduser().resolve()
        prod = root / "work" / "prod"
        return cls(
            id="pbc-nojump",
            name="Remover saltos por condições periódicas.",
            command=(
                gmx_executable(config),
                "trjconv",
                "-s",
                "md.tpr",
                "-f",
                "md.xtc",
                "-o",
                "md_nojump.xtc",
                "-pbc",
                "nojump",
            ),
            workdir=prod,
            input_paths=(prod / "md.tpr", prod / "md.xtc"),
            output_paths=(prod / "md_nojump.xtc",),
            stdin="0\n",
            env=_gromacs_env(config.force_field.name, root),
        )


@dataclass
class CenterTrajectoryStep(GromacsCommandStep):
    """Center the trajectory and make molecules whole in the unit cell."""

    @classmethod
    def from_config(
        cls, config: GmxFlowConfig, project_root: Path
    ) -> CenterTrajectoryStep:
        root = project_root.expanduser().resolve()
        prod = root / "work" / "prod"
        return cls(
            id="pbc-center",
            name="Centralizar sistema e manter moléculas compactas.",
            command=(
                gmx_executable(config),
                "trjconv",
                "-s",
                "md.tpr",
                "-f",
                "md_nojump.xtc",
                "-o",
                "md_nopbc.xtc",
                "-pbc",
                "mol",
                "-center",
                "-ur",
                "compact",
            ),
            workdir=prod,
            input_paths=(prod / "md.tpr", prod / "md_nojump.xtc"),
            output_paths=(prod / "md_nopbc.xtc",),
            stdin=(f"{config.analysis.center_group}\n{config.analysis.output_group}\n"),
            env=_gromacs_env(config.force_field.name, root),
        )


@dataclass
class FitTrajectoryStep(GromacsCommandStep):
    """Fit the processed trajectory by configured rotational/translational groups."""

    @classmethod
    def from_config(
        cls, config: GmxFlowConfig, project_root: Path
    ) -> FitTrajectoryStep:
        root = project_root.expanduser().resolve()
        prod = root / "work" / "prod"
        return cls(
            id="fit",
            name="Alinhar trajetória por rotação e translação.",
            command=(
                gmx_executable(config),
                "trjconv",
                "-s",
                "md.tpr",
                "-f",
                "md_nopbc.xtc",
                "-o",
                "md_fit.xtc",
                "-fit",
                "rot+trans",
            ),
            workdir=prod,
            input_paths=(prod / "md.tpr", prod / "md_nopbc.xtc"),
            output_paths=(prod / "md_fit.xtc",),
            stdin=(f"{config.analysis.fit_group}\n{config.analysis.output_group}\n"),
            env=_gromacs_env(config.force_field.name, root),
        )


@dataclass
class AnalyzeTrajectoryStep(GromacsCommandStep):
    """Run the configured structural analyses over the production trajectory."""

    @classmethod
    def from_config(
        cls, config: GmxFlowConfig, project_root: Path, config_path: Path
    ) -> AnalyzeTrajectoryStep:
        root = project_root.expanduser().resolve()
        analysis = root / "work" / "analysis"
        prod = root / "work" / "prod"
        input_paths = [prod / "md.tpr", prod / "md_fit.xtc"]
        if config.input.ligand_kind == "none":
            input_paths.append(root / "work" / "em" / "em.tpr")
            output_paths = [
                analysis / "rmsd_backbone.xvg",
                analysis / "rmsd_reference.xvg",
                analysis / "rmsf_residuos.xvg",
                analysis / "gyrate.xvg",
            ]
        else:
            output_paths = [
                analysis / "lig.ndx",
                analysis / "rmsd_backbone.xvg",
                analysis / "rmsd_ligante.xvg",
                analysis / "rmsf_residuos.xvg",
                analysis / "gyrate.xvg",
                analysis / "mindist.xvg",
                analysis / "numcont.xvg",
                analysis / "hbond.xvg",
                analysis / "hbond.ndx",
            ]
        if config.analysis.catalytic_residues.strip():
            output_paths.extend(
                [
                    analysis / "catalytic_distance.xvg",
                    analysis / "catalytic_occupancy.xvg",
                ]
            )
        return cls(
            id="analysis",
            name="Executar análises principais.",
            command=(
                "gmxflow",
                "analyze",
                "--project",
                str(config_path.expanduser().resolve()),
                "--force",
            ),
            workdir=analysis,
            input_paths=tuple(input_paths),
            output_paths=tuple(output_paths),
            state={
                "input.ligand_kind": config.input.ligand_kind,
                "input.ligand_resname": config.input.ligand_resname,
                "analysis": config.analysis.model_dump(),
            },
        )


@dataclass
class ThermodynamicsStep(GromacsCommandStep):
    """Extract thermodynamic time series from minimization and equilibration."""

    @classmethod
    def from_config(
        cls,
        config: GmxFlowConfig,
        project_root: Path,
        config_path: Path,
    ) -> ThermodynamicsStep:
        root = project_root.expanduser().resolve()
        analysis = root / "work" / "analysis"
        return cls(
            id="thermodynamics",
            name="Extrair propriedades termodinâmicas das etapas MD.",
            command=(
                "gmxflow",
                "thermodynamics",
                "--project",
                str(config_path.expanduser().resolve()),
                "--force",
            ),
            workdir=analysis,
            input_paths=(
                root / "work" / "em" / "em.edr",
                root / "work" / "nvt" / "nvt.edr",
                root / "work" / "npt" / "npt.edr",
            ),
            output_paths=(
                analysis / "em_potential.xvg",
                analysis / "nvt_temperature.xvg",
                analysis / "npt_pressure.xvg",
                analysis / "npt_density.xvg",
            ),
            env=_gromacs_env(config.force_field.name, root),
        )


@dataclass
class InteractionEnergyStep(GromacsCommandStep):
    """Estimate receptor-ligand interaction energy with the configured rerun."""

    @classmethod
    def from_config(
        cls, config: GmxFlowConfig, project_root: Path, config_path: Path
    ) -> InteractionEnergyStep:
        root = project_root.expanduser().resolve()
        analysis = root / "work" / "analysis"
        prod = root / "work" / "prod"
        topology = root / "work" / "topo" / "topol_ions.top"
        return cls(
            id="interaction-energy",
            name="Calcular energia aproximada de interação receptor-ligante por rerun.",
            command=(
                "gmxflow",
                "interaction-energy",
                "--project",
                str(config_path.expanduser().resolve()),
                "--force",
            ),
            workdir=analysis,
            input_paths=(
                analysis / "rerun.mdp",
                analysis / "lig.ndx",
                prod / "md.gro",
                prod / "md_fit.xtc",
                topology,
            ),
            output_paths=(
                analysis / "interaction.tpr",
                analysis / "interaction.edr",
                analysis / "interaction.log",
                analysis / "interaction_energy.xvg",
            ),
            env=_gromacs_env(config.force_field.name, root),
            state={
                "analysis.interaction_energy": config.analysis.interaction_energy,
                "input.ligand_resname": config.input.ligand_resname,
                "force_field.name": config.force_field.name,
            },
        )


@dataclass
class SasaStep(GromacsCommandStep):
    """Calculate solvent-accessible surface areas and approximate BSA."""

    @classmethod
    def from_config(
        cls, config: GmxFlowConfig, project_root: Path, config_path: Path
    ) -> SasaStep:
        root = project_root.expanduser().resolve()
        analysis = root / "work" / "analysis"
        prod = root / "work" / "prod"
        return cls(
            id="sasa",
            name="Calcular SASA e BSA aproximado receptor-ligante.",
            command=(
                "gmxflow",
                "sasa",
                "--project",
                str(config_path.expanduser().resolve()),
                "--force",
            ),
            workdir=analysis,
            input_paths=(
                analysis / "lig.ndx",
                prod / "md.tpr",
                prod / "md_fit.xtc",
            ),
            output_paths=(
                analysis / "sasa_receptor.xvg",
                analysis / "sasa_ligante.xvg",
                analysis / "sasa_complexo.xvg",
                analysis / "bsa.xvg",
            ),
            env=_gromacs_env(config.force_field.name, root),
            state={
                "analysis.sasa": config.analysis.sasa,
                "input.ligand_resname": config.input.ligand_resname,
            },
        )


@dataclass
class PlotAnalysisStep(GromacsCommandStep):
    """Generate configured figures from analysis and thermodynamics data."""

    @classmethod
    def from_config(
        cls, config: GmxFlowConfig, project_root: Path, config_path: Path
    ) -> PlotAnalysisStep:
        root = project_root.expanduser().resolve()
        analysis = root / "work" / "analysis"
        if config.input.ligand_kind == "none":
            input_paths = [
                analysis / "rmsd_backbone.xvg",
                analysis / "rmsd_reference.xvg",
                analysis / "rmsf_residuos.xvg",
                analysis / "gyrate.xvg",
            ]
            output_paths = [
                analysis / "rmsd_bb.png",
                analysis / "rmsd_reference.png",
                analysis / "rmsf.png",
                analysis / "rg.png",
            ]
        else:
            input_paths = [
                analysis / "rmsd_backbone.xvg",
                analysis / "rmsd_ligante.xvg",
                analysis / "rmsf_residuos.xvg",
                analysis / "gyrate.xvg",
                analysis / "numcont.xvg",
                analysis / "hbond.xvg",
            ]
            output_paths = [
                analysis / "painel_completo.png",
                analysis / "rmsd_bb.png",
                analysis / "rmsd_lig.png",
                analysis / "rmsf.png",
                analysis / "rg.png",
                analysis / "ncont.png",
                analysis / "hbond.png",
            ]
        input_paths.extend(
            [
                analysis / "em_potential.xvg",
                analysis / "nvt_temperature.xvg",
                analysis / "npt_pressure.xvg",
                analysis / "npt_density.xvg",
            ]
        )
        output_paths.extend(
            [
                analysis / "em_potential.png",
                analysis / "nvt_temperature.png",
                analysis / "npt_pressure.png",
                analysis / "npt_density.png",
            ]
        )
        if config.analysis.sasa:
            input_paths.extend(
                [
                    analysis / "sasa_complexo.xvg",
                    analysis / "sasa_ligante.xvg",
                    analysis / "bsa.xvg",
                ]
            )
            output_paths.extend(
                [
                    analysis / "sasa_complexo.png",
                    analysis / "sasa_ligante.png",
                    analysis / "bsa.png",
                ]
            )
        if config.analysis.catalytic_residues.strip():
            input_paths.extend(
                [
                    analysis / "catalytic_distance.xvg",
                    analysis / "catalytic_occupancy.xvg",
                ]
            )
            output_paths.extend(
                [
                    analysis / "catalytic_distance.png",
                    analysis / "catalytic_occupancy.png",
                ]
            )
        return cls(
            id="plots",
            name="Gerar figuras das análises.",
            command=(
                "gmxflow",
                "plot-analysis",
                "--project",
                str(config_path.expanduser().resolve()),
                "--force",
            ),
            workdir=analysis,
            input_paths=tuple(input_paths),
            output_paths=tuple(output_paths),
            requires_gromacs=False,
            state={
                "plots": config.plots.model_dump(),
                "analysis.sasa": config.analysis.sasa,
                "analysis.catalytic_residues": config.analysis.catalytic_residues,
                "analysis.catalytic_distance_cutoff_nm": (
                    config.analysis.catalytic_distance_cutoff_nm
                ),
            },
        )


@dataclass
class ReportStep(GromacsCommandStep):
    """Build the distributable report and its associated data/figure folders."""

    @classmethod
    def from_config(
        cls, config: GmxFlowConfig, project_root: Path, config_path: Path
    ) -> ReportStep:
        root = project_root.expanduser().resolve()
        analysis = root / "work" / "analysis"
        outputs_dir = root / "outputs"
        if config.input.ligand_kind == "none":
            input_paths = [
                analysis / "rmsd_backbone.xvg",
                analysis / "rmsd_reference.xvg",
                analysis / "rmsf_residuos.xvg",
                analysis / "gyrate.xvg",
            ]
        else:
            input_paths = [
                analysis / "rmsd_backbone.xvg",
                analysis / "rmsd_ligante.xvg",
                analysis / "rmsf_residuos.xvg",
                analysis / "gyrate.xvg",
                analysis / "mindist.xvg",
                analysis / "numcont.xvg",
                analysis / "hbond.xvg",
            ]
        if config.analysis.interaction_energy:
            input_paths.append(analysis / "interaction_energy.xvg")
        if config.analysis.sasa:
            input_paths.extend(
                [
                    analysis / "sasa_receptor.xvg",
                    analysis / "sasa_ligante.xvg",
                    analysis / "sasa_complexo.xvg",
                    analysis / "bsa.xvg",
                ]
            )
        if config.analysis.catalytic_residues.strip():
            input_paths.extend(
                [
                    analysis / "catalytic_distance.xvg",
                    analysis / "catalytic_occupancy.xvg",
                ]
            )
        input_paths.extend(
            [
                analysis / "em_potential.xvg",
                analysis / "nvt_temperature.xvg",
                analysis / "npt_pressure.xvg",
                analysis / "npt_density.xvg",
            ]
        )
        input_paths.extend(
            PlotAnalysisStep.from_config(config, root, config_path).output_paths
        )
        return cls(
            id="report",
            name="Gerar relatório consolidado das análises.",
            command=(
                "gmxflow",
                "report",
                "--project",
                str(config_path.expanduser().resolve()),
                "--force",
            ),
            workdir=outputs_dir,
            input_paths=tuple(input_paths),
            output_paths=(
                outputs_dir / "figures",
                outputs_dir / "data",
                outputs_dir / "summary.json",
                outputs_dir / "summary.txt",
                outputs_dir / "report.html",
            ),
            requires_gromacs=False,
            state={
                "project": config.project.model_dump(),
                "input.ligand_kind": config.input.ligand_kind,
                "input.ligand_resname": config.input.ligand_resname,
                "simulation": config.simulation.model_dump(),
                "analysis": config.analysis.model_dump(),
                "plots": config.plots.model_dump(),
            },
        )


@dataclass(frozen=True)
class _LazyStep:
    step_class: type[object]
    args: tuple[object, ...] = ()
    kwargs: Mapping[str, object] = field(default_factory=dict)
    factory: Callable[[], object] | None = None
    id: str = "custom"
    name: str = "Custom step"


@dataclass(frozen=True)
class WorkflowDeclaration:
    """Lazy linear workflow; steps materialize only at validate()."""

    config: GmxFlowConfig
    project_root: Path
    config_path: Path
    declarations: tuple[_LazyStep, ...] = ()
    external_inputs: tuple[Artifact, ...] = ()

    def append(self, declaration: _LazyStep) -> WorkflowDeclaration:
        return WorkflowDeclaration(
            self.config,
            self.project_root,
            self.config_path,
            self.declarations + (declaration,),
            self.external_inputs,
        )

    def select_steps(
        self, *, from_step: str | None = None, until: str | None = None
    ) -> WorkflowDeclaration:
        """Select a contiguous range from this explicit declaration."""
        step_ids = [declaration.id for declaration in self.declarations]
        try:
            start = step_ids.index(from_step) if from_step is not None else 0
            end = step_ids.index(until) + 1 if until is not None else len(step_ids)
        except ValueError as error:
            missing = (
                from_step
                if from_step is not None and from_step not in step_ids
                else until
            )
            raise ValueError(
                f"Etapa desconhecida: {missing}. Etapas válidas: " + ", ".join(step_ids)
            ) from error
        if start >= end:
            raise ValueError(
                "--from-step deve apontar para uma etapa anterior ou igual a --until"
            )
        return WorkflowDeclaration(
            self.config,
            self.project_root,
            self.config_path,
            self.declarations[start:end],
            self.external_inputs,
        )

    def info(self) -> dict[str, object]:
        """Summarize declared steps without materializing them."""
        return {"steps": [{"id": d.id, "name": d.name} for d in self.declarations]}

    def commands(self) -> tuple[dict[str, str], ...]:
        """Build and inspect the commands contributed by declared Steps."""
        command_plan: list[dict[str, str]] = []
        for step in self.validate():
            step_commands: Callable[[], list[Command]] | None = getattr(
                step, "commands", None
            )
            if not callable(step_commands):
                continue
            for command in step_commands():
                if not isinstance(command, Command):
                    raise TypeError(
                        f"Step {step.id!r}.commands() deve retornar objetos Command"
                    )
                command_plan.append({"step": step.id, "command": command.info()})
        return tuple(command_plan)

    def validate(self) -> tuple[Step, ...]:
        """Materialize Steps and validate their artifact dependencies; may resolve paths."""
        if not self.declarations:
            raise ValueError("Pipeline vazia: adicione ao menos um Step")
        steps: list[Step] = []
        for declaration in self.declarations:
            if declaration.factory is not None:
                step = declaration.factory()
            else:
                step = declaration.step_class(
                    *deepcopy(declaration.args), **deepcopy(dict(declaration.kwargs))
                )
            step = cast(Step, step)
            _validate_step(step)
            steps.append(step)
        WorkflowPlan.from_steps(steps, self._project_inputs(steps))
        return tuple(steps)

    def _project_inputs(self, steps: SequenceABC[Step]) -> tuple[Artifact, ...]:
        used = {artifact.key for step in steps for artifact in step.inputs}
        produced = {artifact.key for step in steps for artifact in step.outputs}
        external: dict[str, Artifact] = {}
        for artifact in _configured_external_inputs(self.config, self.project_root):
            if artifact.key in used and artifact.key not in produced:
                external.setdefault(artifact.key, artifact)
        for step in steps:
            if not isinstance(step, GromacsCommandStep):
                continue
            for artifact, path in zip(step.inputs, step.input_paths, strict=True):
                if artifact.key not in produced:
                    external.setdefault(artifact.key, _path_artifact(path))
        for artifact in self.external_inputs:
            if artifact.key in used and artifact.key not in produced:
                external.setdefault(artifact.key, artifact)
        return tuple(external.values())

    def run(
        self,
        *,
        artifact_paths: Mapping[str, Path] | None = None,
        state_path: Path | None = None,
        dry_run: bool = False,
        command_executor: CommandExecutor | None = None,
        on_step_start: Callable[[Step], None] | None = None,
        on_step_done: Callable[[WorkflowStepResult], None] | None = None,
    ) -> WorkflowExecutionReport:
        """Execute this declared workflow through the shared executor."""
        from gmxflow.executor import run_workflow, run_workspace_setup

        steps = self.validate()
        project_inputs = self._project_inputs(steps)
        plan = WorkflowPlan.from_steps(steps, project_inputs)
        paths: dict[str, Path] = {}
        custom_external_keys = {item.key for item in self.external_inputs}
        for artifact in project_inputs:
            if artifact.key not in custom_external_keys:
                paths[artifact.key] = Path(artifact.key)
        for step in steps:
            if isinstance(step, GromacsCommandStep):
                for artifact, path in zip(
                    (*step.inputs, *step.outputs),
                    (*step.input_paths, *step.output_paths),
                    strict=True,
                ):
                    previous = paths.get(artifact.key)
                    if previous is not None and previous != path:
                        raise ValueError(
                            f"Artefato {artifact.key!r} aponta para caminhos distintos"
                        )
                    paths[artifact.key] = path
            for artifact in (*step.inputs, *step.outputs):
                artifact_path = artifact.path
                if artifact_path is None and Path(artifact.key).is_absolute():
                    artifact_path = Path(artifact.key)
                if artifact_path is None:
                    continue
                previous = paths.get(artifact.key)
                if previous is not None and _resolve_project_path(
                    previous, self.project_root
                ) != _resolve_project_path(artifact_path, self.project_root):
                    raise ValueError(
                        f"Artefato {artifact.key!r} aponta para caminhos distintos"
                    )
                paths[artifact.key] = artifact_path
        for key, path in (artifact_paths or {}).items():
            previous = paths.get(key)
            if previous is not None and _resolve_project_path(
                previous, self.project_root
            ) != _resolve_project_path(path, self.project_root):
                raise ValueError(
                    f"O caminho do artefato interno {key!r} não pode ser substituído."
                )
            paths[key] = path

        preflight = run_workflow(
            plan,
            project_root=self.project_root,
            artifact_paths=paths,
            state_path=state_path,
            dry_run=True,
        )
        if dry_run:
            return preflight
        if any(
            isinstance(step, GromacsCommandStep) and step.requires_gromacs
            for step in steps
        ):
            self._validate_gromacs_requirements()
        if any(isinstance(step, GromacsCommandStep) for step in steps):
            run_workspace_setup(self.config, self.project_root)
        for artifact_key in plan.project_inputs:
            input_path = preflight.artifact_paths[artifact_key]
            if not input_path.exists() or not os.access(input_path, os.R_OK):
                raise FileNotFoundError(
                    f"Arquivo de entrada não encontrado: {input_path}"
                )
        return run_workflow(
            plan,
            project_root=self.project_root,
            artifact_paths=preflight.artifact_paths,
            state_path=state_path,
            dry_run=dry_run,
            command_executor=command_executor,
            on_step_start=on_step_start,
            on_step_done=on_step_done,
        )

    def _validate_gromacs_requirements(self) -> None:
        gromacs_command = (
            self.config.mdrun.engine
            if self.config.mdrun.engine in {"gmx", "gmx_mpi"}
            else "gmx"
        )
        if shutil.which(gromacs_command) is None:
            raise FileNotFoundError(
                f"Executável GROMACS '{gromacs_command}' não encontrado no PATH. "
                "Ative o ambiente Conda/Micromamba que contém o GROMACS."
            )
        force_field = resolve_forcefield(
            self.config.force_field.name,
            project_root=self.project_root,
        )
        if force_field is None:
            raise FileNotFoundError(
                f"Force field '{self.config.force_field.name}' não encontrado. "
                "Verifique a instalação do GROMACS ou use "
                "'gmxflow forcefield locate'."
            )
        if self.config.input.remove_resnames:
            from gmxflow.preparation.structure import require_mdanalysis

            require_mdanalysis()


def _configured_external_inputs(
    config: GmxFlowConfig, root: Path
) -> tuple[Artifact, ...]:
    paths = [_resolve_from_config(config.input.receptor_pdb, root)]
    if config.input.ligand_kind != "none":
        paths.append(_resolve_from_config(config.input.ligand_pdb, root))
    if config.input.ligand_kind == "small_molecule":
        if config.input.ligand_topology_source == "external":
            paths.append(_resolve_from_config(config.input.ligand_itp, root))
            if config.input.ligand_prm.strip():
                paths.append(_resolve_from_config(config.input.ligand_prm, root))
        else:
            paths.extend(
                (
                    _resolve_from_config(config.input.ligand_mol2, root),
                    _resolve_from_config(config.input.ligand_str, root),
                )
            )
    return tuple(_path_artifact(path) for path in paths)


def _adapt_prepare(c: GmxFlowConfig, r: Path, p: Path) -> Step:
    return PrepareComplexStep.from_config(c, r, p)


def _adapt_ligand_topology(c: GmxFlowConfig, r: Path, p: Path) -> Step:
    return LigandTopologyStep.from_config(c, r, p)


def _adapt_assemble_complex(c: GmxFlowConfig, r: Path, p: Path) -> Step:
    return AssembleComplexStep.from_config(c, r, p)


def _adapt_solvate(c: GmxFlowConfig, r: Path, p: Path) -> Step:
    return SolvateSystemStep.from_config(c, r, p)


def _adapt_add_ions(c: GmxFlowConfig, r: Path, p: Path) -> Step:
    return AddIonsStep.from_config(c, r, p)


def _adapt_analyze(c: GmxFlowConfig, r: Path, p: Path) -> Step:
    return AnalyzeTrajectoryStep.from_config(c, r, p)


def _adapt_thermodynamics(c: GmxFlowConfig, r: Path, p: Path) -> Step:
    return ThermodynamicsStep.from_config(c, r, p)


def _adapt_interaction_energy(c: GmxFlowConfig, r: Path, p: Path) -> Step:
    return InteractionEnergyStep.from_config(c, r, p)


def _adapt_sasa(c: GmxFlowConfig, r: Path, p: Path) -> Step:
    return SasaStep.from_config(c, r, p)


def _adapt_plots(c: GmxFlowConfig, r: Path, p: Path) -> Step:
    return PlotAnalysisStep.from_config(c, r, p)


def _adapt_report(c: GmxFlowConfig, r: Path, p: Path) -> Step:
    return ReportStep.from_config(c, r, p)


def _adapt_protein_topology(c: GmxFlowConfig, r: Path, p: Path) -> Step:
    return ProteinTopologyStep.from_config(c, r)


def _adapt_topology(c: GmxFlowConfig, r: Path, p: Path) -> Step:
    return BuildTopologyStep.from_config(c, r)


def _adapt_box(c: GmxFlowConfig, r: Path, p: Path) -> Step:
    return CreateBoxStep.from_config(c, r)


def _adapt_prepare_ions(c: GmxFlowConfig, r: Path, p: Path) -> Step:
    return PrepareIonsStep.from_config(c, r)


def _adapt_prepare_em(c: GmxFlowConfig, r: Path, p: Path) -> Step:
    return PrepareEnergyMinimizationStep.from_config(c, r)


def _adapt_em(c: GmxFlowConfig, r: Path, p: Path) -> Step:
    return EnergyMinimizationStep.from_config(c, r)


def _adapt_prepare_nvt(c: GmxFlowConfig, r: Path, p: Path) -> Step:
    return PrepareNvtStep.from_config(c, r)


def _adapt_nvt(c: GmxFlowConfig, r: Path, p: Path) -> Step:
    return NvtEquilibrationStep.from_config(c, r)


def _adapt_prepare_npt(c: GmxFlowConfig, r: Path, p: Path) -> Step:
    return PrepareNptStep.from_config(c, r)


def _adapt_npt(c: GmxFlowConfig, r: Path, p: Path) -> Step:
    return NptEquilibrationStep.from_config(c, r)


def _adapt_prepare_production(c: GmxFlowConfig, r: Path, p: Path) -> Step:
    return PrepareProductionStep.from_config(c, r)


def _adapt_production(c: GmxFlowConfig, r: Path, p: Path) -> Step:
    return ProductionStep.from_config(c, r)


def _adapt_remove_jumps(c: GmxFlowConfig, r: Path, p: Path) -> Step:
    return RemovePeriodicJumpsStep.from_config(c, r)


def _adapt_center(c: GmxFlowConfig, r: Path, p: Path) -> Step:
    return CenterTrajectoryStep.from_config(c, r)


def _adapt_fit(c: GmxFlowConfig, r: Path, p: Path) -> Step:
    return FitTrajectoryStep.from_config(c, r)


_StepFactory = Callable[[GmxFlowConfig, Path, Path], Step]
_STEP_FACTORIES: Mapping[str, _StepFactory] = MappingProxyType(
    {
        "prepare": _adapt_prepare,
        "topology": _adapt_topology,
        "ligand_topology": _adapt_ligand_topology,
        "protein_topology": _adapt_protein_topology,
        "assemble_complex": _adapt_assemble_complex,
        "box": _adapt_box,
        "solvate": _adapt_solvate,
        "prepare_ions": _adapt_prepare_ions,
        "add_ions": _adapt_add_ions,
        "prepare_energy_minimization": _adapt_prepare_em,
        "energy_minimization": _adapt_em,
        "prepare_nvt": _adapt_prepare_nvt,
        "nvt_equilibration": _adapt_nvt,
        "prepare_npt": _adapt_prepare_npt,
        "npt_equilibration": _adapt_npt,
        "prepare_production": _adapt_prepare_production,
        "production": _adapt_production,
        "remove_periodic_jumps": _adapt_remove_jumps,
        "center_trajectory": _adapt_center,
        "fit_trajectory": _adapt_fit,
        "analyze": _adapt_analyze,
        "thermodynamics": _adapt_thermodynamics,
        "interaction_energy": _adapt_interaction_energy,
        "sasa": _adapt_sasa,
        "plots": _adapt_plots,
        "report": _adapt_report,
    }
)
_STEP_IDS: Mapping[str, str] = MappingProxyType(
    {
        "prepare": "prepare",
        "topology": "topology",
        "ligand_topology": "ligand-topology",
        "protein_topology": "protein-topology",
        "assemble_complex": "assemble-complex",
        "box": "box",
        "solvate": "solvate",
        "prepare_ions": "ions-grompp",
        "add_ions": "ions",
        "prepare_energy_minimization": "em-grompp",
        "energy_minimization": "em",
        "prepare_nvt": "nvt-grompp",
        "nvt_equilibration": "nvt",
        "prepare_npt": "npt-grompp",
        "npt_equilibration": "npt",
        "prepare_production": "production-grompp",
        "production": "production",
        "remove_periodic_jumps": "pbc-nojump",
        "center_trajectory": "pbc-center",
        "fit_trajectory": "fit",
        "analyze": "analysis",
        "thermodynamics": "thermodynamics",
        "interaction_energy": "interaction-energy",
        "sasa": "sasa",
        "plots": "plots",
        "report": "report",
    }
)


@dataclass(frozen=True, init=False)
class PipelineBuilder:
    """Immutable explicit builder for supported concrete Steps."""

    _workflow: WorkflowDeclaration

    def __init__(
        self, config: GmxFlowConfig, project_root: Path, config_path: Path
    ) -> None:
        object.__setattr__(
            self,
            "_workflow",
            WorkflowDeclaration(
                config.model_copy(deep=True), project_root, config_path
            ),
        )

    def _add(self, method: str) -> PipelineBuilder:
        step_id = _STEP_IDS[method]
        factory = _STEP_FACTORIES[method]

        def create() -> Step:
            return factory(
                self._workflow.config,
                self._workflow.project_root,
                self._workflow.config_path,
            )

        return self._with(
            self._workflow.append(
                _LazyStep(object, factory=create, id=step_id, name=step_id)
            )
        )

    def _with(self, workflow: WorkflowDeclaration) -> PipelineBuilder:
        builder = object.__new__(PipelineBuilder)
        object.__setattr__(builder, "_workflow", workflow)
        return builder

    def select_steps(
        self, *, from_step: str | None = None, until: str | None = None
    ) -> PipelineBuilder:
        return self._with(self._workflow.select_steps(from_step=from_step, until=until))

    def info(self) -> dict[str, object]:
        return self._workflow.info()

    def validate(self) -> tuple[Step, ...]:
        return self._workflow.validate()

    def commands(self) -> tuple[dict[str, str], ...]:
        return self._workflow.commands()

    def run(
        self,
        *,
        artifact_paths: Mapping[str, Path] | None = None,
        state_path: Path | None = None,
        dry_run: bool = False,
        command_executor: CommandExecutor | None = None,
        on_step_start: Callable[[Step], None] | None = None,
        on_step_done: Callable[[WorkflowStepResult], None] | None = None,
    ) -> WorkflowExecutionReport:
        return self._workflow.run(
            artifact_paths=artifact_paths,
            state_path=state_path,
            dry_run=dry_run,
            command_executor=command_executor,
            on_step_start=on_step_start,
            on_step_done=on_step_done,
        )

    def then(
        self, custom_step_class: type[object], *args: object, **kwargs: object
    ) -> PipelineBuilder:
        if not isinstance(custom_step_class, type):
            raise TypeError("then() espera uma classe de Step")
        try:
            from inspect import signature

            signature(custom_step_class).bind(*args, **kwargs)
        except TypeError:
            raise
        class_id = getattr(custom_step_class, "id", custom_step_class.__name__)
        class_name = getattr(custom_step_class, "name", custom_step_class.__name__)
        return self._with(
            self._workflow.append(
                _LazyStep(
                    custom_step_class,
                    deepcopy(args),
                    MappingProxyType(deepcopy(kwargs)),
                    id=str(class_id),
                    name=str(class_name),
                )
            )
        )

    def external_input(self, artifact: Artifact) -> PipelineBuilder:
        """Declare an artifact supplied from outside the workflow."""
        if not isinstance(artifact, Artifact):
            raise TypeError("external_input() espera um Artifact")
        workflow = self._workflow
        return self._with(
            WorkflowDeclaration(
                workflow.config,
                workflow.project_root,
                workflow.config_path,
                workflow.declarations,
                workflow.external_inputs + (artifact,),
            )
        )

    def prepare(self) -> PipelineBuilder:
        return self._add("prepare")

    def topology(self) -> PipelineBuilder:
        return self._add("topology")

    def ligand_topology(self) -> PipelineBuilder:
        return self._add("ligand_topology")

    def protein_topology(self) -> PipelineBuilder:
        return self._add("protein_topology")

    def assemble_complex(self) -> PipelineBuilder:
        return self._add("assemble_complex")

    def box(self) -> PipelineBuilder:
        return self._add("box")

    def solvate(self) -> PipelineBuilder:
        return self._add("solvate")

    def prepare_ions(self) -> PipelineBuilder:
        return self._add("prepare_ions")

    def add_ions(self) -> PipelineBuilder:
        return self._add("add_ions")

    def prepare_energy_minimization(self) -> PipelineBuilder:
        return self._add("prepare_energy_minimization")

    def energy_minimization(self) -> PipelineBuilder:
        return self._add("energy_minimization")

    def prepare_nvt(self) -> PipelineBuilder:
        return self._add("prepare_nvt")

    def nvt_equilibration(self) -> PipelineBuilder:
        return self._add("nvt_equilibration")

    def prepare_npt(self) -> PipelineBuilder:
        return self._add("prepare_npt")

    def npt_equilibration(self) -> PipelineBuilder:
        return self._add("npt_equilibration")

    def prepare_production(self) -> PipelineBuilder:
        return self._add("prepare_production")

    def production(self) -> PipelineBuilder:
        return self._add("production")

    def remove_periodic_jumps(self) -> PipelineBuilder:
        return self._add("remove_periodic_jumps")

    def center_trajectory(self) -> PipelineBuilder:
        return self._add("center_trajectory")

    def fit_trajectory(self) -> PipelineBuilder:
        return self._add("fit_trajectory")

    def analyze(self) -> PipelineBuilder:
        return self._add("analyze")

    def thermodynamics(self) -> PipelineBuilder:
        return self._add("thermodynamics")

    def interaction_energy(self) -> PipelineBuilder:
        return self._add("interaction_energy")

    def sasa(self) -> PipelineBuilder:
        return self._add("sasa")

    def plots(self) -> PipelineBuilder:
        return self._add("plots")

    def report(self) -> PipelineBuilder:
        return self._add("report")


@dataclass(frozen=True)
class WorkflowPlan:
    """Validated, ordered Steps and their artifact contracts."""

    steps: Mapping[str, Step]
    producers: Mapping[str, str | None]
    artifacts: Mapping[str, Artifact]
    project_inputs: frozenset[str]
    order: tuple[str, ...]

    @classmethod
    def from_steps(
        cls,
        steps: SequenceABC[Step] | Step,
        project_inputs: SequenceABC[Artifact] = (),
    ) -> WorkflowPlan:
        ordered_steps = tuple(steps) if isinstance(steps, SequenceABC) else (steps,)
        if not ordered_steps:
            raise ValueError("Pipeline vazia: adicione ao menos um Step")

        by_id: dict[str, Step] = {}
        position: dict[str, int] = {}
        for index, step in enumerate(ordered_steps):
            _validate_step(step)
            if step.id in by_id:
                raise ValueError(f"ID de etapa duplicado no workflow: {step.id!r}")
            by_id[step.id] = step
            position[step.id] = index

        external_inputs: dict[str, Artifact] = {}
        for artifact in project_inputs:
            if artifact.key in external_inputs:
                raise ValueError(f"Entrada de projeto duplicada: {artifact.key!r}")
            external_inputs[artifact.key] = artifact

        producers: dict[str, str | None] = {key: None for key in external_inputs}
        artifacts = dict(external_inputs)
        for step in ordered_steps:
            for artifact in step.outputs:
                if artifact.key in producers:
                    raise ValueError(
                        f"Artefato {artifact.key!r} tem mais de uma origem "
                        "ou também foi declarado como entrada do projeto"
                    )
                producers[artifact.key] = step.id
                artifacts[artifact.key] = artifact

        for step in ordered_steps:
            for artifact in step.inputs:
                producer_id = producers.get(artifact.key, "missing")
                if producer_id == "missing":
                    raise ValueError(
                        f"Etapa {step.id!r} requer artefato sem origem: {artifact.key!r}"
                    )
                producer_artifact = (
                    external_inputs[artifact.key]
                    if producer_id is None
                    else next(
                        output
                        for output in by_id[producer_id].outputs
                        if output.key == artifact.key
                    )
                )
                if producer_artifact.kind != artifact.kind:
                    raise ValueError(
                        f"Tipo incompatível para artefato {artifact.key!r}: "
                        f"esperado {artifact.kind!r}, produzido como "
                        f"{producer_artifact.kind!r}"
                    )
                if (
                    producer_id is not None
                    and position[producer_id] >= position[step.id]
                ):
                    raise ValueError(
                        f"Etapa {step.id!r} requer artefato {artifact.key!r} "
                        "produzido em uma etapa posterior"
                    )

        return cls(
            steps=MappingProxyType(by_id),
            producers=MappingProxyType(producers),
            artifacts=MappingProxyType(artifacts),
            project_inputs=frozenset(external_inputs),
            order=tuple(step.id for step in ordered_steps),
        )


def _validate_step(step: Step) -> None:
    if not isinstance(step.id, str) or not step.id.strip():
        raise ValueError("Step.id deve ser uma string não vazia")
    if not isinstance(step.name, str) or not step.name.strip():
        raise ValueError(f"Step {step.id!r} precisa de um name não vazio")
    if not isinstance(step.version, str) or not step.version.strip():
        raise ValueError(f"Step {step.id!r}: version deve ser uma string não vazia")
    if not isinstance(step.state, Mapping):
        raise ValueError(f"Step {step.id!r}: state deve ser um mapeamento")
    if not callable(getattr(step, "run", None)):
        raise ValueError(f"Step {step.id!r}: run(context) deve ser implementado")
    for field_name in ("inputs", "outputs"):
        artifacts = getattr(step, field_name)
        if not isinstance(artifacts, tuple) or any(
            not isinstance(artifact, Artifact) for artifact in artifacts
        ):
            raise ValueError(
                f"Step {step.id!r}: {field_name} deve ser uma tupla de Artifact"
            )
        keys = [artifact.key for artifact in artifacts]
        if len(keys) != len(set(keys)):
            raise ValueError(f"Step {step.id!r}: chaves duplicadas em {field_name}")


def _resolve_from_config(value: str, config_dir: Path) -> Path:
    path = Path(value).expanduser()
    if path.is_absolute():
        return path
    return config_dir / path


def _resolve_project_path(path: Path, project_root: Path) -> Path:
    resolved = path.expanduser()
    if not resolved.is_absolute():
        resolved = project_root / resolved
    return resolved.resolve()


def _gromacs_env(force_field_name: str, project_root: Path) -> dict[str, str]:
    location = resolve_forcefield(force_field_name, project_root)
    if location is None or location.gmxlib is None:
        return {}
    return {"GMXLIB": str(location.gmxlib)}


def _terminal_selection_stdin(config: GmxFlowConfig, chains: int) -> str:
    if config.pdb2gmx.terminal_selections:
        return "\n".join(config.pdb2gmx.terminal_selections) + "\n"
    if config.force_field.name.lower().startswith("charmm"):
        selections = ["1", "0"] * chains
    else:
        selections = ["0", "0"] * chains
    return "\n".join(selections) + "\n"


def _mdrun_command(config: GmxFlowConfig, gmx: str, deffnm: str) -> list[str]:
    command = [gmx, "mdrun", "-v", "-deffnm", deffnm]
    if gmx != "gmx_mpi":
        command.extend(["-ntmpi", "1"])
    command.extend(["-ntomp", str(config.mdrun.ntomp)])
    if config.mdrun.gpu == "force":
        # command.extend(["-nb", "gpu", "-pme", "gpu", "-bonded", "gpu", "-gpu_id", config.mdrun.gpu_id])
        command.extend(["-nb", "gpu", "-gpu_id", config.mdrun.gpu_id])
    elif config.mdrun.gpu == "off":
        command.extend(["-nb", "cpu"])
    if config.mdrun.pin != "auto":
        command.extend(["-pin", config.mdrun.pin])
    return command
