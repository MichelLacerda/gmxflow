from __future__ import annotations

import os
import shutil
import subprocess
from dataclasses import dataclass
from pathlib import Path
from typing import Annotated

import typer
from rich.console import Console
from rich.table import Table

from gmxflow.analysis import (
    run_analysis,
    run_interaction_energy,
    run_sasa_analysis,
    run_thermodynamic_analysis,
)
from gmxflow.config import GmxFlowConfig, load_config
from gmxflow.executor import (
    WorkflowExecutionReport,
    WorkflowStepResult,
    WorkflowStepStatus,
)
from gmxflow.forcefields import (
    FORCEFIELD_ENV,
    install_forcefield,
    list_user_forcefields,
    resolve_forcefield,
    user_forcefield_root,
    validate_forcefield_directory,
)
from gmxflow.ligand import prepare_ligand as prepare_ligand_files
from gmxflow.pipeline import (
    GromacsCommandStep,
    PipelineBuilder,
    REAL_EXECUTION_STEPS,
    Step,
)
from gmxflow.preparation import prepare_complex as prepare_complex_files
from gmxflow.project import Project, available_templates, create_project
from gmxflow.report import generate_report
from gmxflow.runner import gmx_executable
from gmxflow.small_molecule import assemble_small_molecule_complex
from gmxflow.topology import reset_molecules_section
from gmxflow.workspace import clean_workspace, ensure_workspace, render_templates

app = typer.Typer(
    help="CLI para preparar, executar e analisar pipelines de dinâmica molecular com GROMACS."
)
forcefield_app = typer.Typer(help="Gerencia force fields externos do GROMACS.")
app.add_typer(
    forcefield_app,
    name="forcefield",
    rich_help_panel="Projeto e execução",
)
console = Console()


def _load_config(config_path: Path) -> GmxFlowConfig:
    """Load a project file and present file/validation errors as CLI input errors."""
    path = config_path.expanduser().resolve()
    try:
        return load_config(path)
    except (OSError, ValueError) as error:
        raise typer.BadParameter(f"Não foi possível carregar {path}: {error}") from error


def _open_project(config_path: Path) -> Project:
    """Open a project while keeping configuration errors consistent across commands."""
    path = config_path.expanduser().resolve()
    try:
        return Project.open(path)
    except (OSError, ValueError) as error:
        raise typer.BadParameter(f"Não foi possível carregar {path}: {error}") from error


def _load_pipeline(project: Project) -> PipelineBuilder:
    """Load a user-authored pipeline and report its import/build errors cleanly."""
    try:
        return project.load_pipeline()
    except Exception as error:
        raise typer.BadParameter(
            f"Não foi possível carregar a pipeline "
            f"{project.config.pipeline.file}: {error}"
        ) from error


@dataclass(frozen=True)
class ResidueInfo:
    chain: str
    number: int
    name: str
    atom_count: int


@forcefield_app.command("path")
def forcefield_path() -> None:
    """Mostra o diretório central de force fields deste usuário."""
    try:
        root = user_forcefield_root()
    except (OSError, RuntimeError) as error:
        raise typer.BadParameter(
            f"Não foi possível resolver o diretório central de force fields: {error}"
        ) from error
    console.print(root)
    if FORCEFIELD_ENV in os.environ:
        console.print(f"Diretório definido por {FORCEFIELD_ENV}.")


@forcefield_app.command("list")
def forcefield_list() -> None:
    """Lista force fields instalados no diretório central do usuário."""
    try:
        root = user_forcefield_root()
        locations = list_user_forcefields()
    except (OSError, RuntimeError) as error:
        raise typer.BadParameter(
            f"Não foi possível listar force fields no diretório do usuário: {error}"
        ) from error
    if not locations:
        console.print(f"Nenhum force field instalado em {root}")
        return
    table = Table(title=f"Force fields em {root}")
    table.add_column("Nome")
    table.add_column("Diretório")
    for location in locations:
        table.add_row(location.name, str(location.path))
    console.print(table)


@forcefield_app.command("locate")
def forcefield_locate(
    name: Annotated[
        str, typer.Argument(help="Nome configurado, com ou sem sufixo .ff.")
    ],
    project_dir: Annotated[
        Path,
        typer.Option(
            "--project-dir", help="Projeto para considerar a cópia legada local."
        ),
    ] = Path("."),
) -> None:
    """Mostra qual cópia do force field será usada para um projeto."""
    try:
        location = resolve_forcefield(name, project_dir.expanduser().resolve())
    except (OSError, RuntimeError, ValueError) as error:
        raise typer.BadParameter(
            f"Não foi possível localizar o force field {name!r}: {error}"
        ) from error
    if location is None:
        console.print(f"Force field não encontrado: {name}")
        raise typer.Exit(code=1)
    console.print(f"Nome: {location.name}")
    console.print(f"Origem: {location.source}")
    console.print(f"Diretório: {location.path}")
    if location.gmxlib is not None:
        console.print(f"GMXLIB: {location.gmxlib}")


@forcefield_app.command("validate")
def forcefield_validate(
    directory: Annotated[Path, typer.Argument(help="Diretório .ff a verificar.")],
) -> None:
    """Verifica se a pasta contém a estrutura mínima de um force field GROMACS."""
    try:
        valid_directory = validate_forcefield_directory(directory)
    except (OSError, ValueError) as error:
        raise typer.BadParameter(str(error)) from error
    console.print(f"Force field válido: [bold]{valid_directory}[/bold]")


@forcefield_app.command("install")
def forcefield_install(
    source: Annotated[Path, typer.Argument(help="Pasta .ff extraída para instalar.")],
    name: Annotated[
        str | None,
        typer.Option(
            "--name", help="Nome de destino opcional; por padrão usa o nome da pasta."
        ),
    ] = None,
) -> None:
    """Copia um force field para o diretório central sem sobrescrever destinos."""
    try:
        installed = install_forcefield(source, name=name)
    except (FileExistsError, FileNotFoundError, ValueError, OSError) as error:
        raise typer.BadParameter(str(error)) from error
    console.print(f"Force field instalado em: [bold]{installed}[/bold]", soft_wrap=True)


@app.command(rich_help_panel="Projeto e execução")
def startproject(
    name: Annotated[
        str,
        typer.Argument(help="Nome da nova pasta do projeto, sem caminhos."),
    ],
    destination: Annotated[
        Path,
        typer.Option(
            "--destination",
            "-d",
            help="Diretório onde o projeto será criado.",
        ),
    ] = Path("."),
    receptor: Annotated[
        str | None,
        typer.Option(
            "--receptor",
            help="PDB do receptor, relativo à raiz do projeto ou em caminho absoluto.",
        ),
    ] = None,
    ligand: Annotated[
        str | None,
        typer.Option(
            "--ligand",
            help="PDB do ligante, relativo à raiz do projeto ou em caminho absoluto.",
        ),
    ] = None,
    ligand_kind: Annotated[
        str,
        typer.Option(
            "--ligand-kind",
            help="Tipo de sistema inicial: peptide, small_molecule ou none.",
        ),
    ] = "peptide",
    gpu: Annotated[
        str,
        typer.Option(
            "--gpu",
            help="Uso de GPU no mdrun: auto, off ou force.",
        ),
    ] = "auto",
    profile: Annotated[
        str,
        typer.Option(
            "--profile",
            help="Perfil de simulação inicial: standard ou smoke.",
        ),
    ] = "standard",
    force: Annotated[
        bool,
        typer.Option("--force", help="Permite sobrescrever arquivos gerados."),
    ] = False,
) -> None:
    """Cria um projeto com configuração, pipeline e notebook iniciais."""
    try:
        project_dir = create_project(
            name=name,
            destination=destination.expanduser().resolve(),
            force=force,
            receptor=receptor,
            ligand=ligand,
            ligand_kind=ligand_kind,
            gpu=gpu,
            profile=profile,
        )
    except (OSError, ValueError) as error:
        raise typer.BadParameter(str(error)) from error

    console.print(f"Projeto criado em: [bold]{project_dir}[/bold]")
    console.print(f"Pipeline: [bold]{project_dir / 'pipeline.py'}[/bold]")
    console.print(f"Notebook Jupyter: [bold]{project_dir / 'project.ipynb'}[/bold]")


@app.command(rich_help_panel="Projeto e execução")
def validate(
    config: Annotated[
        Path,
        typer.Option("--project", "-p", help="Arquivo project.toml do projeto."),
    ] = Path("project.toml"),
) -> None:
    """Valida a configuração e a pipeline declarada pelo projeto."""
    project = _open_project(config)
    try:
        steps = _load_pipeline(project).validate()
    except (
        OSError,
        ImportError,
        SyntaxError,
        TypeError,
        ValueError,
    ) as error:
        raise typer.BadParameter(str(error)) from error
    loaded = project.config
    console.print(f"Configuração válida: [bold]{config.name}[/bold]")
    console.print(f"Caminho: {config}")
    console.print(f"Projeto: {loaded.project.name}")
    console.print(f"Passos de produção: {loaded.simulation.production_steps}")
    console.print(f"Pipeline válida: {loaded.pipeline.file} ({len(steps)} etapas)")


@app.command("list-residues", rich_help_panel="Ferramentas avançadas")
def list_residues(
    config: Annotated[
        Path,
        typer.Option("--project", "-p", help="Arquivo project.toml do projeto."),
    ] = Path("project.toml"),
    chain: Annotated[
        str | None,
        typer.Option("--chain", help="Filtra por cadeia, por exemplo A."),
    ] = None,
    resnames: Annotated[
        str | None,
        typer.Option(
            "--resnames",
            help="Filtra nomes de resíduos separados por vírgula, por exemplo HIS,ASP,SER.",
        ),
    ] = None,
) -> None:
    """Lista resíduos do complexo preparado e ajuda a preencher catalytic_residues."""
    config_path = config.expanduser().resolve()
    pdb_path = config_path.parent / "work" / "prep" / "complexo.pdb"
    if not pdb_path.is_file():
        raise typer.BadParameter(
            f"Complexo preparado não encontrado: {pdb_path}. "
            "Rode primeiro: gmxflow run --project project.toml --until prepare"
        )

    try:
        residues = _read_pdb_residues(pdb_path)
    except (OSError, ValueError) as error:
        raise typer.BadParameter(f"Não foi possível ler {pdb_path}: {error}") from error
    if chain is not None:
        residues = [residue for residue in residues if residue.chain == chain.strip()]
    wanted_resnames = _parse_resnames_filter(resnames)
    if wanted_resnames:
        residues = [
            residue for residue in residues if residue.name.upper() in wanted_resnames
        ]
    if not residues:
        raise typer.BadParameter("Nenhum resíduo encontrado com os filtros informados.")

    table = Table(title=f"Resíduos em {pdb_path}")
    table.add_column("Cadeia")
    table.add_column("Número", justify="right")
    table.add_column("Nome")
    table.add_column("Átomos", justify="right")
    table.add_column("Valor para config")
    for residue in residues:
        table.add_row(
            residue.chain or "-",
            str(residue.number),
            residue.name,
            str(residue.atom_count),
            str(residue.number),
        )
    console.print(table)

    if chain or wanted_resnames:
        values = ",".join(str(residue.number) for residue in residues)
        console.print(f'catalytic_residues = "{values}"')
    if _has_duplicated_residue_numbers(residues):
        console.print(
            "[yellow]Aviso:[/yellow] há números de resíduos repetidos em cadeias diferentes. "
            "Use --chain para evitar seleção ambígua."
        )


@app.command(rich_help_panel="Projeto e execução")
def plan(
    config: Annotated[
        Path,
        typer.Option("--project", "-p", help="Arquivo project.toml do projeto."),
    ] = Path("project.toml"),
) -> None:
    """Mostra as etapas declaradas no arquivo de pipeline do projeto."""
    project = _open_project(config)
    try:
        steps = _load_pipeline(project).validate()
    except (
        OSError,
        ImportError,
        SyntaxError,
        TypeError,
        ValueError,
    ) as error:
        raise typer.BadParameter(str(error)) from error

    table = Table(title=f"Pipeline declarada: {project.config.project.name}")
    table.add_column("Ordem", justify="right")
    table.add_column("ID da etapa")
    table.add_column("Descrição")
    for index, step in enumerate(steps, start=1):
        table.add_row(str(index), step.id, step.name)
    console.print(f"Definição: {project.config.pipeline.file}")
    console.print(table)


@app.command(rich_help_panel="Ferramentas avançadas")
def templates() -> None:
    """Lista os templates Jinja2 distribuídos com a CLI."""
    for template in available_templates():
        console.print(template)


@app.command("render-templates", rich_help_panel="Ferramentas avançadas")
def render_templates_command(
    config: Annotated[
        Path,
        typer.Option("--project", "-p", help="Arquivo project.toml do projeto."),
    ] = Path("project.toml"),
    force: Annotated[
        bool,
        typer.Option(
            "--force", help="Permite sobrescrever arquivos .mdp renderizados."
        ),
    ] = False,
) -> None:
    """Renderiza os templates .mdp para work/ sem executar GROMACS."""
    loaded = _load_config(config)
    config_path = config.expanduser().resolve()

    try:
        rendered = render_templates(
            config=loaded,
            project_root=config_path.parent,
            force=force,
        )
    except OSError as error:
        raise typer.BadParameter(str(error)) from error

    for item in rendered:
        console.print(f"Template renderizado: [bold]{item.output_path}[/bold]")


@app.command("setup-workspace", rich_help_panel="Ferramentas avançadas")
def setup_workspace(
    config: Annotated[
        Path,
        typer.Option("--project", "-p", help="Arquivo project.toml do projeto."),
    ] = Path("project.toml"),
) -> None:
    """Garante work/ e renderiza apenas templates .mdp ausentes."""
    loaded = _load_config(config)
    config_path = config.expanduser().resolve()
    try:
        setup = ensure_workspace(config=loaded, project_root=config_path.parent)
    except OSError as error:
        raise typer.BadParameter(f"Não foi possível preparar o workspace: {error}") from error

    console.print(f"Workspace preparado: [bold]{setup.work_root}[/bold]")
    for directory in setup.directories:
        console.print(f"Diretório garantido: {directory}")
    for item in setup.rendered_templates:
        console.print(f"Template renderizado: [bold]{item.output_path}[/bold]")
    for path in setup.existing_templates:
        console.print(f"Template existente: {path}")


@app.command("clean", rich_help_panel="Projeto e execução")
def clean(
    config: Annotated[
        Path,
        typer.Option("--project", "-p", help="Arquivo project.toml do projeto."),
    ] = Path("project.toml"),
    templates: Annotated[
        bool,
        typer.Option(
            "--templates", help="Remove também os templates .mdp preservados por padrão."
        ),
    ] = False,
    all_work: Annotated[
        bool,
        typer.Option(
            "--all-work",
            help="Remove todo work/, inclusive os templates .mdp, e recria as pastas.",
        ),
    ] = False,
) -> None:
    """Remove artefatos regeneráveis de work/."""
    _load_config(config)
    config_path = config.expanduser().resolve()
    try:
        result = clean_workspace(
            project_root=config_path.parent,
            remove_templates=templates,
            all_work=all_work,
        )
    except OSError as error:
        raise typer.BadParameter(f"Não foi possível limpar o workspace: {error}") from error

    console.print(f"Workspace limpo: [bold]{result.work_root}[/bold]")
    for path in result.removed_paths:
        console.print(f"Removido: {path}")
    for path in result.preserved_paths:
        console.print(f"Preservado: {path}")
    if not result.removed_paths:
        console.print("Nenhum artefato para remover.")


@app.command("prepare-complex", rich_help_panel="Ferramentas avançadas")
def prepare_complex(
    config: Annotated[
        Path,
        typer.Option("--project", "-p", help="Arquivo project.toml do projeto."),
    ] = Path("project.toml"),
    force: Annotated[
        bool,
        typer.Option("--force", help="Permite sobrescrever arquivos de preparação."),
    ] = False,
) -> None:
    """Prepara a proteína, o ligante opcional e o complexo em work/prep."""
    loaded = _load_config(config)
    config_path = config.expanduser().resolve()
    project_root = config_path.parent
    output_dir = project_root / "work" / "prep"
    receptor_pdb = _resolve_project_path(loaded.input.receptor_pdb, project_root)
    ligand_pdb = (
        None
        if loaded.input.ligand_kind == "none"
        else _resolve_project_path(loaded.input.ligand_pdb, project_root)
    )

    try:
        result = prepare_complex_files(
            receptor_pdb=receptor_pdb,
            ligand_pdb=ligand_pdb,
            output_dir=output_dir,
            ph=loaded.input.ph,
            force_field_name=loaded.force_field.name,
            ligand_kind=loaded.input.ligand_kind,
            ligand_resname=loaded.input.ligand_resname,
            remove_resnames=tuple(loaded.input.remove_resnames),
            force=force,
        )
    except (OSError, ValueError, RuntimeError) as error:
        raise typer.BadParameter(str(error)) from error

    console.print(f"Complexo preparado: [bold]{result.complex_pdb}[/bold]")
    if result.cleaned_receptor_pdb is not None:
        console.print(f"PDB filtrado: [bold]{result.cleaned_receptor_pdb}[/bold]")
    console.print(f"Átomos do receptor: {result.receptor_atoms}")
    if result.ligand_pdb is not None:
        console.print(f"Átomos do ligante: {result.ligand_atoms}")
    console.print(f"Histidina: {result.histidine_form}")
    console.print(f"Pontes S-S: {result.disulfide_residues or '-'}")


@app.command("prepare-ligand", rich_help_panel="Ferramentas avançadas")
def prepare_ligand(
    config: Annotated[
        Path,
        typer.Option("--project", "-p", help="Arquivo project.toml do projeto."),
    ] = Path("project.toml"),
    force_field_dir: Annotated[
        Path | None,
        typer.Option(
            "--force-field-dir",
            help="Diretório .ff CHARMM usado pelo conversor CGenFF.",
        ),
    ] = None,
    force: Annotated[
        bool,
        typer.Option("--force", help="Permite regenerar arquivos existentes."),
    ] = False,
) -> None:
    """Converte CGenFF ou importa uma topologia GROMACS externa do ligante."""
    loaded = _load_config(config)
    config_path = config.expanduser().resolve()

    try:
        result = prepare_ligand_files(
            loaded,
            project_root=config_path.parent,
            force_field_dir=force_field_dir,
            force=force,
        )
    except (OSError, RuntimeError, ValueError) as error:
        raise typer.BadParameter(str(error)) from error

    console.print(f"Ligante preparado: [bold]{result.resname}[/bold]")
    console.print(f"ITP: [bold]{result.itp_path}[/bold]")
    if result.prm_path is not None:
        console.print(f"PRM: [bold]{result.prm_path}[/bold]")
    if result.top_path is not None:
        console.print(f"TOP: [bold]{result.top_path}[/bold]")
    console.print(f"PDB: [bold]{result.pdb_path}[/bold]")
    for warning in result.warnings:
        console.print(f"[yellow]Aviso:[/yellow] {warning}")


@app.command("assemble-complex", rich_help_panel="Ferramentas avançadas")
def assemble_complex(
    config: Annotated[
        Path,
        typer.Option("--project", "-p", help="Arquivo project.toml do projeto."),
    ] = Path("project.toml"),
    topology_output: Annotated[
        Path,
        typer.Option(
            "--topology-output",
            help="Topologia de saída, relativa à raiz do projeto ou absoluta.",
        ),
    ] = Path("work/topo/topol_complex.top"),
    force: Annotated[
        bool,
        typer.Option("--force", help="Permite regenerar arquivos existentes."),
    ] = False,
) -> None:
    """Monta complexo .gro e topologia para ligante pequeno."""
    loaded = _load_config(config)
    config_path = config.expanduser().resolve()

    try:
        result = assemble_small_molecule_complex(
            loaded,
            project_root=config_path.parent,
            topology_output=topology_output,
            force=force,
        )
    except (OSError, RuntimeError, ValueError) as error:
        raise typer.BadParameter(str(error)) from error

    console.print(f"Complexo montado: [bold]{result.complex_gro}[/bold]")
    console.print(f"Topologia atualizada: [bold]{result.topology}[/bold]")
    console.print(f"Átomos da proteína: {result.protein_atoms}")
    console.print(f"Átomos do ligante: {result.ligand_atoms}")


@app.command("solvate-system", rich_help_panel="Ferramentas avançadas")
def solvate_system(
    config: Annotated[
        Path,
        typer.Option("--project", "-p", help="Arquivo project.toml do projeto."),
    ] = Path("project.toml"),
    topology_output: Annotated[
        Path,
        typer.Option(
            "--topology-output",
            help="Topologia de saída, relativa à raiz do projeto ou absoluta.",
        ),
    ] = Path("work/topo/topol_solvated.top"),
    topology_input: Annotated[
        Path,
        typer.Option(
            "--topology-input",
            help="Topologia de entrada, relativa à raiz do projeto ou absoluta.",
        ),
    ] = Path("work/topo/topol.top"),
    force: Annotated[
        bool,
        typer.Option("--force", help="Permite regenerar arquivos existentes."),
    ] = False,
) -> None:
    """Normaliza a topologia e adiciona solvente."""
    loaded = _load_config(config)
    config_path = config.expanduser().resolve()
    project_root = config_path.parent
    source_topology = _resolve_project_path(str(topology_input), project_root)
    output_topology = _resolve_project_path(str(topology_output), project_root)

    box_coordinates = project_root / "work" / "box" / "box.gro"
    if not box_coordinates.is_file():
        raise typer.BadParameter(
            f"Caixa não encontrada: {box_coordinates}. "
            "Execute as etapas anteriores da pipeline primeiro."
        )
    _copy_topology_for_cli(
        source_topology,
        output_topology,
        generated_outputs=(project_root / "work" / "box" / "solv.gro",),
        force=force,
    )
    try:
        reset_molecules_section(
            output_topology,
            remove_molecules={
                "SOL",
                loaded.solvent.positive_ion,
                loaded.solvent.negative_ion,
            },
        )
    except (OSError, ValueError) as error:
        raise typer.BadParameter(f"Não foi possível preparar a topologia: {error}") from error
    command = [
        gmx_executable(loaded),
        "solvate",
        "-cp",
        "box.gro",
        "-cs",
        loaded.solvent.water_structure,
        "-p",
        str(output_topology),
        "-o",
        "solv.gro",
    ]
    try:
        completed = subprocess.run(
            command,
            cwd=project_root / "work" / "box",
            text=True,
            check=False,
        )
    except OSError as error:
        raise typer.BadParameter(
            f"Não foi possível executar o GROMACS: {error}"
        ) from error
    if completed.returncode != 0:
        raise typer.Exit(code=completed.returncode)


@app.command("genion-system", hidden=True)
def genion_system(
    topology_input: Annotated[
        Path,
        typer.Option("--topology-input", help="Topologia solvatada de entrada."),
    ],
    topology_output: Annotated[
        Path,
        typer.Option("--topology-output", help="Nova topologia com íons."),
    ],
    config: Annotated[
        Path,
        typer.Option("--project", "-p", help="Arquivo project.toml do projeto."),
    ] = Path("project.toml"),
    force: Annotated[
        bool,
        typer.Option("--force", help="Permite regenerar arquivos existentes."),
    ] = False,
) -> None:
    """Adiciona íons preservando a topologia solvatada original."""
    loaded = _load_config(config)
    config_path = config.expanduser().resolve()
    project_root = config_path.parent
    source_topology = _resolve_project_path(str(topology_input), project_root)
    output_topology = _resolve_project_path(str(topology_output), project_root)
    ions_input = project_root / "work" / "box" / "ions.tpr"
    if not ions_input.is_file():
        raise typer.BadParameter(
            f"Entrada de íons não encontrada: {ions_input}. "
            "Execute primeiro a etapa ions-grompp da pipeline."
        )
    _copy_topology_for_cli(
        source_topology,
        output_topology,
        generated_outputs=(project_root / "work" / "box" / "ions.gro",),
        force=force,
    )
    command = [
        gmx_executable(loaded),
        "genion",
        "-s",
        "ions.tpr",
        "-o",
        "ions.gro",
        "-p",
        str(output_topology),
        "-pname",
        loaded.solvent.positive_ion,
        "-nname",
        loaded.solvent.negative_ion,
        "-conc",
        str(loaded.solvent.salt_concentration_m),
    ]
    if loaded.solvent.neutralize:
        command.append("-neutral")
    try:
        completed = subprocess.run(
            command,
            cwd=project_root / "work" / "box",
            input="SOL\n",
            text=True,
            check=False,
        )
    except OSError as error:
        raise typer.BadParameter(
            f"Não foi possível executar o GROMACS: {error}"
        ) from error
    if completed.returncode != 0:
        raise typer.Exit(code=completed.returncode)


@app.command("analyze", rich_help_panel="Ferramentas avançadas")
def analyze(
    config: Annotated[
        Path,
        typer.Option("--project", "-p", help="Arquivo project.toml do projeto."),
    ] = Path("project.toml"),
    force: Annotated[
        bool,
        typer.Option("--force", help="Permite regenerar arquivos existentes."),
    ] = False,
) -> None:
    """Executa análises principais sobre a trajetória alinhada."""
    loaded = _load_config(config)
    config_path = config.expanduser().resolve()

    try:
        results = run_analysis(loaded, project_root=config_path.parent, force=force)
    except (OSError, RuntimeError, ValueError) as error:
        raise typer.BadParameter(str(error)) from error

    for result in results:
        console.print(
            f"Análise concluída: {result.name} -> [bold]{result.output_path}[/bold]"
        )


@app.command("interaction-energy", rich_help_panel="Ferramentas avançadas")
def interaction_energy(
    config: Annotated[
        Path,
        typer.Option("--project", "-p", help="Arquivo project.toml do projeto."),
    ] = Path("project.toml"),
    force: Annotated[
        bool,
        typer.Option("--force", help="Permite regenerar arquivos existentes."),
    ] = False,
) -> None:
    """Calcula energia aproximada de interação receptor-ligante por rerun."""
    loaded = _load_config(config)
    config_path = config.expanduser().resolve()

    try:
        results = run_interaction_energy(
            loaded, project_root=config_path.parent, force=force
        )
    except (OSError, RuntimeError, ValueError) as error:
        raise typer.BadParameter(str(error)) from error

    for result in results:
        console.print(
            f"Energia de interação concluída: {result.name} -> [bold]{result.output_path}[/bold]"
        )


@app.command("thermodynamics", rich_help_panel="Ferramentas avançadas")
def thermodynamics(
    config: Annotated[
        Path,
        typer.Option("--project", "-p", help="Arquivo project.toml do projeto."),
    ] = Path("project.toml"),
    force: Annotated[
        bool,
        typer.Option("--force", help="Permite regenerar arquivos existentes."),
    ] = False,
) -> None:
    """Extrai energia potencial, temperatura, pressão e densidade."""
    loaded = _load_config(config)
    config_path = config.expanduser().resolve()

    try:
        results = run_thermodynamic_analysis(
            loaded, project_root=config_path.parent, force=force
        )
    except (OSError, RuntimeError, ValueError) as error:
        raise typer.BadParameter(str(error)) from error

    for result in results:
        console.print(
            f"Propriedade termodinâmica concluída: {result.name} -> "
            f"[bold]{result.output_path}[/bold]"
        )


@app.command("sasa", rich_help_panel="Ferramentas avançadas")
def sasa(
    config: Annotated[
        Path,
        typer.Option("--project", "-p", help="Arquivo project.toml do projeto."),
    ] = Path("project.toml"),
    force: Annotated[
        bool,
        typer.Option("--force", help="Permite regenerar arquivos existentes."),
    ] = False,
) -> None:
    """Calcula SASA e BSA aproximado para receptor-ligante."""
    loaded = _load_config(config)
    config_path = config.expanduser().resolve()

    try:
        results = run_sasa_analysis(loaded, project_root=config_path.parent, force=force)
    except (OSError, RuntimeError, ValueError) as error:
        raise typer.BadParameter(str(error)) from error

    for result in results:
        console.print(
            f"SASA concluído: {result.name} -> [bold]{result.output_path}[/bold]"
        )


@app.command("plot-analysis", rich_help_panel="Ferramentas avançadas")
def plot_analysis(
    config: Annotated[
        Path,
        typer.Option("--project", "-p", help="Arquivo project.toml do projeto."),
    ] = Path("project.toml"),
    force: Annotated[
        bool,
        typer.Option("--force", help="Permite regenerar arquivos existentes."),
    ] = False,
) -> None:
    """Gera figuras PNG a partir dos arquivos .xvg de análise."""
    from gmxflow.plots import generate_analysis_plots

    loaded = _load_config(config)
    config_path = config.expanduser().resolve()

    try:
        results = generate_analysis_plots(
            loaded, project_root=config_path.parent, force=force
        )
    except (OSError, RuntimeError, ValueError) as error:
        raise typer.BadParameter(f"Não foi possível gerar as figuras: {error}") from error
    if not results:
        raise typer.BadParameter(
            "Nenhuma série de análise foi encontrada em work/analysis. "
            "Execute primeiro as etapas de análise da pipeline."
        )
    for result in results:
        console.print(
            f"Figura gerada: {result.name} -> [bold]{result.output_path}[/bold]"
        )


@app.command("report", rich_help_panel="Ferramentas avançadas")
def report(
    config: Annotated[
        Path,
        typer.Option("--project", "-p", help="Arquivo project.toml do projeto."),
    ] = Path("project.toml"),
    force: Annotated[
        bool,
        typer.Option("--force", help="Permite regenerar arquivos existentes."),
    ] = False,
) -> None:
    """Gera relatório consolidado em outputs/."""
    loaded = _load_config(config)
    config_path = config.expanduser().resolve()

    try:
        result = generate_report(loaded, project_root=config_path.parent, force=force)
    except (OSError, RuntimeError, ValueError) as error:
        raise typer.BadParameter(f"Não foi possível gerar o relatório: {error}") from error
    console.print(f"Resumo JSON: [bold]{result.summary_json}[/bold]")
    console.print(f"Resumo texto: [bold]{result.summary_txt}[/bold]")
    console.print(f"Relatório HTML: [bold]{result.report_html}[/bold]")


@app.command(rich_help_panel="Projeto e execução")
def run(
    config: Annotated[
        Path,
        typer.Option("--project", "-p", help="Arquivo project.toml do projeto."),
    ] = Path("project.toml"),
    dry_run: Annotated[
        bool,
        typer.Option(
            "--dry-run", help="Mostra o plano detalhado sem executar comandos."
        ),
    ] = False,
    strict_inputs: Annotated[
        bool,
        typer.Option(
            "--strict-inputs",
            help="Falha se as entradas externas das etapas selecionadas não existirem.",
        ),
    ] = False,
    from_step: Annotated[
        str | None,
        typer.Option(
            "--from-step",
            help=(
                "ID da primeira etapa a executar; artefatos produzidos antes dela "
                "devem já existir. Consulte gmxflow plan."
            ),
        ),
    ] = None,
    until: Annotated[
        str | None,
        typer.Option(
            "--until",
            help="ID da última etapa a executar, inclusive; consulte gmxflow plan.",
        ),
    ] = None,
) -> None:
    """Executa a pipeline declarada pelo projeto ou mostra seus comandos em dry-run."""
    config_path = config.expanduser().resolve()
    project = _open_project(config_path)

    try:
        workflow = _load_pipeline(project).select_steps(
            from_step=from_step, until=until
        )
        steps = workflow.validate()
        if strict_inputs:
            for path in _workflow_input_paths(steps, config_path.parent):
                if not path.is_file():
                    raise FileNotFoundError(
                        f"Arquivo de entrada não encontrado: {path}"
                    )
    except (
        OSError,
        ImportError,
        SyntaxError,
        TypeError,
        ValueError,
    ) as error:
        raise typer.BadParameter(str(error)) from error

    blocked_steps = [
        step.id
        for step in steps
        if isinstance(step, GromacsCommandStep) and step.id not in REAL_EXECUTION_STEPS
    ]
    if not dry_run and blocked_steps:
        console.print(
            "Há etapas internas ainda não liberadas para execução real: "
            + ", ".join(blocked_steps)
            + ". Use --dry-run para inspecionar o plano."
        )
        raise typer.Exit(code=2)

    declared_file = project.config.pipeline.file
    step_sequence = " → ".join(step.id for step in steps)
    console.print(f"Pipeline declarada em [bold]{declared_file}[/bold]")
    console.print(f"Etapas selecionadas: {step_sequence}")

    if dry_run:
        try:
            report = workflow.run(dry_run=True, state_path=Path("work/state.json"))
            _print_workflow_dry_run(report, steps, workflow)
        except (OSError, RuntimeError, TypeError, ValueError) as error:
            raise typer.BadParameter(str(error)) from error
        return

    total_steps = len(steps)
    indexes = {step.id: index for index, step in enumerate(steps, start=1)}

    def print_step_start(step: Step) -> None:
        index = indexes[step.id]
        console.print(
            f"[{index}/{total_steps} {((index - 1) / total_steps) * 100:5.1f}%] "
            f"Iniciando: [bold]{step.id}[/bold]"
        )

    def print_step_done(result: WorkflowStepResult) -> None:
        index = indexes[result.step_id]
        status = {
            WorkflowStepStatus.SUCCEEDED: "concluída",
            WorkflowStepStatus.SKIPPED: "ignorada",
            WorkflowStepStatus.FAILED: "falhou",
            WorkflowStepStatus.BLOCKED: "bloqueada",
            WorkflowStepStatus.PLANNED: "planejada",
        }[result.status]
        console.print(
            f"[{index}/{total_steps} {(index / total_steps) * 100:5.1f}%] "
            f"Etapa {status}: [bold]{result.step_id}[/bold] "
            f"({result.elapsed_seconds:.2f}s) log={result.log_path}"
        )

    try:
        console.print(f"Preparando workspace do projeto: [bold]{project.root}[/bold]")
        workflow.run(
            state_path=Path("work/state.json"),
            on_step_start=print_step_start,
            on_step_done=print_step_done,
        )
    except (OSError, RuntimeError, ValueError) as error:
        raise typer.BadParameter(str(error)) from error


def _print_workflow_dry_run(
    report: WorkflowExecutionReport,
    steps: tuple[Step, ...],
    workflow: PipelineBuilder,
) -> None:
    console.print("[bold]DRY-RUN: nenhum comando externo será executado[/bold]")
    by_id = {step.id: step for step in steps}
    commands_by_step: dict[str, list[str]] = {}
    for item in workflow.commands():
        commands_by_step.setdefault(item["step"], []).append(item["command"])
    for index, result in enumerate(report.results, start=1):
        step_id = result.step_id
        step = by_id[step_id]
        console.print(f"{index}. [bold]{step_id}[/bold]")
        console.print(f"   Descrição: {step.name}")
        if isinstance(step, GromacsCommandStep):
            console.print(f"   Workdir: {step.workdir}")
            console.print(f"   Comando: {' '.join(step.command)}")
            if step.stdin is not None:
                console.print(f"   stdin: {step.stdin!r}")
            inputs = tuple(map(str, step.input_paths))
            outputs = tuple(map(str, step.output_paths))
        else:
            console.print("   Tipo: Step personalizado")
            command_lines = commands_by_step.get(step_id, [])
            if command_lines:
                for command in command_lines:
                    console.print(f"   Comando: {command}")
            else:
                console.print("   Operação: definida em run(context)")
            inputs = tuple(artifact.key for artifact in step.inputs)
            outputs = tuple(artifact.key for artifact in step.outputs)
        console.print("   Entradas: " + (", ".join(inputs) or "-"))
        console.print("   Saídas: " + (", ".join(outputs) or "-"))


def _workflow_input_paths(
    steps: tuple[Step, ...], project_root: Path
) -> tuple[Path, ...]:
    """Resolve external inputs for the selected linear Step sequence."""
    produced = {artifact.key for step in steps for artifact in step.outputs}
    paths: set[Path] = set()
    for step in steps:
        input_paths = (
            dict(zip((item.key for item in step.inputs), step.input_paths, strict=True))
            if isinstance(step, GromacsCommandStep)
            else {}
        )
        for artifact in step.inputs:
            if artifact.key in produced:
                continue
            path = input_paths.get(artifact.key, artifact.path)
            if path is None and Path(artifact.key).is_absolute():
                path = Path(artifact.key)
            if path is None:
                raise ValueError(
                    f"A entrada externa {artifact.key!r} do Step {step.id!r} "
                    "precisa declarar Artifact.path para validar caminhos no CLI"
                )
            paths.add(_resolve_project_path(path, project_root))
    return tuple(sorted(paths))


def _resolve_project_path(value: str | Path, project_root: Path) -> Path:
    path = Path(value).expanduser()
    if path.is_absolute():
        return path
    return project_root / path


def _copy_topology_for_cli(
    source: Path,
    destination: Path,
    *,
    generated_outputs: tuple[Path, ...] = (),
    force: bool = False,
) -> None:
    """Copy an input topology to a distinct output path with CLI-friendly errors."""
    if not source.is_file():
        raise typer.BadParameter(f"Topologia de entrada não encontrada: {source}")
    if destination.resolve() == source.resolve():
        raise typer.BadParameter(
            "A topologia de saída deve ser diferente da topologia de entrada."
        )
    reserved_outputs = {path.resolve() for path in generated_outputs}
    if destination.resolve() in reserved_outputs:
        raise typer.BadParameter(
            "O caminho da topologia de saída coincide com um arquivo de coordenadas "
            "gerado pelo GROMACS. Escolha outro --topology-output."
        )
    if source.resolve() in reserved_outputs:
        raise typer.BadParameter(
            "O caminho da topologia de entrada coincide com um arquivo de coordenadas "
            "gerado pelo GROMACS. Verifique --topology-input."
        )
    existing = [
        path for path in (destination, *generated_outputs) if path.exists()
    ]
    if existing and not force:
        paths = "\n".join(f"- {path}" for path in existing)
        raise typer.BadParameter(
            "Arquivos de saída já existem; nada foi sobrescrito.\n"
            f"{paths}\nUse --force para regenerá-los."
        )
    try:
        destination.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(source, destination)
    except OSError as error:
        raise typer.BadParameter(
            f"Não foi possível copiar a topologia para {destination}: {error}"
        ) from error


def _read_pdb_residues(path: Path) -> list[ResidueInfo]:
    atom_counts: dict[tuple[str, int, str], int] = {}
    order: list[tuple[str, int, str]] = []
    for line in path.read_text(encoding="utf-8").splitlines():
        if not line.startswith(("ATOM", "HETATM")):
            continue
        chain = line[21:22].strip()
        number = int(line[22:26])
        name = line[17:20].strip()
        key = (chain, number, name)
        if key not in atom_counts:
            atom_counts[key] = 0
            order.append(key)
        atom_counts[key] += 1
    return [
        ResidueInfo(
            chain=chain,
            number=number,
            name=name,
            atom_count=atom_counts[(chain, number, name)],
        )
        for chain, number, name in order
    ]


def _parse_resnames_filter(resnames: str | None) -> set[str]:
    if resnames is None:
        return set()
    return {
        value.strip().upper()
        for value in resnames.replace(";", ",").split(",")
        if value.strip()
    }


def _has_duplicated_residue_numbers(residues: list[ResidueInfo]) -> bool:
    chains_by_number: dict[int, set[str]] = {}
    for residue in residues:
        chains_by_number.setdefault(residue.number, set()).add(residue.chain)
    return any(len(chains) > 1 for chains in chains_by_number.values())
