from __future__ import annotations

import os
import shutil
import subprocess
from collections.abc import Callable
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
from gmxflow.config import load_config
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
    REAL_EXECUTION_STEPS,
    PipelineBuilder,
    Step,
)
from gmxflow.preparation import prepare_complex as prepare_complex_files
from gmxflow.project import available_templates, create_project
from gmxflow.report import generate_report
from gmxflow.small_molecule import assemble_small_molecule_complex
from gmxflow.topology import reset_molecules_section
from gmxflow.project import Project
from gmxflow.workspace import clean_workspace, ensure_workspace, render_templates

app = typer.Typer(
    help="CLI para preparar, executar e analisar pipelines de dinâmica molecular com GROMACS."
)
forcefield_app = typer.Typer(help="Gerencia force fields externos do GROMACS.")
app.add_typer(forcefield_app, name="forcefield")
console = Console()

_PIPELINE_APPENDERS: dict[str, Callable[[PipelineBuilder], PipelineBuilder]] = {
    "prepare": PipelineBuilder.prepare,
    "topology": PipelineBuilder.topology,
    "ligand-topology": PipelineBuilder.ligand_topology,
    "protein-topology": PipelineBuilder.protein_topology,
    "assemble-complex": PipelineBuilder.assemble_complex,
    "box": PipelineBuilder.box,
    "solvate": PipelineBuilder.solvate,
    "ions-grompp": PipelineBuilder.prepare_ions,
    "ions": PipelineBuilder.add_ions,
    "em-grompp": PipelineBuilder.prepare_energy_minimization,
    "em": PipelineBuilder.energy_minimization,
    "nvt-grompp": PipelineBuilder.prepare_nvt,
    "nvt": PipelineBuilder.nvt_equilibration,
    "npt-grompp": PipelineBuilder.prepare_npt,
    "npt": PipelineBuilder.npt_equilibration,
    "production-grompp": PipelineBuilder.prepare_production,
    "production": PipelineBuilder.production,
    "pbc-nojump": PipelineBuilder.remove_periodic_jumps,
    "pbc-center": PipelineBuilder.center_trajectory,
    "fit": PipelineBuilder.fit_trajectory,
    "analysis": PipelineBuilder.analyze,
    "thermodynamics": PipelineBuilder.thermodynamics,
    "interaction-energy": PipelineBuilder.interaction_energy,
    "sasa": PipelineBuilder.sasa,
    "plots": PipelineBuilder.plots,
    "report": PipelineBuilder.report,
}


@dataclass(frozen=True)
class ResidueInfo:
    chain: str
    number: int
    name: str
    atom_count: int


@forcefield_app.command("path")
def forcefield_path() -> None:
    """Mostra o diretório central de force fields deste usuário."""
    console.print(user_forcefield_root())
    if FORCEFIELD_ENV in os.environ:
        console.print(f"Diretório definido por {FORCEFIELD_ENV}.")


@forcefield_app.command("list")
def forcefield_list() -> None:
    """Lista force fields instalados no diretório central do usuário."""
    locations = list_user_forcefields()
    if not locations:
        console.print(f"Nenhum force field instalado em {user_forcefield_root()}")
        return
    table = Table(title=f"Force fields em {user_forcefield_root()}")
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
    ] = Path.cwd(),
) -> None:
    """Mostra qual cópia do force field será usada para um projeto."""
    location = resolve_forcefield(name, project_dir)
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
    except (FileNotFoundError, ValueError) as error:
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


@app.command()
def startproject(
    name: Annotated[str, typer.Argument(help="Nome do projeto a ser criado.")],
    destination: Annotated[
        Path,
        typer.Option(
            "--destination",
            "-d",
            help="Diretório onde o projeto será criado.",
        ),
    ] = Path.cwd(),
    receptor: Annotated[
        str | None,
        typer.Option("--receptor", help="Caminho inicial do PDB do receptor."),
    ] = None,
    ligand: Annotated[
        str | None,
        typer.Option("--ligand", help="Caminho inicial do PDB do ligante."),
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
    """Cria uma estrutura inicial de projeto, inspirado no startproject do Django."""
    try:
        project_dir = create_project(
            name=name,
            destination=destination,
            force=force,
            receptor=receptor,
            ligand=ligand,
            ligand_kind=ligand_kind,
            gpu=gpu,
            profile=profile,
        )
    except (FileExistsError, ValueError) as error:
        raise typer.BadParameter(str(error)) from error

    console.print(f"Projeto criado em: [bold]{project_dir}[/bold]")
    console.print(f"Notebook Jupyter: [bold]{project_dir / 'project.ipynb'}[/bold]")


@app.command()
def validate(
    config: Annotated[
        Path,
        typer.Option("--project", "-p", help="Arquivo project.toml do projeto."),
    ] = Path("project.toml"),
) -> None:
    """Valida o arquivo de configuração TOML."""
    loaded = load_config(config)
    console.print(f"Configuração válida: [bold]{config.name}[/bold]")
    console.print(f"Caminho: {config}")
    console.print(f"Projeto: {loaded.project.name}")
    console.print(f"Passos de produção: {loaded.simulation.production_steps}")


@app.command("list-residues")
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

    residues = _read_pdb_residues(pdb_path)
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


@app.command()
def plan(
    config: Annotated[
        Path,
        typer.Option("--project", "-p", help="Arquivo project.toml do projeto."),
    ] = Path("project.toml"),
) -> None:
    """Mostra o plano de execução sem rodar GROMACS."""
    loaded = load_config(config)

    table = Table(title=f"Plano de execução: {loaded.project.name}")
    table.add_column("Etapa")
    table.add_column("Comando principal")
    table.add_column("Saída esperada")

    rows = [
        ("Preparação", "gmxflow prepare-complex", "work/prep/complexo.pdb"),
        ("Topologia", "gmx pdb2gmx", "topo/complexo.gro, topol.top"),
        ("Caixa", "gmx editconf", "box/box.gro"),
        ("Solvatação", "gmx solvate", "box/solv.gro"),
        ("Íons", "gmx genion", "box/ions.gro"),
        ("Minimização", "gmx grompp + gmx mdrun", "em/em.gro"),
        ("NVT", "gmx grompp + gmx mdrun", "nvt/nvt.gro"),
        ("NPT", "gmx grompp + gmx mdrun", "npt/npt.gro"),
        ("Produção", "gmx grompp + gmx mdrun", "prod/md.xtc"),
        ("Pós-processamento", "gmx trjconv", "prod/md_fit.xtc"),
        ("Análises", "gmx rms/rmsf/gyrate/mindist/hbond", "analysis/*.xvg"),
        ("Figuras", "gmxflow plot-analysis", "analysis/*.png"),
        ("Relatório", "gmxflow report", "outputs/report.html"),
    ]
    for row in rows:
        table.add_row(*row)

    console.print(table)


@app.command()
def templates() -> None:
    """Lista os templates Jinja2 distribuídos com a CLI."""
    for template in available_templates():
        console.print(template)


@app.command("render-templates")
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
    loaded = load_config(config)
    config_path = config.expanduser().resolve()

    try:
        rendered = render_templates(
            config=loaded,
            project_root=config_path.parent,
            force=force,
        )
    except FileExistsError as error:
        raise typer.BadParameter(str(error)) from error

    for item in rendered:
        console.print(f"Template renderizado: [bold]{item.output_path}[/bold]")


@app.command("setup-workspace")
def setup_workspace(
    config: Annotated[
        Path,
        typer.Option("--project", "-p", help="Arquivo project.toml do projeto."),
    ] = Path("project.toml"),
) -> None:
    """Garante work/ e renderiza apenas templates .mdp ausentes."""
    loaded = load_config(config)
    config_path = config.expanduser().resolve()
    setup = ensure_workspace(config=loaded, project_root=config_path.parent)

    console.print(f"Workspace preparado: [bold]{setup.work_root}[/bold]")
    for directory in setup.directories:
        console.print(f"Diretório garantido: {directory}")
    for item in setup.rendered_templates:
        console.print(f"Template renderizado: [bold]{item.output_path}[/bold]")
    for path in setup.existing_templates:
        console.print(f"Template existente: {path}")


@app.command("clean")
def clean(
    config: Annotated[
        Path,
        typer.Option("--project", "-p", help="Arquivo project.toml do projeto."),
    ] = Path("project.toml"),
    templates: Annotated[
        bool,
        typer.Option("--templates", help="Remove também os .mdp renderizados."),
    ] = False,
    all_work: Annotated[
        bool,
        typer.Option(
            "--all-work", help="Remove todo work/ e recria diretórios vazios."
        ),
    ] = False,
) -> None:
    """Remove artefatos regeneráveis de work/."""
    load_config(config)
    config_path = config.expanduser().resolve()
    result = clean_workspace(
        project_root=config_path.parent,
        remove_templates=templates,
        all_work=all_work,
    )

    console.print(f"Workspace limpo: [bold]{result.work_root}[/bold]")
    for path in result.removed_paths:
        console.print(f"Removido: {path}")
    for path in result.preserved_paths:
        console.print(f"Preservado: {path}")
    if not result.removed_paths:
        console.print("Nenhum artefato para remover.")


@app.command("prepare-complex")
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
    loaded = load_config(config)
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
    except (FileExistsError, FileNotFoundError, ValueError, RuntimeError) as error:
        raise typer.BadParameter(str(error)) from error

    console.print(f"Complexo preparado: [bold]{result.complex_pdb}[/bold]")
    if result.cleaned_receptor_pdb is not None:
        console.print(f"PDB filtrado: [bold]{result.cleaned_receptor_pdb}[/bold]")
    console.print(f"Átomos do receptor: {result.receptor_atoms}")
    if result.ligand_pdb is not None:
        console.print(f"Átomos do ligante: {result.ligand_atoms}")
    console.print(f"Histidina: {result.histidine_form}")
    console.print(f"Pontes S-S: {result.disulfide_residues or '-'}")


@app.command("prepare-ligand")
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
) -> None:
    """Converte .mol2 + .str CGenFF para topologia GROMACS do ligante."""
    loaded = load_config(config)
    config_path = config.expanduser().resolve()

    try:
        result = prepare_ligand_files(
            loaded,
            project_root=config_path.parent,
            force_field_dir=force_field_dir,
        )
    except (FileNotFoundError, RuntimeError, ValueError) as error:
        raise typer.BadParameter(str(error)) from error

    console.print(f"Ligante preparado: [bold]{result.resname}[/bold]")
    console.print(f"ITP: [bold]{result.itp_path}[/bold]")
    console.print(f"PRM: [bold]{result.prm_path}[/bold]")
    console.print(f"TOP: [bold]{result.top_path}[/bold]")
    console.print(f"PDB: [bold]{result.pdb_path}[/bold]")
    for warning in result.warnings:
        console.print(f"[yellow]Aviso:[/yellow] {warning}")


@app.command("assemble-complex")
def assemble_complex(
    config: Annotated[
        Path,
        typer.Option("--project", "-p", help="Arquivo project.toml do projeto."),
    ] = Path("project.toml"),
    topology_output: Annotated[
        Path,
        typer.Option("--topology-output", help="Arquivo de topologia para o complexo."),
    ] = Path("work/topo/topol_complex.top"),
) -> None:
    """Monta complexo .gro e topologia para ligante pequeno."""
    loaded = load_config(config)
    config_path = config.expanduser().resolve()

    try:
        result = assemble_small_molecule_complex(
            loaded,
            project_root=config_path.parent,
            topology_output=topology_output,
        )
    except (FileNotFoundError, RuntimeError, ValueError) as error:
        raise typer.BadParameter(str(error)) from error

    console.print(f"Complexo montado: [bold]{result.complex_gro}[/bold]")
    console.print(f"Topologia atualizada: [bold]{result.topology}[/bold]")
    console.print(f"Átomos da proteína: {result.protein_atoms}")
    console.print(f"Átomos do ligante: {result.ligand_atoms}")


@app.command("solvate-system")
def solvate_system(
    config: Annotated[
        Path,
        typer.Option("--project", "-p", help="Arquivo project.toml do projeto."),
    ] = Path("project.toml"),
    topology_output: Annotated[
        Path,
        typer.Option("--topology-output", help="Arquivo de topologia após solvatação."),
    ] = Path("work/topo/topol_solvated.top"),
    topology_input: Annotated[
        Path,
        typer.Option(
            "--topology-input", help="Topologia usada como base para solvatação."
        ),
    ] = Path("work/topo/topol.top"),
) -> None:
    """Normaliza a topologia e adiciona solvente."""
    loaded = load_config(config)
    config_path = config.expanduser().resolve()
    project_root = config_path.parent
    source_topology = _resolve_project_path(str(topology_input), project_root)
    output_topology = _resolve_project_path(str(topology_output), project_root)

    if not source_topology.is_file():
        raise typer.BadParameter(f"Topologia não encontrada: {source_topology}")
    if output_topology.resolve() == source_topology.resolve():
        raise typer.BadParameter("A topologia de saída deve ser diferente da original.")

    output_topology.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(source_topology, output_topology)
    reset_molecules_section(
        output_topology,
        remove_molecules={
            "SOL",
            loaded.solvent.positive_ion,
            loaded.solvent.negative_ion,
        },
    )
    command = [
        _gmx_command(loaded),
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
    completed = subprocess.run(command, text=True, check=False)
    if completed.returncode != 0:
        raise typer.Exit(code=completed.returncode)


@app.command("genion-system", hidden=True)
def genion_system(
    topology_input: Annotated[Path, typer.Option("--topology-input")],
    topology_output: Annotated[Path, typer.Option("--topology-output")],
    config: Annotated[
        Path,
        typer.Option("--project", "-p", help="Arquivo project.toml do projeto."),
    ] = Path("project.toml"),
) -> None:
    """Add ions while keeping the solvated topology unchanged."""
    loaded = load_config(config)
    config_path = config.expanduser().resolve()
    project_root = config_path.parent
    source_topology = _resolve_project_path(str(topology_input), project_root)
    output_topology = _resolve_project_path(str(topology_output), project_root)
    if not source_topology.is_file():
        raise typer.BadParameter(f"Topologia não encontrada: {source_topology}")
    if output_topology.resolve() == source_topology.resolve():
        raise typer.BadParameter("A topologia de saída deve ser diferente da entrada.")

    output_topology.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(source_topology, output_topology)
    command = [
        _gmx_command(loaded),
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
    completed = subprocess.run(
        command,
        input="SOL\n",
        text=True,
        check=False,
    )
    if completed.returncode != 0:
        raise typer.Exit(code=completed.returncode)


@app.command("analyze")
def analyze(
    config: Annotated[
        Path,
        typer.Option("--project", "-p", help="Arquivo project.toml do projeto."),
    ] = Path("project.toml"),
) -> None:
    """Executa análises principais sobre a trajetória alinhada."""
    loaded = load_config(config)
    config_path = config.expanduser().resolve()

    try:
        results = run_analysis(loaded, project_root=config_path.parent)
    except RuntimeError as error:
        raise typer.BadParameter(str(error)) from error

    for result in results:
        console.print(
            f"Análise concluída: {result.name} -> [bold]{result.output_path}[/bold]"
        )


@app.command("interaction-energy")
def interaction_energy(
    config: Annotated[
        Path,
        typer.Option("--project", "-p", help="Arquivo project.toml do projeto."),
    ] = Path("project.toml"),
) -> None:
    """Calcula energia aproximada de interação receptor-ligante por rerun."""
    loaded = load_config(config)
    config_path = config.expanduser().resolve()

    try:
        results = run_interaction_energy(loaded, project_root=config_path.parent)
    except RuntimeError as error:
        raise typer.BadParameter(str(error)) from error

    for result in results:
        console.print(
            f"Energia de interação concluída: {result.name} -> [bold]{result.output_path}[/bold]"
        )


@app.command("thermodynamics")
def thermodynamics(
    config: Annotated[
        Path,
        typer.Option("--project", "-p", help="Arquivo project.toml do projeto."),
    ] = Path("project.toml"),
) -> None:
    """Extrai energia potencial, temperatura, pressão e densidade."""
    loaded = load_config(config)
    config_path = config.expanduser().resolve()

    try:
        results = run_thermodynamic_analysis(loaded, project_root=config_path.parent)
    except RuntimeError as error:
        raise typer.BadParameter(str(error)) from error

    for result in results:
        console.print(
            f"Propriedade termodinâmica concluída: {result.name} -> "
            f"[bold]{result.output_path}[/bold]"
        )


@app.command("sasa")
def sasa(
    config: Annotated[
        Path,
        typer.Option("--project", "-p", help="Arquivo project.toml do projeto."),
    ] = Path("project.toml"),
) -> None:
    """Calcula SASA e BSA aproximado para receptor-ligante."""
    loaded = load_config(config)
    config_path = config.expanduser().resolve()

    try:
        results = run_sasa_analysis(loaded, project_root=config_path.parent)
    except RuntimeError as error:
        raise typer.BadParameter(str(error)) from error

    for result in results:
        console.print(
            f"SASA concluído: {result.name} -> [bold]{result.output_path}[/bold]"
        )


@app.command("plot-analysis")
def plot_analysis(
    config: Annotated[
        Path,
        typer.Option("--project", "-p", help="Arquivo project.toml do projeto."),
    ] = Path("project.toml"),
) -> None:
    """Gera figuras PNG a partir dos arquivos .xvg de análise."""
    from gmxflow.plots import generate_analysis_plots

    loaded = load_config(config)
    config_path = config.expanduser().resolve()

    results = generate_analysis_plots(loaded, project_root=config_path.parent)
    for result in results:
        console.print(
            f"Figura gerada: {result.name} -> [bold]{result.output_path}[/bold]"
        )


@app.command("report")
def report(
    config: Annotated[
        Path,
        typer.Option("--project", "-p", help="Arquivo project.toml do projeto."),
    ] = Path("project.toml"),
) -> None:
    """Gera relatório consolidado em outputs/."""
    loaded = load_config(config)
    config_path = config.expanduser().resolve()

    result = generate_report(loaded, project_root=config_path.parent)
    console.print(f"Resumo JSON: [bold]{result.summary_json}[/bold]")
    console.print(f"Resumo texto: [bold]{result.summary_txt}[/bold]")
    console.print(f"Relatório HTML: [bold]{result.report_html}[/bold]")


@app.command()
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
            "--strict-inputs", help="Falha se os arquivos PDB de entrada não existirem."
        ),
    ] = False,
    from_step: Annotated[
        str | None,
        typer.Option("--from-step", help="Executa a partir de uma etapa específica."),
    ] = None,
    until: Annotated[
        str | None,
        typer.Option("--until", help="Executa até uma etapa específica, inclusive."),
    ] = None,
) -> None:
    """Executa a pipeline ou mostra o plano detalhado em modo dry-run."""
    config_path = config.expanduser().resolve()
    project = Project.open(config_path)
    loaded = project.config

    try:
        workflow = _compose_cli_pipeline(project, from_step, until)
        validated_steps = workflow.validate()
        if any(not isinstance(step, GromacsCommandStep) for step in validated_steps):
            raise TypeError("A CLI run aceita somente os Steps internos do projeto")
        concrete_steps = tuple(
            step for step in validated_steps if isinstance(step, GromacsCommandStep)
        )
        if strict_inputs:
            required_inputs = [loaded.input.receptor_pdb]
            if loaded.input.ligand_kind != "none":
                required_inputs.append(loaded.input.ligand_pdb)
            if loaded.input.ligand_kind == "small_molecule":
                required_inputs.extend(
                    [loaded.input.ligand_mol2, loaded.input.ligand_str]
                )
            for value in required_inputs:
                path = Path(value).expanduser()
                if not path.is_absolute():
                    path = config_path.parent / path
                if not path.is_file():
                    raise FileNotFoundError(
                        f"Arquivo de entrada não encontrado: {path}"
                    )
    except (FileNotFoundError, ValueError) as error:
        raise typer.BadParameter(str(error)) from error

    if not dry_run and any(
        step.id not in REAL_EXECUTION_STEPS for step in concrete_steps
    ):
        console.print(
            "Há etapas ainda não liberadas para execução real. Use --dry-run para inspecionar o plano."
        )
        raise typer.Exit(code=2)

    if dry_run:
        try:
            report = workflow.run(dry_run=True, state_path=Path("work/state.json"))
        except (FileNotFoundError, RuntimeError, ValueError) as error:
            raise typer.BadParameter(str(error)) from error
        _print_workflow_dry_run(report, concrete_steps)
        return

    total_steps = len(concrete_steps) + 1
    indexes = {step.id: index for index, step in enumerate(concrete_steps, start=1)}

    def print_step_start(step: Step) -> None:
        index = indexes[step.id]
        console.print(
            f"[{index + 1}/{total_steps} {(index / total_steps) * 100:5.1f}%] "
            f"Iniciando: [bold]{step.id}[/bold]"
        )

    def print_step_done(result: WorkflowStepResult) -> None:
        index = indexes[result.step_id]
        status = (
            "ignorada" if result.status is WorkflowStepStatus.SKIPPED else "concluída"
        )
        console.print(
            f"[{index + 1}/{total_steps} {((index + 1) / total_steps) * 100:5.1f}%] "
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
    except (FileNotFoundError, RuntimeError, ValueError) as error:
        raise typer.BadParameter(str(error)) from error


def _compose_cli_pipeline(
    project: Project,
    from_step: str | None,
    until: str | None,
) -> PipelineBuilder:
    """Compose the CLI's default sequence through the public builder methods."""
    step_ids = ["prepare"]
    if project.config.input.ligand_kind == "small_molecule":
        step_ids.extend(["ligand-topology", "protein-topology", "assemble-complex"])
    else:
        step_ids.append("topology")
    step_ids.extend(
        [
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
            "pbc-nojump",
            "pbc-center",
            "fit",
            "analysis",
            "thermodynamics",
        ]
    )
    if project.config.analysis.interaction_energy:
        step_ids.append("interaction-energy")
    if project.config.analysis.sasa:
        step_ids.append("sasa")
    step_ids.extend(["plots", "report"])

    try:
        start = step_ids.index(from_step) if from_step is not None else 0
        end = step_ids.index(until) + 1 if until is not None else len(step_ids)
    except ValueError as error:
        valid = ", ".join(step_ids)
        missing = (
            from_step if from_step is not None and from_step not in step_ids else until
        )
        raise ValueError(
            f"Etapa desconhecida: {missing}. Etapas válidas: {valid}"
        ) from error
    if start >= end:
        raise ValueError(
            "--from-step deve apontar para uma etapa anterior ou igual a --until"
        )

    workflow = project.pipeline
    for step_id in step_ids[start:end]:
        workflow = _PIPELINE_APPENDERS[step_id](workflow)
    return workflow


def _print_workflow_dry_run(
    report: WorkflowExecutionReport,
    steps: tuple[GromacsCommandStep, ...],
) -> None:
    console.print("[bold]DRY-RUN: nenhum comando externo será executado[/bold]")
    by_id = {step.id: step for step in steps}
    for index, result in enumerate(report.results, start=1):
        step_id = result.step_id
        step = by_id[step_id]
        dependencies = ", ".join(sorted(report.dependencies[step_id])) or "-"
        console.print(f"{index}. [bold]{step_id}[/bold] | depende de: {dependencies}")
        console.print(f"   Descrição: {step.name}")
        console.print(f"   Workdir: {step.workdir}")
        console.print(f"   Comando: {' '.join(step.command)}")
        if step.stdin is not None:
            console.print(f"   stdin: {step.stdin!r}")
        console.print("   Entradas: " + (", ".join(map(str, step.input_paths)) or "-"))
        console.print("   Saídas: " + (", ".join(map(str, step.output_paths)) or "-"))


def _resolve_project_path(value: str, project_root: Path) -> Path:
    path = Path(value).expanduser()
    if path.is_absolute():
        return path
    return project_root / path


def _gmx_command(config) -> str:
    if config.mdrun.engine in {"gmx", "gmx_mpi"}:
        return config.mdrun.engine
    return "gmx"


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
