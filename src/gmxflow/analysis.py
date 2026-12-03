from __future__ import annotations

import re
import subprocess
from pathlib import Path

from pydantic import BaseModel

from gmxflow.config import GmxFlowConfig
from gmxflow.runner import format_command, gmx_executable


class AnalysisCommandResult(BaseModel):
    name: str
    command: list[str]
    stdout: str
    stderr: str
    returncode: int
    output_path: Path


def run_analysis(
    config: GmxFlowConfig, project_root: Path, force: bool = False
) -> list[AnalysisCommandResult]:
    project_root = project_root.expanduser().resolve()
    work_dir = project_root / "work"
    prod = work_dir / "prod"
    prep = work_dir / "prep"
    analysis = work_dir / "analysis"
    _ensure_analysis_outputs_available(
        _analysis_output_paths(config, analysis), force=force
    )
    analysis.mkdir(parents=True, exist_ok=True)

    gmx = gmx_executable(config)
    if config.input.ligand_kind == "none":
        return _run_protein_only_analysis(gmx, prod, analysis, config)

    index_path = analysis / "lig.ndx"
    catalytic_selection = _catalytic_residue_selection(config)
    results = [
        _create_ligand_index(
            gmx=gmx,
            tpr_path=prod / "md.tpr",
            output_path=index_path,
            ligand_selection=_ligand_selection(config, prep / "complexo.pdb"),
            catalytic_selection=catalytic_selection,
            cwd=analysis,
        )
    ]

    commands = [
        (
            "rmsd_backbone",
            [
                gmx,
                "rms",
                "-s",
                str(prod / "md.tpr"),
                "-f",
                str(prod / "md_fit.xtc"),
                "-n",
                str(index_path),
                "-o",
                str(analysis / "rmsd_backbone.xvg"),
                "-tu",
                "ns",
            ],
            f"{config.analysis.fit_group}\n{config.analysis.fit_group}\n",
            analysis / "rmsd_backbone.xvg",
        ),
        (
            "rmsd_ligante",
            [
                gmx,
                "rms",
                "-s",
                str(prod / "md.tpr"),
                "-f",
                str(prod / "md_fit.xtc"),
                "-n",
                str(index_path),
                "-o",
                str(analysis / "rmsd_ligante.xvg"),
                "-tu",
                "ns",
            ],
            "Ligante\nLigante\n",
            analysis / "rmsd_ligante.xvg",
        ),
        (
            "rmsf_residuos",
            [
                gmx,
                "rmsf",
                "-s",
                str(prod / "md.tpr"),
                "-f",
                str(prod / "md_fit.xtc"),
                "-n",
                str(index_path),
                "-res",
                "-fit",
                "-o",
                str(analysis / "rmsf_residuos.xvg"),
            ],
            f"{config.analysis.fit_group}\n",
            analysis / "rmsf_residuos.xvg",
        ),
        (
            "gyrate",
            [
                gmx,
                "gyrate",
                "-s",
                str(prod / "md.tpr"),
                "-f",
                str(prod / "md_fit.xtc"),
                "-n",
                str(index_path),
                "-o",
                str(analysis / "gyrate.xvg"),
                "-tu",
                "ns",
            ],
            "Protein\n",
            analysis / "gyrate.xvg",
        ),
        (
            "mindist",
            [
                gmx,
                "mindist",
                "-s",
                str(prod / "md.tpr"),
                "-f",
                str(prod / "md_fit.xtc"),
                "-n",
                str(index_path),
                "-od",
                str(analysis / "mindist.xvg"),
                "-on",
                str(analysis / "numcont.xvg"),
                "-d",
                str(config.analysis.contact_cutoff_nm),
                "-tu",
                "ns",
            ],
            "Receptor\nLigante\n",
            analysis / "mindist.xvg",
        ),
        (
            "hbond",
            [
                gmx,
                "hbond",
                "-s",
                str(prod / "md.tpr"),
                "-f",
                str(prod / "md_fit.xtc"),
                "-n",
                str(index_path),
                "-o",
                str(analysis / "hbond.ndx"),
                "-num",
                str(analysis / "hbond.xvg"),
                "-tu",
                "ns",
            ],
            "Receptor\nLigante\n",
            analysis / "hbond.xvg",
        ),
    ]
    if catalytic_selection is not None:
        commands.append(
            (
                "catalytic-triad",
                [
                    gmx,
                    "mindist",
                    "-s",
                    str(prod / "md.tpr"),
                    "-f",
                    str(prod / "md_fit.xtc"),
                    "-n",
                    str(index_path),
                    "-od",
                    str(analysis / "catalytic_distance.xvg"),
                    "-on",
                    str(analysis / "catalytic_occupancy.xvg"),
                    "-d",
                    str(config.analysis.catalytic_distance_cutoff_nm),
                    "-tu",
                    "ns",
                ],
                "Ligante\nTriadeCatalitica\n",
                analysis / "catalytic_distance.xvg",
            )
        )

    for name, command, stdin, output_path in commands:
        results.append(
            _run_analysis_command(name, command, stdin, output_path, analysis)
        )
    return results


def run_thermodynamic_analysis(
    config: GmxFlowConfig, project_root: Path, force: bool = False
) -> list[AnalysisCommandResult]:
    """Extract selected thermodynamic observables from EM, NVT, and NPT energy files."""
    project_root = project_root.expanduser().resolve()
    work_dir = project_root / "work"
    analysis = work_dir / "analysis"
    outputs = tuple(
        analysis / f"{name}.xvg"
        for name in (
            "em_potential",
            "nvt_temperature",
            "npt_pressure",
            "npt_density",
        )
    )
    _ensure_analysis_outputs_available(outputs, force=force)
    analysis.mkdir(parents=True, exist_ok=True)
    gmx = gmx_executable(config)
    requests = (
        ("em", work_dir / "em" / "em.edr", "Potential", "em_potential"),
        ("nvt", work_dir / "nvt" / "nvt.edr", "Temperature", "nvt_temperature"),
        ("npt", work_dir / "npt" / "npt.edr", "Pressure", "npt_pressure"),
        ("npt", work_dir / "npt" / "npt.edr", "Density", "npt_density"),
    )
    results: list[AnalysisCommandResult] = []
    for stage, energy_path, term_name, output_name in requests:
        terms = _energy_terms(gmx=gmx, energy_path=energy_path, cwd=analysis)
        term = next((item for item in terms if item.name.casefold() == term_name.casefold()), None)
        if term is None:
            raise RuntimeError(
                f"O termo de energia '{term_name}' não foi encontrado em {energy_path}."
            )
        output_path = analysis / f"{output_name}.xvg"
        results.append(
            _extract_energy_series(
                gmx=gmx,
                energy_path=energy_path,
                term=term,
                output_path=output_path,
                result_name=f"{stage}-{term_name.casefold()}",
                cwd=analysis,
            )
        )
    return results


def _extract_energy_series(
    gmx: str,
    energy_path: Path,
    term: EnergyTerm,
    output_path: Path,
    result_name: str,
    cwd: Path,
) -> AnalysisCommandResult:
    result = _run_analysis_command(
        result_name,
        [gmx, "energy", "-f", str(energy_path), "-o", str(output_path)],
        f"{term.number}\n\n",
        output_path,
        cwd,
    )
    _convert_xvg_time_ps_to_ns(output_path)
    return result


def _convert_xvg_time_ps_to_ns(path: Path) -> None:
    """GROMACS energy output uses ps; normalize its time axis to the report's ns."""
    lines: list[str] = []
    for line in path.read_text(encoding="utf-8").splitlines():
        if line.startswith("@"):
            lines.append(line.replace("Time (ps)", "Time (ns)"))
        elif line.startswith("#") or not line.strip():
            lines.append(line)
        else:
            columns = line.split()
            columns[0] = f"{float(columns[0]) / 1000.0:.6f}"
            lines.append(" ".join(columns))
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def _run_protein_only_analysis(
    gmx: str,
    prod: Path,
    analysis: Path,
    config: GmxFlowConfig,
) -> list[AnalysisCommandResult]:
    tpr_path = prod / "md.tpr"
    trajectory_path = prod / "md_fit.xtc"
    commands = [
        (
            "rmsd_backbone",
            [
                gmx,
                "rms",
                "-s",
                str(tpr_path),
                "-f",
                str(trajectory_path),
                "-o",
                str(analysis / "rmsd_backbone.xvg"),
                "-tu",
                "ns",
            ],
            f"{config.analysis.fit_group}\n{config.analysis.fit_group}\n",
            analysis / "rmsd_backbone.xvg",
        ),
        (
            "rmsd_reference",
            [
                gmx,
                "rms",
                "-s",
                str(prod.parent / "em" / "em.tpr"),
                "-f",
                str(trajectory_path),
                "-o",
                str(analysis / "rmsd_reference.xvg"),
                "-tu",
                "ns",
            ],
            f"{config.analysis.fit_group}\n{config.analysis.fit_group}\n",
            analysis / "rmsd_reference.xvg",
        ),
        (
            "rmsf_residuos",
            [
                gmx,
                "rmsf",
                "-s",
                str(tpr_path),
                "-f",
                str(trajectory_path),
                "-res",
                "-fit",
                "-o",
                str(analysis / "rmsf_residuos.xvg"),
            ],
            f"{config.analysis.fit_group}\n",
            analysis / "rmsf_residuos.xvg",
        ),
        (
            "gyrate",
            [
                gmx,
                "gyrate",
                "-s",
                str(tpr_path),
                "-f",
                str(trajectory_path),
                "-o",
                str(analysis / "gyrate.xvg"),
                "-tu",
                "ns",
            ],
            "Protein\n",
            analysis / "gyrate.xvg",
        ),
    ]
    return [
        _run_analysis_command(name, command, stdin, output, analysis)
        for name, command, stdin, output in commands
    ]


def run_interaction_energy(
    config: GmxFlowConfig,
    project_root: Path,
    force: bool = False,
) -> list[AnalysisCommandResult]:
    project_root = project_root.expanduser().resolve()
    work_dir = project_root / "work"
    prod = work_dir / "prod"
    topo = work_dir / "topo"
    analysis = work_dir / "analysis"
    outputs = tuple(
        analysis / name
        for name in (
            "interaction.tpr",
            "interaction.edr",
            "interaction.log",
            "interaction_energy.xvg",
        )
    )
    _ensure_analysis_outputs_available(outputs, force=force)
    analysis.mkdir(parents=True, exist_ok=True)

    gmx = gmx_executable(config)
    results: list[AnalysisCommandResult] = []
    results.append(
        _run_analysis_command(
            "interaction-grompp",
            [
                gmx,
                "grompp",
                "-f",
                str(analysis / "rerun.mdp"),
                "-c",
                str(prod / "md.gro"),
                "-p",
                str(topo / "topol_ions.top"),
                "-n",
                str(analysis / "lig.ndx"),
                "-o",
                str(analysis / "interaction.tpr"),
            ],
            "",
            analysis / "interaction.tpr",
            analysis,
        )
    )
    results.append(
        _run_analysis_command(
            "interaction-rerun",
            _interaction_rerun_command(
                config=config,
                gmx=gmx,
                tpr_path=analysis / "interaction.tpr",
                trajectory_path=prod / "md_fit.xtc",
            ),
            "",
            analysis / "interaction.edr",
            analysis,
        )
    )
    selected_terms = _interaction_energy_terms(
        gmx=gmx,
        energy_path=analysis / "interaction.edr",
        cwd=analysis,
    )
    results.append(
        _run_analysis_command(
            "interaction-energy",
            [
                gmx,
                "energy",
                "-f",
                str(analysis / "interaction.edr"),
                "-o",
                str(analysis / "interaction_energy.xvg"),
            ],
            "".join(f"{term.number}\n" for term in selected_terms) + "\n",
            analysis / "interaction_energy.xvg",
            analysis,
        )
    )
    return results


def run_sasa_analysis(
    config: GmxFlowConfig,
    project_root: Path,
    force: bool = False,
) -> list[AnalysisCommandResult]:
    project_root = project_root.expanduser().resolve()
    work_dir = project_root / "work"
    prod = work_dir / "prod"
    analysis = work_dir / "analysis"
    outputs = tuple(
        analysis / name
        for name in (
            "sasa_receptor.xvg",
            "sasa_ligante.xvg",
            "sasa_complexo.xvg",
            "bsa.xvg",
        )
    )
    _ensure_analysis_outputs_available(outputs, force=force)
    analysis.mkdir(parents=True, exist_ok=True)

    gmx = gmx_executable(config)
    commands = [
        (
            "sasa-receptor",
            analysis / "sasa_receptor.xvg",
            'group "Receptor"',
        ),
        (
            "sasa-ligante",
            analysis / "sasa_ligante.xvg",
            'group "Ligante"',
        ),
        (
            "sasa-complexo",
            analysis / "sasa_complexo.xvg",
            'group "Receptor" or group "Ligante"',
        ),
    ]
    results = [
        _run_analysis_command(
            name,
            [
                gmx,
                "sasa",
                "-s",
                str(prod / "md.tpr"),
                "-f",
                str(prod / "md_fit.xtc"),
                "-n",
                str(analysis / "lig.ndx"),
                "-o",
                str(output_path),
                "-surface",
                selection,
                "-output",
                selection,
                "-tu",
                "ns",
            ],
            "",
            output_path,
            analysis,
        )
        for name, output_path, selection in commands
    ]
    _write_bsa_xvg(
        receptor_path=analysis / "sasa_receptor.xvg",
        ligand_path=analysis / "sasa_ligante.xvg",
        complex_path=analysis / "sasa_complexo.xvg",
        output_path=analysis / "bsa.xvg",
    )
    results.append(
        AnalysisCommandResult(
            name="bsa",
            command=["<internal>", "calculate-bsa"],
            stdout="",
            stderr="",
            returncode=0,
            output_path=analysis / "bsa.xvg",
        )
    )
    return results


def _run_analysis_command(
    name: str,
    command: list[str],
    stdin: str,
    output_path: Path,
    cwd: Path,
) -> AnalysisCommandResult:
    completed = subprocess.run(
        command,
        cwd=cwd,
        input=stdin,
        text=True,
        capture_output=True,
        check=False,
    )
    result = AnalysisCommandResult(
        name=name,
        command=command,
        stdout=completed.stdout,
        stderr=completed.stderr,
        returncode=completed.returncode,
        output_path=output_path,
    )
    if completed.returncode != 0:
        raise RuntimeError(
            f"Análise '{name}' falhou com codigo {completed.returncode}: {format_command(command)}\n"
            f"{completed.stderr.strip()}"
        )
    return result


def _analysis_output_paths(config: GmxFlowConfig, analysis: Path) -> tuple[Path, ...]:
    if config.input.ligand_kind == "none":
        names = [
            "rmsd_backbone.xvg",
            "rmsd_reference.xvg",
            "rmsf_residuos.xvg",
            "gyrate.xvg",
        ]
    else:
        names = [
            "lig.ndx",
            "rmsd_backbone.xvg",
            "rmsd_ligante.xvg",
            "rmsf_residuos.xvg",
            "gyrate.xvg",
            "mindist.xvg",
            "numcont.xvg",
            "hbond.xvg",
            "hbond.ndx",
        ]
    if config.analysis.catalytic_residues.strip():
        names.extend(("catalytic_distance.xvg", "catalytic_occupancy.xvg"))
    return tuple(analysis / name for name in names)


def _ensure_analysis_outputs_available(
    outputs: tuple[Path, ...], *, force: bool
) -> None:
    existing = [path for path in outputs if path.exists()]
    if existing and not force:
        paths = "\n".join(f"- {path}" for path in existing)
        raise FileExistsError(
            "Arquivos de análise já existem; nada foi sobrescrito.\n"
            f"{paths}\nUse --force para regenerá-los."
        )


def _write_bsa_xvg(
    receptor_path: Path,
    ligand_path: Path,
    complex_path: Path,
    output_path: Path,
) -> None:
    receptor = _load_xvg_rows(receptor_path)
    ligand = _load_xvg_rows(ligand_path)
    complex_sasa = _load_xvg_rows(complex_path)
    if not receptor or not ligand or not complex_sasa:
        raise RuntimeError("Arquivos SASA ausentes para calcular BSA.")
    if len(receptor) != len(ligand) or len(receptor) != len(complex_sasa):
        raise RuntimeError("Arquivos SASA incompatíveis para calcular BSA.")

    lines = [
        "# BSA aproximado calculado por gmxflow",
        "# BSA = SASA receptor + SASA ligante - SASA complexo",
        '@ title "Buried Surface Area"',
        '@ xaxis label "Time (ns)"',
        '@ yaxis label "Area (nm^2)"',
        "@TYPE xy",
    ]
    for receptor_row, ligand_row, complex_row in zip(
        receptor,
        ligand,
        complex_sasa,
        strict=True,
    ):
        if len(receptor_row) < 2 or len(ligand_row) < 2 or len(complex_row) < 2:
            raise RuntimeError(
                "Arquivos SASA sem colunas suficientes para calcular BSA."
            )
        if receptor_row[0] != ligand_row[0] or receptor_row[0] != complex_row[0]:
            raise RuntimeError("Tempos SASA incompatíveis para calcular BSA.")
        bsa = receptor_row[1] + ligand_row[1] - complex_row[1]
        lines.append(f"{receptor_row[0]:.6f} {bsa:.6f}")
    output_path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def _load_xvg_rows(path: Path) -> list[list[float]]:
    rows: list[list[float]] = []
    for line in path.read_text(encoding="utf-8").splitlines():
        if line.startswith(("#", "@")):
            continue
        try:
            rows.append([float(value) for value in line.split()])
        except ValueError:
            continue
    return rows


class EnergyTerm(BaseModel):
    number: int
    name: str


def _interaction_energy_terms(
    gmx: str, energy_path: Path, cwd: Path
) -> list[EnergyTerm]:
    terms = _energy_terms(gmx=gmx, energy_path=energy_path, cwd=cwd)
    selected = [term for term in terms if _is_receptor_ligand_energy_term(term.name)]
    if not selected:
        raise RuntimeError(
            "Não foi possível detectar termos Coul-SR/LJ-SR entre Receptor e Ligante "
            "em interaction.edr."
        )
    return selected


def _energy_terms(gmx: str, energy_path: Path, cwd: Path) -> list[EnergyTerm]:
    probe = cwd / f"_{energy_path.stem}_energy_probe.xvg"
    completed = subprocess.run(
        [gmx, "energy", "-f", str(energy_path), "-o", str(probe)],
        cwd=cwd,
        input="\n",
        text=True,
        capture_output=True,
        check=False,
    )
    probe.unlink(missing_ok=True)
    output = completed.stdout + "\n" + completed.stderr
    terms = _parse_energy_terms(output)
    if not terms:
        raise RuntimeError(
            f"Não foi possível listar termos de energia em {energy_path}: "
            f"{completed.stderr.strip()}"
        )
    return terms


def _parse_energy_terms(output: str) -> list[EnergyTerm]:
    menu = output.split("Select the terms you want", maxsplit=1)
    if len(menu) == 1:
        return [
            EnergyTerm(number=int(match.group(1)), name=match.group(2))
            for line in output.splitlines()
            if (
                match := re.match(r"^\s*(\d+)\s+(.+?)\s*$", line)
            ) is not None
        ]
    menu_sections = re.split(r"-{5,}", menu[1])
    menu_text = menu_sections[1] if len(menu_sections) > 1 else menu[1]
    return [
        EnergyTerm(number=int(match.group(1)), name=match.group(2))
        for match in re.finditer(
            r"(?<!\S)(\d+)\s+([A-Za-z#][\w#().:+*/-]*)", menu_text
        )
    ]


def _is_receptor_ligand_energy_term(name: str) -> bool:
    normalized = name.replace("_", "-")
    if not normalized.startswith(("Coul-SR:", "LJ-SR:")):
        return False
    return "Receptor-Ligante" in normalized or "Ligante-Receptor" in normalized


def _create_ligand_index(
    gmx: str,
    tpr_path: Path,
    output_path: Path,
    ligand_selection: str,
    catalytic_selection: str | None,
    cwd: Path,
) -> AnalysisCommandResult:
    default = subprocess.run(
        [gmx, "make_ndx", "-f", str(tpr_path), "-o", str(cwd / "_default.ndx")],
        cwd=cwd,
        input="q\n",
        text=True,
        capture_output=True,
        check=False,
    )
    if default.returncode != 0:
        raise RuntimeError(
            f"Análise 'make_index_default' falhou com codigo {default.returncode}\n"
            f"{default.stderr.strip()}"
        )

    default_group_count = _count_index_groups(default.stdout + "\n" + default.stderr)
    (cwd / "_default.ndx").unlink(missing_ok=True)
    ligand_index = default_group_count
    next_index = ligand_index + 1
    stdin_parts = [
        f"{ligand_selection}\n",
        f"name {ligand_index} Ligante\n",
    ]
    if catalytic_selection is not None:
        catalytic_index = next_index
        next_index += 1
        stdin_parts.extend(
            [
                f"{catalytic_selection}\n",
                f"name {catalytic_index} TriadeCatalitica\n",
            ]
        )
    receptor_index = next_index
    stdin_parts.extend(
        [
            f"1 & ! {ligand_index}\n",
            f"name {receptor_index} Receptor\n",
            "q\n",
        ]
    )
    stdin = "".join(stdin_parts)
    command = [gmx, "make_ndx", "-f", str(tpr_path), "-o", str(output_path)]
    return _run_analysis_command(
        "ligand_index",
        command,
        stdin,
        output_path,
        cwd,
    )


def _count_index_groups(output: str) -> int:
    group_numbers = {
        int(match.group(1))
        for line in output.splitlines()
        if (match := re.match(r"^\s*(\d+)\s+\S+", line))
    }
    if not group_numbers:
        raise RuntimeError("Não foi possível detectar grupos padrão do GROMACS.")
    return max(group_numbers) + 1


def _ligand_selection(config: GmxFlowConfig, complex_pdb: Path) -> str:
    if config.input.ligand_kind == "small_molecule":
        resname = config.input.ligand_resname.strip()
        if not resname:
            raise RuntimeError("input.ligand_resname deve ser informado para análise.")
        return f"r {resname}"

    first_residue, last_residue = _ligand_residue_range(
        complex_pdb, chain=config.analysis.ligand_chain
    )
    return f"r {first_residue}-{last_residue}"


def _catalytic_residue_selection(config: GmxFlowConfig) -> str | None:
    raw = config.analysis.catalytic_residues.strip()
    if not raw:
        return None

    residues: list[str] = []
    for token in re.split(r"[,;\s]+", raw):
        if not token:
            continue
        match = re.search(r"\d+", token)
        if match is None:
            raise RuntimeError(
                "analysis.catalytic_residues deve conter números de resíduos, "
                f"mas recebeu: {token}"
            )
        residues.append(match.group(0))

    if not residues:
        return None
    return " | ".join(f"r {residue}" for residue in residues)


def _ligand_residue_range(complex_pdb: Path, chain: str) -> tuple[int, int]:
    residues: list[int] = []
    for line in complex_pdb.read_text(encoding="utf-8").splitlines():
        if line.startswith(("ATOM", "HETATM")) and line[21:22] == chain:
            residues.append(int(line[22:26]))
    if not residues:
        raise RuntimeError(
            f"Não foi possível detectar resíduos do ligante na cadeia {chain}: {complex_pdb}"
        )
    return min(residues), max(residues)


def _interaction_rerun_command(
    config: GmxFlowConfig,
    gmx: str,
    tpr_path: Path,
    trajectory_path: Path,
) -> list[str]:
    command = [
        gmx,
        "mdrun",
        "-s",
        str(tpr_path),
        "-rerun",
        str(trajectory_path),
        "-deffnm",
        "interaction",
    ]
    if gmx != "gmx_mpi":
        command.extend(["-ntmpi", "1"])
    command.extend(["-ntomp", str(config.mdrun.ntomp), "-nb", "cpu"])
    if config.mdrun.pin != "auto":
        command.extend(["-pin", config.mdrun.pin])
    return command
