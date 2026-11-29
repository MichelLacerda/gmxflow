from __future__ import annotations

import shutil
from pathlib import Path

from pydantic import BaseModel

from gmxflow.config import GmxFlowConfig
from gmxflow.project import render_template


class RenderedTemplate(BaseModel):
    template_name: str
    output_path: Path


class WorkspaceSetup(BaseModel):
    work_root: Path
    directories: list[Path]
    rendered_templates: list[RenderedTemplate]
    existing_templates: list[Path]


class CleanResult(BaseModel):
    work_root: Path
    removed_paths: list[Path]
    preserved_paths: list[Path]
    directories: list[Path]


WORK_DIRS = (
    "prep",
    "ligand",
    "topo",
    "box",
    "em",
    "nvt",
    "npt",
    "prod",
    "analysis",
    "logs",
)

TEMPLATE_TARGETS = {
    "ions.mdp.j2": Path("box") / "ions.mdp",
    "em.mdp.j2": Path("em") / "em.mdp",
    "nvt.mdp.j2": Path("nvt") / "nvt.mdp",
    "npt.mdp.j2": Path("npt") / "npt.mdp",
    "md.mdp.j2": Path("prod") / "md.mdp",
    "rerun.mdp.j2": Path("analysis") / "rerun.mdp",
}


def prepare_workspace(
    config: GmxFlowConfig,
    project_root: Path,
    force: bool = False,
) -> list[RenderedTemplate]:
    _ensure_work_dirs(project_root)
    return render_templates(config=config, project_root=project_root, force=force)


def ensure_workspace(config: GmxFlowConfig, project_root: Path) -> WorkspaceSetup:
    work_root = project_root / "work"
    directories: list[Path] = []
    rendered: list[RenderedTemplate] = []
    existing: list[Path] = []

    for path in _ensure_work_dirs(project_root):
        directories.append(path)

    for template_name, relative_output in TEMPLATE_TARGETS.items():
        output_path = work_root / relative_output
        output_path.parent.mkdir(parents=True, exist_ok=True)
        if output_path.exists():
            existing.append(output_path)
            continue
        output_path.write_text(render_template(template_name, config), encoding="utf-8")
        rendered.append(
            RenderedTemplate(template_name=template_name, output_path=output_path)
        )

    return WorkspaceSetup(
        work_root=work_root,
        directories=directories,
        rendered_templates=rendered,
        existing_templates=existing,
    )


def clean_workspace(
    project_root: Path,
    remove_templates: bool = False,
    all_work: bool = False,
) -> CleanResult:
    work_root = project_root / "work"
    removed: list[Path] = []
    preserved: list[Path] = []

    if all_work:
        if work_root.exists() or work_root.is_symlink():
            _remove_path(work_root)
            removed.append(work_root)
        directories = _ensure_work_dirs(project_root)
        return CleanResult(
            work_root=work_root,
            removed_paths=removed,
            preserved_paths=preserved,
            directories=directories,
        )

    template_paths = _template_output_paths(project_root)
    if work_root.is_symlink() or (work_root.exists() and not work_root.is_dir()):
        _remove_path(work_root)
        removed.append(work_root)
    elif work_root.is_dir():
        for entry in work_root.iterdir():
            if entry.name in WORK_DIRS and entry.is_dir() and not entry.is_symlink():
                for child in entry.iterdir():
                    if child in template_paths and not remove_templates:
                        preserved.append(child)
                        continue
                    _remove_path(child)
                    removed.append(child)
                continue
            _remove_path(entry)
            removed.append(entry)

    directories = _ensure_work_dirs(project_root)
    return CleanResult(
        work_root=work_root,
        removed_paths=removed,
        preserved_paths=preserved,
        directories=directories,
    )


def render_templates(
    config: GmxFlowConfig,
    project_root: Path,
    force: bool = False,
) -> list[RenderedTemplate]:
    work_root = project_root / "work"
    targets = [
        (template_name, work_root / relative_output)
        for template_name, relative_output in TEMPLATE_TARGETS.items()
    ]
    existing = [output_path for _, output_path in targets if output_path.exists()]
    if existing and not force:
        paths = "\n".join(f"- {path}" for path in existing)
        raise FileExistsError(
            "Templates já renderizados; nenhum arquivo foi alterado.\n"
            f"{paths}\nUse --force para regenerá-los."
        )

    rendered: list[RenderedTemplate] = []
    for template_name, output_path in targets:
        output_path.parent.mkdir(parents=True, exist_ok=True)
        output_path.write_text(render_template(template_name, config), encoding="utf-8")
        rendered.append(
            RenderedTemplate(template_name=template_name, output_path=output_path)
        )

    return rendered


def _ensure_work_dirs(project_root: Path) -> list[Path]:
    work_root = project_root / "work"
    directories: list[Path] = []
    for directory in WORK_DIRS:
        path = work_root / directory
        path.mkdir(parents=True, exist_ok=True)
        directories.append(path)
    return directories


def _template_output_paths(project_root: Path) -> set[Path]:
    work_root = project_root / "work"
    return {
        work_root / relative_output for relative_output in TEMPLATE_TARGETS.values()
    }


def _remove_path(path: Path) -> None:
    if path.is_symlink():
        path.unlink()
        return
    if path.is_dir():
        shutil.rmtree(path)
        return
    path.unlink()
