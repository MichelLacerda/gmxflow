import json
from pathlib import Path

import pytest

from gmxflow.config import default_config
from gmxflow.executor import (
    WorkflowExecutionReport,
    WorkflowStepResult,
    WorkflowStepStatus,
)
from gmxflow.project import (
    Project,
    available_templates,
    create_project,
    render_template,
)
from gmxflow.pipeline import Artifact, RunContext


def test_available_templates_contains_mdp_templates() -> None:
    templates = set(available_templates())

    assert {
        "ions.mdp.j2",
        "em.mdp.j2",
        "nvt.mdp.j2",
        "npt.mdp.j2",
        "md.mdp.j2",
        "rerun.mdp.j2",
    }.issubset(templates)


def test_domain_project_open_loads_config_and_resolves_root(tmp_path: Path) -> None:
    config_path = tmp_path / "project.toml"
    config_path.write_text('[project]\nname = "domain-test"\n', encoding="utf-8")

    project = Project.open(config_path)

    assert project.config.project.name == "domain-test"
    assert project.config_path == config_path.resolve()
    assert project.root == tmp_path.resolve()


def test_domain_project_create_returns_an_open_project_with_notebook(
    tmp_path: Path,
) -> None:
    project = Project.create("created-domain", tmp_path, ligand_kind="none")

    assert project.config_path == (tmp_path / "created-domain" / "project.toml")
    assert (project.root / "project.ipynb").is_file()
    assert (project.root / "pipeline.py").is_file()
    assert project.config.input.ligand_kind == "none"


def test_project_load_pipeline_uses_declared_file(tmp_path: Path) -> None:
    project = Project.create("declared-pipeline", tmp_path, ligand_kind="none")

    workflow = project.load_pipeline()

    assert [step.id for step in workflow.validate()][:3] == [
        "prepare",
        "topology",
        "box",
    ]


def test_project_load_pipeline_reports_missing_declaration_file(tmp_path: Path) -> None:
    project = Project.create("missing-pipeline", tmp_path, ligand_kind="none")
    project.config.pipeline.file = "missing.py"

    with pytest.raises(FileNotFoundError, match="pipeline não encontrado"):
        project.load_pipeline()


def test_project_notebook_helpers_delegate_to_display_functions(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    project = Project.open(
        create_project("notebook-helpers", tmp_path) / "project.toml"
    )
    shown_reports: list[tuple[Path, object]] = []
    edited_projects: list[Project] = []
    shown_executions: list[tuple[object, ...]] = []
    monkeypatch.setattr(
        "gmxflow.notebook.show_report",
        lambda root, config: shown_reports.append((root, config)),
    )
    monkeypatch.setattr(
        "gmxflow.notebook_config.edit_project_config", edited_projects.append
    )
    monkeypatch.setattr("gmxflow.notebook.show_execution", shown_executions.append)
    step_result = WorkflowStepResult(
        step_id="prepare",
        status=WorkflowStepStatus.SUCCEEDED,
        log_path=project.root / "work" / "logs" / "prepare.log",
    )
    execution_report = WorkflowExecutionReport(
        results=(step_result,), artifact_paths={}
    )

    project.show_report()
    project.edit_config()
    project.show_execution(execution_report)

    assert shown_reports == [(project.root, project.config)]
    assert edited_projects == [project]
    assert shown_executions == [(step_result,)]


def test_project_clean_preserves_inputs_outputs_and_templates(tmp_path: Path) -> None:
    project_dir = create_project("clean-domain", tmp_path)
    project = Project.open(project_dir / "project.toml")
    input_file = project_dir / "inputs" / "receptor.pdb"
    input_file.write_text("ATOM\n", encoding="utf-8")
    report = project_dir / "outputs" / "report.html"
    report.write_text("<html></html>", encoding="utf-8")
    artifact = project_dir / "work" / "ligand" / "ligand.itp"
    artifact.parent.mkdir(parents=True, exist_ok=True)
    artifact.write_text("; generated\n", encoding="utf-8")
    template = project_dir / "work" / "prod" / "md.mdp"
    template.parent.mkdir(parents=True, exist_ok=True)
    template.write_text("nsteps = 10\n", encoding="utf-8")

    result = project.clean()

    assert artifact in result.removed_paths
    assert not artifact.exists()
    assert template in result.preserved_paths
    assert template.is_file()
    assert input_file.is_file()
    assert report.is_file()
    assert project.config_path.is_file()


def test_pipeline_chaining_is_lazy_ordered_and_immutable(
    tmp_path: Path, monkeypatch
) -> None:
    config_path = tmp_path / "project.toml"
    config_path.write_text('[project]\nname = "lazy"\n', encoding="utf-8")
    project = Project.open(config_path)
    original = project.pipeline
    events: list[str] = []
    monkeypatch.setattr(
        "gmxflow.pipeline.resolve_forcefield",
        lambda *a, **k: events.append("forcefield"),
    )
    monkeypatch.setattr(
        Path,
        "resolve",
        lambda self, *a, **k: (_ for _ in ()).throw(AssertionError("resolve")),
    )

    workflow = original.prepare().topology().solvate()
    info = workflow.info()

    assert [step["id"] for step in info["steps"]] == ["prepare", "topology", "solvate"]
    assert all("inputs" not in step and "outputs" not in step for step in info["steps"])
    assert original.info()["steps"] == []
    assert events == []


def test_pipeline_prepare_validates_configured_receptor_as_external_input(
    tmp_path: Path, monkeypatch
) -> None:
    config_path = tmp_path / "project.toml"
    config_path.write_text(
        '[project]\nname = "external-input"\n\n[input]\nreceptor_pdb = "inputs/receptor.pdb"\n',
        encoding="utf-8",
    )
    project = Project.open(config_path)
    monkeypatch.setattr(
        "gmxflow.pipeline.GromacsCommandStep.run",
        lambda *args, **kwargs: (_ for _ in ()).throw(AssertionError("execution")),
    )

    steps = project.pipeline.prepare().validate()

    assert [step.id for step in steps] == ["prepare"]
    assert str((tmp_path / "inputs/receptor.pdb").resolve()) in {
        artifact.key for artifact in steps[0].inputs
    }


def test_pipeline_commands_builds_inspectable_process_plan(tmp_path: Path) -> None:
    project = Project.open(create_project("command-plan", tmp_path) / "project.toml")

    plan = project.pipeline.prepare().commands()

    assert len(plan) == 1
    assert plan[0]["step"] == "prepare"
    assert "prepare-complex" in plan[0]["command"]
    assert "argv:" in plan[0]["command"]


def test_pipeline_requires_explicit_custom_external_input(tmp_path: Path) -> None:
    project = Project.open(create_project("custom-external", tmp_path) / "project.toml")
    artifact = Artifact("external.gro", "gro")

    class Consumer:
        def __init__(self):
            self.id, self.name = "consume", "Consume"
            self.inputs, self.outputs = (artifact,), ()
            self.version, self.state = "1", {}

        def run(self, context):
            pass

    with pytest.raises(ValueError, match="sem origem"):
        project.pipeline.then(Consumer).validate()
    steps = project.pipeline.external_input(artifact).then(Consumer).validate()
    assert [step.id for step in steps] == ["consume"]


def test_custom_step_without_parallel_attribute_validates(tmp_path: Path) -> None:
    project = Project.open(
        create_project("custom-no-parallel", tmp_path) / "project.toml"
    )
    artifact = Artifact("external.gro", "gro")

    class Consumer:
        def __init__(self):
            self.id, self.name = "consume", "Consume"
            self.inputs, self.outputs = (artifact,), ()
            self.version, self.state = "1", {}

        def run(self, context):
            pass

    steps = project.pipeline.external_input(artifact).then(Consumer).validate()

    assert [step.id for step in steps] == ["consume"]


def test_pipeline_run_executes_custom_step_with_artifact_paths(tmp_path: Path) -> None:
    project = Project.open(create_project("custom-run", tmp_path) / "project.toml")
    source = Artifact("external-source", "txt")
    output = Artifact("custom-output", "txt")
    source_path = tmp_path / "input.txt"
    output_path = tmp_path / "result.txt"
    source_path.write_text("input\n", encoding="utf-8")

    class CopyStep:
        def __init__(self) -> None:
            self.id, self.name = "copy", "Copy"
            self.inputs, self.outputs = (source,), (output,)
            self.version, self.state = "1", {}

        def run(self, context: RunContext) -> None:
            context.output_path(output).write_text(
                context.input_path(source).read_text(encoding="utf-8"),
                encoding="utf-8",
            )

    report = (
        project.pipeline.external_input(source)
        .then(CopyStep)
        .run(artifact_paths={source.key: source_path, output.key: output_path})
    )

    assert report.succeeded
    assert output_path.read_text(encoding="utf-8") == "input\n"


def test_pipeline_dry_run_does_not_create_workspace_templates(tmp_path: Path) -> None:
    project = Project.open(create_project("dry-run", tmp_path) / "project.toml")

    report = project.pipeline.prepare().run(dry_run=True)

    assert report.dry_run
    assert report.succeeded
    assert not (project.root / "work" / "state.json").exists()
    assert not (project.root / "work" / "logs" / "00_workspace.log").exists()


def test_gromacs_step_requires_configured_force_field_before_workspace_setup(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    project = Project.open(
        create_project("missing-force-field", tmp_path) / "project.toml"
    )
    for configured_input in (
        project.config.input.receptor_pdb,
        project.config.input.ligand_pdb,
    ):
        input_path = project.root / configured_input
        input_path.parent.mkdir(parents=True, exist_ok=True)
        input_path.write_text("ATOM\n", encoding="utf-8")
    monkeypatch.setattr("gmxflow.pipeline.shutil.which", lambda _: "/usr/bin/gmx")
    monkeypatch.setattr(
        "gmxflow.pipeline.resolve_forcefield", lambda *args, **kwargs: None
    )

    with pytest.raises(FileNotFoundError, match="Force field"):
        project.pipeline.prepare().topology().run()

    assert not (project.root / "work" / "logs" / "00_workspace.log").exists()


def test_pipeline_run_creates_workspace_templates_before_checking_inputs(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    project = Project.open(create_project("clean-workspace", tmp_path) / "project.toml")
    monkeypatch.setattr(
        "gmxflow.pipeline.WorkflowDeclaration._validate_gromacs_requirements",
        lambda _: None,
    )

    with pytest.raises(FileNotFoundError, match="Arquivo de entrada não encontrado"):
        project.pipeline.prepare().run()

    assert (project.root / "work" / "box" / "ions.mdp").is_file()
    assert (project.root / "work" / "logs" / "00_workspace.log").is_file()


def test_custom_step_summaries_use_class_identity_without_instantiation(
    tmp_path: Path,
) -> None:
    project = Project.open(create_project("custom-summary", tmp_path) / "project.toml")
    calls: list[str] = []

    class First:
        def __init__(self):
            calls.append("first")

    class Second:
        id = "declared-id"
        name = "Declared name"

        def __init__(self):
            calls.append("second")

    info = project.pipeline.then(First).then(Second).info()
    assert info["steps"] == [
        {"id": "First", "name": "First"},
        {"id": "declared-id", "name": "Declared name"},
    ]
    assert calls == []


def test_pipeline_then_checks_constructor_and_materialized_step_contract(
    tmp_path: Path,
) -> None:
    project_dir = tmp_path / "custom"
    project_dir.mkdir()
    config_path = project_dir / "project.toml"
    config_path.write_text('[project]\nname = "custom"\n', encoding="utf-8")
    project = Project.open(config_path)

    class Custom:
        def __init__(self, required: int):
            self.id, self.name = "custom", "Custom"
            self.inputs, self.outputs = (Artifact("missing", "gro"),), ()
            self.parallel, self.version, self.state = False, "1", {}

        def run(self, context):
            pass

    with pytest.raises(TypeError):
        project.pipeline.then(Custom)
    with pytest.raises(TypeError):
        project.pipeline.then(object(), 1)
    workflow = project.pipeline.then(Custom, 1)
    with pytest.raises(ValueError, match="sem origem"):
        workflow.validate()

    class Producer(Custom):
        def __init__(self):
            self.id, self.name = "producer", "Producer"
            self.inputs, self.outputs = (), (Artifact("shared", "gro"),)
            self.parallel, self.version, self.state = False, "1", {}

        def run(self, context):
            pass

    class WrongConsumer(Custom):
        def __init__(self):
            self.id, self.name = "consumer", "Consumer"
            self.inputs, self.outputs = (Artifact("shared", "top"),), ()
            self.parallel, self.version, self.state = False, "1", {}

        def run(self, context):
            pass

    with pytest.raises(ValueError, match="Tipo incompatível"):
        project.pipeline.then(Producer).then(WrongConsumer).validate()

    class Bad:
        pass

    with pytest.raises((ValueError, AttributeError, TypeError)):
        project.pipeline.then(Bad).validate()


@pytest.mark.parametrize(
    "notebook_path",
    [
        Path("examples/smoke_peptide_complex/project.ipynb"),
        Path("examples/protein_ligand_complex/project.ipynb"),
        Path("examples/lysozyme_in_water/project.ipynb"),
    ],
)
def test_example_notebooks_use_the_public_project_pipeline(notebook_path: Path) -> None:
    repository = Path(__file__).resolve().parents[1]
    path = repository / notebook_path
    notebook = json.loads(path.read_text(encoding="utf-8"))
    code = "\n".join(
        "".join(cell["source"])
        for cell in notebook["cells"]
        if cell["cell_type"] == "code"
    )

    compile(code, str(path), "exec")
    assert "from gmxflow.project import Project" in code
    assert "project.load_pipeline()" in code
    assert "project.pipeline.prepare()" not in code
    assert "workflow.run()" in code
    assert "run_workflow(" not in code
    assert "project.steps()" not in code


def test_render_md_template_uses_computed_production_steps() -> None:
    rendered = render_template("md.mdp.j2", default_config("template_test"))

    assert "nsteps          = 50000000" in rendered
    assert "dt              = 0.002" in rendered


def test_create_project_writes_expected_files(tmp_path: Path) -> None:
    project_dir = create_project(
        name="mastoparan_dm",
        destination=tmp_path,
        receptor="inputs/receptor_ph82.pdb",
        ligand="inputs/ligante_ph82.pdb",
    )

    assert project_dir == tmp_path / "mastoparan_dm"
    assert (project_dir / "project.toml").is_file()
    assert (project_dir / "pipeline.py").is_file()
    assert not (project_dir / "config.toml").exists()
    notebook_path = project_dir / "project.ipynb"
    assert notebook_path.is_file()
    notebook = json.loads(notebook_path.read_text(encoding="utf-8"))
    notebook_code = "\n".join(
        "".join(cell["source"])
        for cell in notebook["cells"]
        if cell["cell_type"] == "code"
    )
    compile(notebook_code, str(notebook_path), "exec")
    assert 'Project.open("project.toml")' in notebook_code
    assert "project.edit_config()" in notebook_code
    assert "project.load_pipeline()" in notebook_code
    assert "project.pipeline.prepare()" not in notebook_code
    assert " | " not in notebook_code
    assert "project.workflow()" not in notebook_code
    assert "execution_report = workflow.run()" in notebook_code
    assert "project.show_execution(execution_report)" in notebook_code
    assert "project.show_report()" in notebook_code
    assert all(not cell.get("outputs") for cell in notebook["cells"])
    assert (project_dir / "README.md").is_file()
    assert (project_dir / ".gitignore").is_file()
    assert not (project_dir / "templates").exists()
    assert (project_dir / "work" / "box" / "ions.mdp").is_file()
    assert (project_dir / "work" / "em" / "em.mdp").is_file()
    assert (project_dir / "work" / "nvt" / "nvt.mdp").is_file()
    assert (project_dir / "work" / "npt" / "npt.mdp").is_file()
    assert (project_dir / "work" / "prod" / "md.mdp").is_file()
    assert (project_dir / "inputs" / ".gitkeep").is_file()
    assert not (project_dir / "work" / ".gitkeep").exists()
    assert not (project_dir / "outputs" / ".gitkeep").exists()

    config_text = (project_dir / "project.toml").read_text(encoding="utf-8")
    assert 'file = "pipeline.py"' in config_text
    assert 'name = "mastoparan_dm"' in config_text
    assert 'description = "Simulação de dinâmica molecular com GROMACS"' in config_text
    assert "# [paths]" in config_text
    assert 'receptor_pdb = "inputs/receptor_ph82.pdb"' in config_text
    assert 'ligand_pdb = "inputs/ligante_ph82.pdb"' in config_text
    assert "[plots]" in config_text
    assert 'ligand_color = "#C2185B"' in config_text

    readme_text = (project_dir / "README.md").read_text(encoding="utf-8")
    assert "## Como usar" in readme_text
    assert "## Configuração" in readme_text
    assert "project.show_report()" in readme_text
    assert "project.load_pipeline()" in readme_text
    assert "workflow.run()" in readme_text
    assert "outputs/report.html" in readme_text
    assert "gmxflow prepare-complex --project project.toml" in readme_text
    assert "gmxflow run --project project.toml --until prepare" in readme_text
    assert "pipeline.py" in readme_text
    assert "gmxflow clean --project project.toml" in readme_text
    assert "gmxflow render-templates --project project.toml" in readme_text
    assert "gmxflow report --project project.toml" in readme_text
    assert (
        "gmxflow startproject novo_projeto --ligand-kind small_molecule --profile smoke --gpu off"
        in readme_text
    )
    assert "gmxflow prepare-ligand --project project.toml" in readme_text
    assert "sudo apt install openbabel" in readme_text
    assert "obabel inputs/ligand.pdb -O inputs/ligand.mol2" in readme_text
    assert "valida a lista de átomos entre `.mol2` e `.str`" in readme_text
    assert "work/logs/00_workspace.log" in readme_text
    assert "`work/`, `outputs/`, caches Python" in readme_text
    assert 'ligand_kind = "small_molecule"' in readme_text
    assert "### `[simulation]`" in readme_text
    assert "### `[plots]`" in readme_text
    assert "vermelho cereja" in readme_text
    assert "50.000.000" in readme_text
    assert 'profile = "smoke"' in readme_text

    gitignore_text = (project_dir / ".gitignore").read_text(encoding="utf-8")
    assert "work/" in gitignore_text
    assert "!work/.gitkeep" not in gitignore_text
    assert "outputs/" in gitignore_text
    assert "!outputs/.gitkeep" not in gitignore_text


def test_create_project_accepts_initial_pipeline_options(tmp_path: Path) -> None:
    project_dir = create_project(
        name="benzamidine",
        destination=tmp_path,
        ligand_kind="small_molecule",
        gpu="off",
        profile="smoke",
    )

    config_text = (project_dir / "project.toml").read_text(encoding="utf-8")
    assert 'ligand_kind = "small_molecule"' in config_text
    assert 'gpu = "off"' in config_text
    assert 'profile = "smoke"' in config_text
    assert "nsteps          = 10" in (
        project_dir / "work" / "prod" / "md.mdp"
    ).read_text(encoding="utf-8")


def test_create_project_supports_protein_without_ligand(tmp_path: Path) -> None:
    project_dir = create_project(
        name="lysozyme",
        destination=tmp_path,
        receptor="inputs/1AKI_clean.pdb",
        ligand_kind="none",
    )

    config_text = (project_dir / "project.toml").read_text(encoding="utf-8")
    assert 'receptor_pdb = "inputs/1AKI_clean.pdb"' in config_text
    assert 'ligand_pdb = ""' in config_text
    assert 'ligand_kind = "none"' in config_text


def test_create_project_rejects_invalid_initial_pipeline_options(
    tmp_path: Path,
) -> None:
    with pytest.raises(ValueError, match="ligand_kind inválido"):
        create_project(name="invalid", destination=tmp_path, ligand_kind="drug")


def test_create_project_refuses_existing_directory_without_force(
    tmp_path: Path,
) -> None:
    create_project(name="existing", destination=tmp_path)

    with pytest.raises(FileExistsError):
        create_project(name="existing", destination=tmp_path)
