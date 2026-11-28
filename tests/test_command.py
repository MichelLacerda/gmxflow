from pathlib import Path
import sys

import pytest

from gmxflow.command import Command, CommandSpec, GromacsCommand
from gmxflow.command_executor import CommandExecutionError


def test_gromacs_command_builds_deterministic_explicit_argv() -> None:
    command = (
        GromacsCommand("grompp")
        .option("-maxwarn", 0)
        .input("-p", "work/topol.top")
        .output("-o", Path("work/run.tpr"))
    )

    spec = command.build()

    assert spec.argv == (
        "gmx",
        "grompp",
        "-maxwarn",
        "0",
        "-p",
        "work/topol.top",
        "-o",
        "work/run.tpr",
    )
    assert spec.inputs == (Path("work/topol.top"),)
    assert spec.outputs == (Path("work/run.tpr"),)


def test_builder_is_immutable_and_rejects_duplicate_flags() -> None:
    original = GromacsCommand("mdrun")
    with_option = original.option("-nt", 2)

    assert original.build().argv == ("gmx", "mdrun")
    assert with_option.build().argv == ("gmx", "mdrun", "-nt", "2")
    with pytest.raises(ValueError, match="already set"):
        with_option.option("-nt", 4)


@pytest.mark.parametrize("value", [True, False])
def test_option_rejects_boolean_values(value: bool) -> None:
    with pytest.raises(TypeError, match="not bool"):
        GromacsCommand("mdrun").option("-nt", value)


@pytest.mark.parametrize("value", [float("nan"), float("inf"), float("-inf")])
def test_option_rejects_non_finite_float_values(value: float) -> None:
    with pytest.raises(ValueError, match="finite"):
        GromacsCommand("mdrun").option("-dt", value)


def test_command_spec_copies_environment_and_is_immutable() -> None:
    env = {"OMP_NUM_THREADS": "2"}
    spec = CommandSpec(("gmx", "mdrun"), env=env)
    env["OMP_NUM_THREADS"] = "8"

    assert spec.env["OMP_NUM_THREADS"] == "2"
    with pytest.raises(TypeError):
        spec.env["OMP_NUM_THREADS"] = "4"  # type: ignore[index]
    with pytest.raises((AttributeError, TypeError)):
        spec.argv += ("-v",)  # type: ignore[misc]


def test_command_spec_preserves_context_and_copies_declared_paths(
    tmp_path: Path,
) -> None:
    inputs = [tmp_path / "input.gro"]
    outputs = [tmp_path / "output.tpr"]
    spec = CommandSpec(
        ("gmx", "grompp"),
        cwd=tmp_path,
        env={"GMXLIB": str(tmp_path / "forcefields")},
        stdin="0\n",
        inputs=inputs,
        outputs=outputs,
    )
    inputs.append(tmp_path / "later.gro")
    outputs.clear()

    assert spec.cwd == tmp_path
    assert spec.env == {"GMXLIB": str(tmp_path / "forcefields")}
    assert spec.stdin == "0\n"
    assert spec.inputs == (tmp_path / "input.gro",)
    assert spec.outputs == (tmp_path / "output.tpr",)


def test_info_inspects_without_execution() -> None:
    description = GromacsCommand("grompp").option("-maxwarn", 0).info()

    assert "argv: ('gmx', 'grompp', '-maxwarn', '0')" in description
    assert "inputs: ()" in description
    assert "outputs: ()" in description


@pytest.mark.parametrize("argv", [(), ("",), ("gmx", 1), ("gmx", "bad\0arg")])
def test_command_spec_rejects_invalid_argv(argv: tuple[object, ...]) -> None:
    with pytest.raises((TypeError, ValueError)):
        CommandSpec(argv)  # type: ignore[arg-type]


def test_command_is_abstract() -> None:
    with pytest.raises(TypeError):
        Command()  # type: ignore[abstract]


def test_command_run_returns_captured_result() -> None:
    class PythonCommand(Command):
        def build(self) -> CommandSpec:
            return CommandSpec((sys.executable, "-c", "print('command output')"))

        def info(self) -> str:
            return "Python command"

    result = PythonCommand().run()

    assert result.returncode == 0
    assert result.stdout == "command output\n"
    assert result.stderr == ""
    assert result.elapsed_seconds >= 0


def test_command_run_raises_with_captured_failure() -> None:
    class PythonCommand(Command):
        def build(self) -> CommandSpec:
            return CommandSpec((sys.executable, "-c", "raise SystemExit(7)"))

        def info(self) -> str:
            return "Failing Python command"

    with pytest.raises(CommandExecutionError) as error:
        PythonCommand().run()

    assert error.value.result.returncode == 7
