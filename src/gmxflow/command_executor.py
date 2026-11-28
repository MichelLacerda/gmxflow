"""Run one process specification and capture its result."""

from __future__ import annotations

import os
import subprocess
import sys
from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path
from time import perf_counter
from typing import TYPE_CHECKING

from gmxflow.runner import format_command

if TYPE_CHECKING:
    from gmxflow.command import CommandSpec


@dataclass(frozen=True)
class CommandResult:
    """Captured result of one process executed by ``CommandExecutor``."""

    argv: tuple[str, ...]
    returncode: int
    stdout: str
    stderr: str
    elapsed_seconds: float


class CommandExecutionError(RuntimeError):
    """Raised when a process cannot start or exits with a nonzero status."""

    def __init__(self, result: CommandResult) -> None:
        self.result = result
        super().__init__(
            f"Comando {format_command(list(result.argv))} terminou com "
            f"código {result.returncode}"
        )


class CommandExecutor:
    """Synchronous low-level process executor shared by commands and workflows."""

    def run(
        self,
        specification: CommandSpec,
        *,
        default_cwd: Path | None = None,
    ) -> CommandResult:
        command = specification.argv
        command = tuple(_runtime_command(command))

        working_directory = (
            specification.cwd if specification.cwd is not None else default_cwd
        )
        if working_directory is not None and not working_directory.is_absolute():
            working_directory = (default_cwd or Path.cwd()) / working_directory
        command_env = {**os.environ, **specification.env}
        started = perf_counter()
        try:
            completed = subprocess.run(
                command,
                cwd=working_directory,
                env=command_env,
                input=specification.stdin,
                text=True,
                capture_output=True,
                check=False,
            )
        except OSError as error:
            result = CommandResult(
                argv=command,
                returncode=-1,
                stdout="",
                stderr=str(error),
                elapsed_seconds=perf_counter() - started,
            )
            raise CommandExecutionError(result) from error

        result = CommandResult(
            argv=command,
            returncode=completed.returncode,
            stdout=completed.stdout,
            stderr=completed.stderr,
            elapsed_seconds=perf_counter() - started,
        )
        if result.returncode:
            raise CommandExecutionError(result)
        return result


def _runtime_command(command: Sequence[str]) -> Sequence[str]:
    """Use the active interpreter for package-local helper commands."""
    if command[:1] == ("gmxflow",):
        return (
            sys.executable,
            "-c",
            "from gmxflow.cli import app; app()",
            *command[1:],
        )
    if command[:1] == ("python",):
        return (sys.executable, *command[1:])
    return command
