"""Build and inspect process commands without executing them."""

from __future__ import annotations

from abc import ABC, abstractmethod
from collections.abc import Mapping
from dataclasses import dataclass, field, replace
from math import isfinite
from pathlib import Path
from types import MappingProxyType

from gmxflow.command_executor import CommandExecutor, CommandResult


def _argv_token(value: str, *, label: str) -> str:
    if not isinstance(value, str):
        raise TypeError(f"{label} must be a string")
    if "\0" in value:
        raise ValueError(f"{label} cannot contain a NUL character")
    return value


@dataclass(frozen=True)
class CommandSpec:
    """Immutable process description; constructing it has no side effects."""

    argv: tuple[str, ...]
    cwd: Path | None = None
    env: Mapping[str, str] = field(default_factory=dict)
    stdin: str | None = None
    inputs: tuple[Path, ...] = ()
    outputs: tuple[Path, ...] = ()

    def __post_init__(self) -> None:
        if isinstance(self.argv, (str, bytes)):
            raise TypeError("argv must be a sequence of strings, not a string")
        argv = tuple(_argv_token(item, label="argv item") for item in self.argv)
        if not argv or not argv[0].strip():
            raise ValueError("argv must contain a nonempty executable")
        if any(not item for item in argv):
            raise ValueError("argv items cannot be empty")
        if not isinstance(self.env, Mapping):
            raise TypeError("env must be a mapping of strings to strings")
        copied_env: dict[str, str] = {}
        for key, value in self.env.items():
            key = _argv_token(key, label="environment key")
            value = _argv_token(value, label="environment value")
            if not key or "=" in key:
                raise ValueError("environment keys must be nonempty and contain no '='")
            copied_env[key] = value
        if self.stdin is not None and not isinstance(self.stdin, str):
            raise TypeError("stdin must be a string or None")
        if self.stdin is not None and "\0" in self.stdin:
            raise ValueError("stdin cannot contain a NUL character")
        if isinstance(self.inputs, (str, bytes)) or isinstance(
            self.outputs, (str, bytes)
        ):
            raise TypeError("inputs and outputs must be sequences of paths")
        object.__setattr__(self, "argv", argv)
        object.__setattr__(self, "env", MappingProxyType(copied_env))
        object.__setattr__(self, "inputs", tuple(Path(path) for path in self.inputs))
        object.__setattr__(self, "outputs", tuple(Path(path) for path in self.outputs))
        if self.cwd is not None:
            object.__setattr__(self, "cwd", Path(self.cwd))


class Command(ABC):
    """Abstract contract for a buildable, inspectable command."""

    @abstractmethod
    def build(self) -> CommandSpec:
        """Return the immutable process specification."""

    @abstractmethod
    def info(self) -> str:
        """Describe the process without executing it."""

    def run(self, *, executor: CommandExecutor | None = None) -> CommandResult:
        """Execute this command through the shared process executor."""
        specification = self.build()
        process_executor = executor if executor is not None else CommandExecutor()
        return process_executor.run(specification)


@dataclass(frozen=True)
class ProcessCommand(Command):
    """Executable wrapper around a complete immutable process specification."""

    specification: CommandSpec

    def build(self) -> CommandSpec:
        return self.specification

    def info(self) -> str:
        spec = self.specification
        return "\n".join(
            (
                f"argv: {spec.argv}",
                f"cwd: {spec.cwd}",
                f"inputs: {spec.inputs}",
                f"outputs: {spec.outputs}",
            )
        )


@dataclass(frozen=True)
class GromacsCommand(Command):
    """Lazy builder for a GROMACS subcommand using explicit option flags."""

    subcommand: str
    executable: str = "gmx"
    cwd: Path | None = None
    env: Mapping[str, str] = field(default_factory=dict)
    stdin: str | None = None
    _arguments: tuple[str, ...] = ()
    _inputs: tuple[Path, ...] = ()
    _outputs: tuple[Path, ...] = ()
    _flags: frozenset[str] = frozenset()

    def __post_init__(self) -> None:
        _argv_token(self.subcommand, label="subcommand")
        _argv_token(self.executable, label="executable")
        if not self.subcommand.strip() or not self.executable.strip():
            raise ValueError("executable and subcommand must be nonempty")
        # Validate and snapshot mutable caller-owned configuration at construction.
        CommandSpec((self.executable, self.subcommand), self.cwd, self.env, self.stdin)
        object.__setattr__(self, "env", MappingProxyType(dict(self.env)))
        object.__setattr__(
            self,
            "_arguments",
            tuple(_argv_token(item, label="argument") for item in self._arguments),
        )
        object.__setattr__(self, "_inputs", tuple(Path(path) for path in self._inputs))
        object.__setattr__(
            self, "_outputs", tuple(Path(path) for path in self._outputs)
        )
        object.__setattr__(self, "_flags", frozenset(self._flags))
        if self.cwd is not None:
            object.__setattr__(self, "cwd", Path(self.cwd))

    def _with(
        self,
        *,
        arguments: tuple[str, ...] | None = None,
        inputs: tuple[Path, ...] | None = None,
        outputs: tuple[Path, ...] | None = None,
        flags: frozenset[str] | None = None,
    ) -> GromacsCommand:
        return replace(
            self,
            _arguments=self._arguments if arguments is None else arguments,
            _inputs=self._inputs if inputs is None else inputs,
            _outputs=self._outputs if outputs is None else outputs,
            _flags=self._flags if flags is None else flags,
        )

    def option(self, flag: str, value: str | int | float | None) -> GromacsCommand:
        """Append an explicit flag and optional value; duplicate flags fail."""
        flag = _argv_token(flag, label="option flag")
        if not flag.startswith("-") or flag == "-":
            raise ValueError("option flag must be an explicit flag beginning with '-'")
        if flag in self._flags:
            raise ValueError(f"option flag {flag!r} is already set")
        if isinstance(value, bool):
            raise TypeError("option value must be str, int, float, or None; not bool")
        if isinstance(value, float) and not isfinite(value):
            raise ValueError("option float values must be finite")
        values = (
            (flag,)
            if value is None
            else (flag, _argv_token(str(value), label="option value"))
        )
        return self._with(
            arguments=self._arguments + values,
            flags=self._flags | {flag},
        )

    def input(self, flag: str, path: str | Path) -> GromacsCommand:
        return self._path_option(flag, path, output=False)

    def output(self, flag: str, path: str | Path) -> GromacsCommand:
        return self._path_option(flag, path, output=True)

    def _path_option(
        self, flag: str, path: str | Path, *, output: bool
    ) -> GromacsCommand:
        path_value = Path(path)
        updated = self.option(flag, str(path_value))
        if output:
            return updated._with(outputs=self._outputs + (path_value,))
        return updated._with(inputs=self._inputs + (path_value,))

    def build(self) -> CommandSpec:
        return CommandSpec(
            argv=(self.executable, self.subcommand, *self._arguments),
            cwd=self.cwd,
            env=self.env,
            stdin=self.stdin,
            inputs=self._inputs,
            outputs=self._outputs,
        )

    def info(self) -> str:
        spec = self.build()
        lines = [
            f"argv: {spec.argv}",
            f"cwd: {spec.cwd}",
            f"inputs: {spec.inputs}",
            f"outputs: {spec.outputs}",
        ]
        return "\n".join(lines)
