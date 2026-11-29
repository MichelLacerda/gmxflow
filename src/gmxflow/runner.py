from __future__ import annotations

from gmxflow.config import GmxFlowConfig


def gmx_executable(config: GmxFlowConfig) -> str:
    """Return the configured GROMACS command, resolving ``auto`` to ``gmx``."""
    if config.mdrun.engine in {"gmx", "gmx_mpi"}:
        return config.mdrun.engine
    return "gmx"


def format_command(command: list[str]) -> str:
    return " ".join(_quote_arg(arg) for arg in command)


def _quote_arg(arg: str) -> str:
    if not arg:
        return '""'
    if any(char.isspace() for char in arg):
        return f'"{arg}"'
    return arg
