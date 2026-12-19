"""Configuration loading and access.

Every stage of the pipeline is parameterised through a single ``config.yaml``.
Profiles (``workflow/profiles/<name>/config.yaml``) are shallow-merged on top of
the base configuration, which is how ``--profile test`` shrinks the run down to
a handful of simulated genomes.
"""

from __future__ import annotations

import copy
from collections.abc import Mapping
from pathlib import Path
from typing import Any

import yaml

REPO_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_CONFIG_PATH = REPO_ROOT / "config.yaml"


class Config:
    """Read-only, dotted-path view over the merged configuration mapping."""

    def __init__(self, data: Mapping[str, Any]):
        self._data = copy.deepcopy(dict(data))

    def __repr__(self) -> str:  # pragma: no cover - debugging aid
        return f"Config(keys={sorted(self._data)})"

    @property
    def data(self) -> dict[str, Any]:
        return copy.deepcopy(self._data)

    def get(self, path: str, default: Any = None) -> Any:
        """Return ``config['a']['b']`` for ``path='a.b'``, else *default*."""
        node: Any = self._data
        for part in path.split("."):
            if not isinstance(node, Mapping) or part not in node:
                return default
            node = node[part]
        return copy.deepcopy(node) if isinstance(node, dict | list) else node

    def require(self, path: str) -> Any:
        """Like :meth:`get`, but raise when the key is absent."""
        sentinel = object()
        value = self.get(path, sentinel)
        if value is sentinel:
            raise KeyError(f"missing required config key: {path}")
        return value

    @property
    def seed(self) -> int:
        return int(self.get("project.seed", 42))

    @property
    def antibiotic(self) -> str:
        return str(self.require("data.antibiotic"))

    @property
    def results_dir(self) -> Path:
        return _resolve(self.get("report.outdir", "results"))

    @property
    def work_dir(self) -> Path:
        return _resolve(self.get("project.workdir", "work"))

    def stage_dir(self, stage: str) -> Path:
        """Working directory for a pipeline stage, created on demand."""
        path = self.work_dir / stage
        path.mkdir(parents=True, exist_ok=True)
        return path


def _resolve(value: str | Path) -> Path:
    path = Path(value)
    return path if path.is_absolute() else REPO_ROOT / path


def deep_merge(base: Mapping[str, Any], override: Mapping[str, Any]) -> dict[str, Any]:
    """Recursively merge *override* into *base* without mutating either."""
    merged = copy.deepcopy(dict(base))
    for key, value in override.items():
        if (
            key in merged
            and isinstance(merged[key], Mapping)
            and isinstance(value, Mapping)
        ):
            merged[key] = deep_merge(merged[key], value)
        else:
            merged[key] = copy.deepcopy(value)
    return merged


def _read_yaml(path: Path, _seen: tuple[Path, ...] = ()) -> dict[str, Any]:
    """Read a YAML file, resolving an ``extends:`` chain depth-first.

    ``extends`` lets a profile state only what it changes — the test profile is
    a dozen lines on top of the real configuration rather than a second copy of
    it that drifts.
    """
    path = path.resolve()
    if path in _seen:
        chain = " -> ".join(p.name for p in (*_seen, path))
        raise ValueError(f"circular 'extends' in config: {chain}")

    with open(path, encoding="utf-8") as handle:
        data = yaml.safe_load(handle) or {}
    if not isinstance(data, Mapping):
        raise ValueError(f"{path} must contain a YAML mapping")
    data = dict(data)

    parent = data.pop("extends", None)
    if parent is None:
        return data
    parent_path = Path(parent)
    if not parent_path.is_absolute():
        parent_path = path.parent / parent_path
    return deep_merge(_read_yaml(parent_path, (*_seen, path)), data)


def load_config(
    path: str | Path | None = None,
    overrides: Mapping[str, Any] | None = None,
) -> Config:
    """Load a configuration file, its ``extends`` chain, then *overrides*."""
    config_path = Path(path) if path else DEFAULT_CONFIG_PATH
    data = _read_yaml(config_path)
    if overrides:
        data = deep_merge(data, overrides)
    return Config(data)
