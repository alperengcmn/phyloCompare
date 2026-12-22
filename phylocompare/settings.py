"""Analysis settings: packaged defaults, then a YAML file, then command-line options."""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import asdict, dataclass, fields
from importlib import resources
from pathlib import Path
from typing import Any

import yaml

from phylocompare.errors import ConfigError

METRICS = ("rf", "nrf", "wrf", "bsd")
FORMATS = ("html", "markdown", "json")

_CHOICES = {
    "mode": ("unrooted", "rooted"),
    "metric": METRICS,
    "taxa": ("strict", "intersection"),
    "missing_lengths": ("unavailable", "zero"),
    "length_scaling": ("none", "total"),
    "linkage": ("average", "complete", "single"),
}


@dataclass(frozen=True)
class Settings:
    mode: str
    metric: str
    taxa: str
    outgroup: tuple[str, ...]
    assume_rooted: bool
    missing_lengths: str
    length_scaling: str
    formats: tuple[str, ...]
    linkage: str
    cluster_threshold: float
    dpi: int

    def to_dict(self) -> dict[str, Any]:
        data = asdict(self)
        data["outgroup"], data["formats"] = list(self.outgroup), list(self.formats)
        return data


def _load_yaml(text: str, origin: str) -> dict[str, Any]:
    try:
        data = yaml.safe_load(text)
    except yaml.YAMLError as exc:
        raise ConfigError(f"{origin}: invalid YAML: {exc}") from exc
    if data is None:
        return {}
    if not isinstance(data, dict):
        raise ConfigError(f"{origin}: expected key: value pairs at the top level")
    return data


def _string_list(key: str, value: Any) -> tuple[str, ...]:
    items = value.split(",") if isinstance(value, str) else value
    if not isinstance(items, (list, tuple)):
        raise ConfigError(f"'{key}' must be a list")
    return tuple(s for s in (str(i).strip() for i in items) if s)


def _build(data: dict[str, Any]) -> Settings:
    for key, allowed in _CHOICES.items():
        if data[key] not in allowed:
            raise ConfigError(f"'{key}' must be one of {', '.join(allowed)}; got '{data[key]}'")
    formats = _string_list("formats", data["formats"])
    unknown = sorted(set(formats) - {*FORMATS, "all"})
    if unknown or not formats:
        raise ConfigError(
            f"'formats' accepts all, {', '.join(FORMATS)}; got '{', '.join(unknown)}'"
        )
    if "all" in formats:
        formats = FORMATS
    if not isinstance(data["assume_rooted"], bool):
        raise ConfigError("'assume_rooted' must be true or false")
    threshold, dpi = data["cluster_threshold"], data["dpi"]
    if isinstance(threshold, bool) or not isinstance(threshold, (int, float)):
        raise ConfigError("'cluster_threshold' must be a number")
    if not 0 <= threshold <= 1:
        raise ConfigError("'cluster_threshold' must lie between 0 and 1")
    if isinstance(dpi, bool) or not isinstance(dpi, int) or not 50 <= dpi <= 1200:
        raise ConfigError("'dpi' must be an integer between 50 and 1200")
    return Settings(
        mode=data["mode"],
        metric=data["metric"],
        taxa=data["taxa"],
        outgroup=_string_list("outgroup", data["outgroup"]),
        assume_rooted=data["assume_rooted"],
        missing_lengths=data["missing_lengths"],
        length_scaling=data["length_scaling"],
        formats=formats,
        linkage=data["linkage"],
        cluster_threshold=float(threshold),
        dpi=dpi,
    )


def load_settings(path: Path | None = None, overrides: Mapping[str, Any] | None = None) -> Settings:
    """Merge defaults, file and overrides (``None`` overrides are ignored)."""
    text = resources.files("phylocompare.config").joinpath("default.yaml").read_text("utf-8")
    data = _load_yaml(text, "default.yaml")
    if path is not None:
        try:
            user = _load_yaml(path.read_text("utf-8"), str(path))
        except (OSError, UnicodeDecodeError) as exc:
            raise ConfigError(f"{path}: cannot read configuration: {exc}") from exc
        unknown = sorted(set(map(str, user)) - {f.name for f in fields(Settings)})
        if unknown:
            raise ConfigError(f"{path}: unknown setting(s): {', '.join(unknown)}")
        data.update(user)
    data.update({k: v for k, v in (overrides or {}).items() if v is not None})
    return _build(data)
