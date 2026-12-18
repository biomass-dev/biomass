import csv
from dataclasses import dataclass, field


@dataclass(frozen=True)
class FittingDataPoint:
    """A single experimental data point."""

    time: float
    value: float
    error: float | None = None


@dataclass(frozen=True)
class FittingData:
    """Experimental data keyed by (observable, condition), in CSV row order."""

    columns: tuple[str, ...]
    points: dict[tuple[str, str], list[FittingDataPoint]] = field(default_factory=dict)

    def observables(self) -> list[str]:
        return list(dict.fromkeys(obs for obs, _ in self.points))

    def conditions(self) -> list[str]:
        return list(dict.fromkeys(cond for _, cond in self.points))


def validate_error_columns(data: FittingData, source: str | None = None) -> None:
    """Raise if any observable mixes rows with and without an ``error`` value.

    Renderers emit error bars per observable only when every point carries
    one, so a partially-filled error column would silently discard the
    available errors.
    """
    by_obs: dict[str, list[FittingDataPoint]] = {}
    for (obs, _), pts in data.points.items():
        by_obs.setdefault(obs, []).extend(pts)
    where = f"{source}: " if source else ""
    for obs, pts in by_obs.items():
        filled = sum(1 for p in pts if p.error is not None)
        if 0 < filled < len(pts):
            raise ValueError(
                f"{where}observable {obs!r} mixes rows with and without an "
                "error value; provide errors for every row of an observable "
                "or none at all."
            )


def read_fitting_data(path: str) -> FittingData:
    """Read fitting data from a CSV file with columns 'condition,observable,time,value[,error]'."""
    with open(path, encoding="utf-8-sig", newline="") as f:
        rows = [row for row in csv.reader(f) if row]
    if not rows:
        raise ValueError(f"{path}: empty file")
    header = [c.strip().lower() for c in rows[0]]
    if header[:4] != ["condition", "observable", "time", "value"]:
        raise ValueError(
            f"{path}: expected columns 'condition,observable,time,value[,error]', "
            f"got {','.join(header)}"
        )
    if len(header) not in (4, 5):
        raise ValueError(f"{path}: expected 4 or 5 columns, got {len(header)}")
    has_error = len(header) == 5 and header[4] != ""

    data: dict[tuple[str, str], list[FittingDataPoint]] = {}
    for lineno, row in enumerate(rows[1:], start=2):
        width = 5 if has_error else 4
        if len(row) != width:
            raise ValueError(f"{path}:{lineno}: expected {width} columns, got {len(row)}")
        strip_row = [c.strip() for c in row]
        condition, observable, time_str, value_str = strip_row[:4]
        error = float(strip_row[4]) if has_error and strip_row[4] != "" else None
        data.setdefault((observable, condition), []).append(
            FittingDataPoint(time=float(time_str), value=float(value_str), error=error)
        )
    fitting_data = FittingData(columns=tuple(header), points=data)
    validate_error_columns(fitting_data, source=path)
    return fitting_data
