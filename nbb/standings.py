"""Category standings and two-path submission thresholds from rankings.csv."""

import csv
import hashlib
import io
import os
import shutil
import tempfile
from pathlib import Path
from urllib.parse import urlparse
from urllib.request import Request, urlopen

DEFAULT_FEED_URL = "https://biocode-arena.com/api/rankings.csv"
FEED_TIMEOUT_S = 60
USER_AGENT = "biocode-arena-standings/1.0"
TOP_QUALITY_MARGIN = 0.10
SPEED_PATH_FACTOR = 5.0
QUALITY_ERROR_REDUCTION = 0.10
QUALITY_TIE_EPS = 1e-9


class StandingsError(RuntimeError):
    """The rankings feed could not be read or parsed."""


def default_feed() -> str:
    """Return NBB_RESULTS_URL when set, else the public rankings CSV."""
    return os.environ.get("NBB_RESULTS_URL") or DEFAULT_FEED_URL


def sha256_file(path: Path) -> str:
    """Return the SHA-256 of a file as 64 hex digits."""
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def download_feed(source: str, directory: Path) -> tuple[Path, str | None]:
    """Return a local CSV path and optional Last-Modified timestamp."""
    if urlparse(source).scheme not in ("http", "https"):
        path = Path(source)
        if not path.is_file():
            raise FileNotFoundError(f"no feed file: {source}")
        return path, None
    target = Path(directory) / "rankings.csv"
    request = Request(source, headers={"User-Agent": USER_AGENT})
    with urlopen(request, timeout=FEED_TIMEOUT_S) as response, target.open("wb") as out:
        shutil.copyfileobj(response, out)
        modified = response.headers.get("Last-Modified")
    return target, modified


def _opt_float(raw: str | None) -> float | None:
    if raw is None or not raw.strip():
        return None
    return float(raw)


def _format_label(row: dict[str, str]) -> str:
    name = row.get("name", "").strip()
    kind = row.get("kind", "").strip()
    if kind == "sota":
        return name
    model = row.get("model", "").strip()
    effort = row.get("effort", "").strip()
    if model:
        suffix = f" ({effort})" if effort and not model.lower().endswith(f"-{effort.lower()}") else ""
        return f"{name} by {model}{suffix}"
    return name


def parse_rankings_csv(text: str, bench: str, *, generated_at: str | None = None) -> dict:
    """Parse complete software-ranking rows for one category from rankings.csv."""
    reader = csv.DictReader(io.StringIO(text))
    if not reader.fieldnames or "ranking" not in reader.fieldnames or "category" not in reader.fieldnames:
        raise StandingsError("feed is not a BioCode Arena rankings.csv file")
    rows = []
    for raw in reader:
        if raw.get("ranking") != "software" or raw.get("category") != bench:
            continue
        rank_text = (raw.get("rank") or "").strip()
        if not rank_text:
            continue
        kind = "established" if raw.get("kind") == "sota" else (raw.get("kind") or "ai")
        wall = _opt_float(raw.get("run_time_s"))
        rows.append(
            {
                "rank": int(rank_text),
                "label": _format_label(raw),
                "kind": kind,
                "combined": _opt_float(raw.get("combined")),
                "quality": _opt_float(raw.get("quality")),
                "speed": _opt_float(raw.get("speed")),
                "wall_s": wall if wall is not None and wall > 0 else None,
            }
        )
    rows.sort(
        key=lambda item: (
            item["rank"],
            -(item["combined"] if item["combined"] is not None else -1.0),
            item["label"],
        )
    )
    return {"generated_at": generated_at, "bench": bench, "rows": rows}


def category_standings(feed: Path, bench: str, *, generated_at: str | None = None) -> dict:
    """Parse one category's Software Ranking from a local rankings.csv file."""
    return parse_rankings_csv(
        Path(feed).read_text(encoding="utf-8"), bench, generated_at=generated_at
    )


def feed_standings(source: str, bench: str) -> tuple[dict, str]:
    """Fetch the rankings CSV, extract one category, and return result plus SHA-256."""
    with tempfile.TemporaryDirectory(prefix="nbb-standings-") as directory:
        feed, modified = download_feed(source, Path(directory))
        return category_standings(feed, bench, generated_at=modified), sha256_file(feed)


def quality_placement(quality: float, rows: list[dict]) -> tuple[int, int]:
    """Rank the proposal among available scores and count it in the total."""
    scores = [row["quality"] for row in rows if row.get("quality") is not None]
    return 1 + sum(score > quality for score in scores), len(scores) + 1


def submission_quality_floor(rows: list[dict]) -> float | None:
    """Return the minimum quality (within 10% of the category leader) for admission."""
    qualities = [row["quality"] for row in rows if row.get("quality") is not None]
    if not qualities:
        return None
    return max(qualities) * (1.0 - TOP_QUALITY_MARGIN)


def admission_targets(rows: list[dict]) -> dict | None:
    """Compute the two-path listing thresholds from ranked category rows.

    Speed path: quality >= 0.90 * Q_max and wall_s <= T_fastest / 5.
    Quality path: quality >= Q_max + 0.10 * (100 - Q_max) and
    wall_s <= fastest wall_s among rows at Q_max.
    """
    qualities = [row["quality"] for row in rows if row.get("quality") is not None]
    if not qualities:
        return None
    best_q = max(qualities)
    timed = [
        row["wall_s"]
        for row in rows
        if isinstance(row.get("wall_s"), (int, float)) and row["wall_s"] > 0
    ]
    fastest_wall = min(timed) if timed else None
    best_q_timed = [
        row["wall_s"]
        for row in rows
        if row.get("quality") is not None
        and row["quality"] >= best_q - QUALITY_TIE_EPS
        and isinstance(row.get("wall_s"), (int, float))
        and row["wall_s"] > 0
    ]
    best_q_wall = min(best_q_timed) if best_q_timed else None
    return {
        "best_quality": best_q,
        "speed_path_min_quality": best_q * (1.0 - TOP_QUALITY_MARGIN),
        "speed_path_max_wall_s": (
            fastest_wall / SPEED_PATH_FACTOR if fastest_wall is not None else None
        ),
        "quality_path_min_quality": best_q + QUALITY_ERROR_REDUCTION * (100.0 - best_q),
        "quality_path_max_wall_s": best_q_wall,
    }


def meets_listing_criteria(
    quality: float, wall_s: float | None, rows: list[dict]
) -> tuple[bool, str]:
    """Check whether (quality, wall_s) qualifies under the speed or quality path."""
    targets = admission_targets(rows)
    if targets is None:
        return True, "no ranked baseline rows yet"
    floor = targets["speed_path_min_quality"]
    if quality + QUALITY_TIE_EPS < floor:
        return False, f"quality below top 10% of leader ({quality:.2f} < {floor:.2f})"
    if wall_s is None or wall_s <= 0:
        return False, "comparable reference wall_s is required for speed verification"
    max_fast = targets["speed_path_max_wall_s"]
    if max_fast is not None and wall_s <= max_fast + QUALITY_TIE_EPS:
        return (
            True,
            f"meets speed path (quality {quality:.2f} >= {floor:.2f}, "
            f"wall_s {wall_s:.2f} <= {max_fast:.2f})",
        )
    min_high_q = targets["quality_path_min_quality"]
    max_best_q_wall = targets["quality_path_max_wall_s"]
    if (
        quality + QUALITY_TIE_EPS >= min_high_q
        and max_best_q_wall is not None
        and wall_s <= max_best_q_wall + QUALITY_TIE_EPS
    ):
        return (
            True,
            f"meets quality path (quality {quality:.2f} >= {min_high_q:.2f}, "
            f"wall_s {wall_s:.2f} <= {max_best_q_wall:.2f})",
        )
    return (
        False,
        f"misses both paths (speed path needs wall_s <= {max_fast}; "
        f"quality path needs quality >= {min_high_q:.2f} and wall_s <= {max_best_q_wall})",
    )
