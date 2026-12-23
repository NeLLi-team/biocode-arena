"""Category standings and two-path submission thresholds from rankings.csv."""

import csv
import hashlib
import io
import math
import os
import shutil
import tempfile
from decimal import Decimal
from pathlib import Path
from urllib.parse import urlparse
from urllib.request import Request, urlopen

DEFAULT_FEED_URL = "https://biocode-arena.com/api/rankings.csv"
FEED_TIMEOUT_S = 60
USER_AGENT = "biocode-arena-standings/1.0"
SPEED_QUALITY_FACTOR = Decimal("0.90")
SPEED_PATH_FACTOR = 2.0
QUALITY_PATH_FACTOR = Decimal("1.05")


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
    rows: list[dict] = []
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
    rows.sort(key=lambda item: item["rank"])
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


def _leader(rows: list[dict]) -> dict | None:
    """Use the first published rank 1 row with its measured Quality."""
    row = next((r for r in rows if r.get("rank") == 1), None)
    if row is None or row.get("quality") is None or not 0 <= row["quality"] <= 100:
        return None
    return row


def submission_quality_floor(rows: list[dict]) -> float | None:
    """Return the speed path floor for the Combined leader."""
    leader = _leader(rows)
    if leader is None:
        return None
    return float(Decimal(str(leader["quality"])) * SPEED_QUALITY_FACTOR)


def admission_targets(rows: list[dict]) -> dict | None:
    """Use the first rank 1 Software Ranking row for both paths."""
    leader = _leader(rows)
    if leader is None:
        return None
    quality = leader["quality"]
    wall = leader.get("wall_s")
    if wall is None or not math.isfinite(wall) or wall <= 0:
        return None
    # Apply the factors to the published decimal score before comparing floats.
    score = Decimal(str(quality))
    return {
        "best_quality": quality,
        "speed_path_min_quality": float(score * SPEED_QUALITY_FACTOR),
        "speed_path_max_wall_s": wall / SPEED_PATH_FACTOR,
        "quality_path_min_quality": (
            min(100.0, float(QUALITY_PATH_FACTOR * score)) if quality < 100 else None
        ),
        "quality_path_max_wall_s": wall,
    }


def meets_listing_criteria(
    quality: float, wall_s: float | None, rows: list[dict]
) -> tuple[bool, str]:
    """Check whether (quality, wall_s) qualifies under the speed or quality path."""
    targets = admission_targets(rows)
    if targets is None:
        return False, "rank 1 by Combined needs both Quality and a positive wall time"
    if not 0 <= quality <= 100:
        return False, "Quality must be between 0 and 100"
    floor = targets["speed_path_min_quality"]
    if quality < floor:
        return False, f"quality below 90% of leader ({quality:.12g} < {floor:.12g})"
    if wall_s is None or not math.isfinite(wall_s) or wall_s <= 0:
        return False, "comparable reference wall_s is required for speed verification"
    target = targets["quality_path_min_quality"]
    leader_time = targets["quality_path_max_wall_s"]
    if (
        target is not None
        and quality > targets["best_quality"]
        and quality >= target
        and wall_s <= leader_time
    ):
        return True, f"meets quality path at quality {quality:.12g} in {wall_s:.12g}s"
    max_fast = targets["speed_path_max_wall_s"]
    if wall_s <= max_fast:
        return True, f"meets speed path at quality {quality:.12g} in {wall_s:.12g}s"
    return False, "misses the listing criteria. See --targets for the required scores"
