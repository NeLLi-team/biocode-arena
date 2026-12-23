"""Score one tool output in a child process, so the class memory cap covers it.

The harness runs this as `python -m nbb.score_worker SPEC_JSON` through
`resources.run_capped`. A scorer reads the tool's output into memory; done in
the harness process, a tool that writes a huge output could exhaust the host
outside the payload cap. The spec file holds:

    bench_dir    the bench directory that holds score.py
    dataset_dir  the prepared dataset
    out_path     the tool's output: a file, or the run directory of a collection
    private_dir  the evaluator data of the dataset
    wall_s       the wall time of the tool's run
    result       where to write the metrics JSON
    scan_root    optional: a run directory to check for links first

With scan_root the worker walks that directory before it scores anything, and
writes {"failed": true, "linked": PATH, "reason": ...} for the first link or
special file it meets, without calling the scorer. The walk streams, so a tool
that makes millions of entries costs the worker's capped memory, not the host's.

Every string in the metrics is cut to MAX_STRING_CHARS characters: scorers copy
pieces of the tool's output into their reasons.

A scorer that cannot open a file under dataset_dir or private_dir has found a
host without its evaluator data, not a tool that failed. The worker writes
{"host_error": "missing evaluator data: PATH"} and exits 0; the harness then
stops with a host error and saves no record. The tool cannot write the result
file, which lives in the evidence directory, so it cannot fake this. A missing
file anywhere else, such as the tool's own output, is a scorer crash.

The worker uses the standard library only, because it runs in category
environments. A scorer that raises leaves no result file; the harness reads
that as a crash and points at the log.
"""

import importlib.util
import inspect
import json
import os
import stat
import sys
from collections.abc import Callable, Sequence
from functools import partial
from pathlib import Path
from types import ModuleType

MAX_STRING_CHARS = 2000


def _load_module(bench_dir: Path) -> ModuleType:
    bench_dir = Path(bench_dir)
    spec = importlib.util.spec_from_file_location(
        f"nbb_score_{bench_dir.name}", bench_dir / "score.py"
    )
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def load_scorer(bench_dir: Path) -> Callable[..., dict]:
    """Return score_run from benches/<bench>/score.py.

    score_run(dataset_dir, out_path, private_dir, wall_s) returns the metrics
    dict of one run; its "failed" key says whether the output could be scored.
    """
    module = _load_module(bench_dir)
    invalid_output = getattr(module, "InvalidOutputError", ())
    invalid_evaluator = getattr(module, "EvaluatorError", ())

    def score(*args, **kwargs):
        try:
            return module.score_run(*args, **kwargs)
        except invalid_output as error:
            return {"failed": True, "reason": str(error)}
        except invalid_evaluator as error:
            return {"host_error": str(error)}

    return score


def load_input_check(bench_dir: Path) -> Callable[..., None] | None:
    """Load the bench preflight, requesting byte verification when supported."""
    hook = getattr(_load_module(bench_dir), "check_inputs", None)
    if hook is not None and "full_hash" in inspect.signature(hook).parameters:
        return partial(hook, full_hash=True)
    return hook


def _plain(value: object) -> object:
    """Turn a numpy scalar or array into plain Python for json.dumps."""
    for method in ("item", "tolist"):
        if hasattr(value, method):
            return getattr(value, method)()
    raise TypeError(f"{type(value).__name__} is not JSON serializable")


def truncate_strings(value: object) -> object:
    """Cut every string in a JSON-like value to MAX_STRING_CHARS characters.

    Dict keys count too. A cut string ends in "..." and has exactly the limit.
    """
    if isinstance(value, str):
        if len(value) <= MAX_STRING_CHARS:
            return value
        return value[: MAX_STRING_CHARS - 3] + "..."
    if isinstance(value, dict):
        return {truncate_strings(k): truncate_strings(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [truncate_strings(item) for item in value]
    return value


def _is_plain(mode: int) -> bool:
    return stat.S_ISREG(mode) or stat.S_ISDIR(mode)


def first_linked(root: Path) -> str | None:
    """Return the first entry under root that is not a regular file or directory.

    None when every entry is fine or root is missing, root's own name when root
    itself is the offender, else the path relative to root. The walk uses
    lstat, never follows a link, and streams each directory with os.scandir, so
    its memory does not grow with the number of entries; it stops at the first
    offender, in the order the directories list them.
    """
    root = Path(root)
    try:
        mode = os.lstat(root).st_mode
    except FileNotFoundError:
        return None
    if not _is_plain(mode):
        return root.name
    if not stat.S_ISDIR(mode):
        return None
    pending = [root]
    while pending:
        directory = pending.pop()
        with os.scandir(directory) as entries:
            for entry in entries:
                kind = entry.stat(follow_symlinks=False).st_mode
                if not _is_plain(kind):
                    return Path(entry.path).relative_to(root).as_posix()
                if stat.S_ISDIR(kind):
                    pending.append(Path(entry.path))
    return None


def _is_under(path: object, roots: Sequence[Path]) -> bool:
    """Say whether path lies under one of roots, comparing names without resolving."""
    if not isinstance(path, (str, bytes, os.PathLike)):
        return False
    path = os.path.normpath(os.fsdecode(path))
    return any(Path(path).is_relative_to(os.path.normpath(root)) for root in roots)


def _write_result(path: Path, metrics: object) -> None:
    """Write the metrics as JSON, strings cut, through a temporary file."""
    plain = json.loads(json.dumps(metrics, default=_plain))
    temporary = path.with_name(path.name + ".tmp")
    temporary.write_text(json.dumps(truncate_strings(plain)), encoding="utf-8")
    temporary.replace(path)


def main(argv: Sequence[str] | None = None) -> int:
    """Score the output named in the spec file and write the metrics JSON."""
    args = sys.argv[1:] if argv is None else list(argv)
    if len(args) != 1:
        print("usage: python -m nbb.score_worker SPEC_JSON", file=sys.stderr)
        return 2
    spec = json.loads(Path(args[0]).read_text(encoding="utf-8"))
    result = Path(spec["result"])
    linked = first_linked(Path(spec["scan_root"])) if spec.get("scan_root") else None
    if linked is not None:  # a link resolves on the host, not in the sandbox
        _write_result(
            result,
            {
                "failed": True,
                "linked": linked,
                "reason": f"output contains a link or special file: {linked}",
            },
        )
        return 0
    score_run = load_scorer(Path(spec["bench_dir"]))
    evaluator_data = [Path(spec["dataset_dir"]), Path(spec["private_dir"])]
    previous_detail = os.environ.get("NBB_SCORE_DETAIL_DIR")
    os.environ["NBB_SCORE_DETAIL_DIR"] = str(result.parent.resolve())
    try:
        metrics = score_run(
            evaluator_data[0],
            Path(spec["out_path"]),
            evaluator_data[1],
            spec["wall_s"],
        )
    except FileNotFoundError as error:
        if not _is_under(error.filename, evaluator_data):
            raise
        missing = os.fsdecode(error.filename)
        _write_result(result, {"host_error": f"missing evaluator data: {missing}"})
        return 0
    finally:
        if previous_detail is None:
            os.environ.pop("NBB_SCORE_DETAIL_DIR")
        else:
            os.environ["NBB_SCORE_DETAIL_DIR"] = previous_detail
    _write_result(result, metrics)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
