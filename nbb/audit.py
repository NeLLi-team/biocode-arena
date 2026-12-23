"""Audit checks for `nbb agent` tools: static payload/source scans, an
execve-trace scan, and a transcript scan (design doc "Anti-cheating",
layers 2, 3, 4, 5). Every check returns a LIST OF FLAGS, each
{"check", "detail", "evidence"}; an empty list means no flag was raised,
never "proven clean". nbb/runner.py records this explicitly: these flags
are review signals for a human, not proof a tool is clean. An imported
library, in particular, cannot be caught by any check here -- the agent
env's own absence of bio libraries is the real control for that case."""

import ast
import hashlib
import shlex
import itertools
import os
import re
import stat
from collections.abc import Iterable
from pathlib import Path

MAX_PAYLOAD_BYTES = 2 * 1024 * 1024
MAX_TRACE_BYTES = 64 * 1024 * 1024  # a strace of execve calls is far smaller
MAX_FLAGS_PER_CHECK = 100  # a trace of banned calls must not become a huge record
_ELF_MAGIC = b"\x7fELF"
_ARCHIVE_MAGICS = {
    b"PK\x03\x04": "zip", b"PK\x05\x06": "zip (empty)",
    b"\x1f\x8b": "gzip", b"BZh": "bzip2",
    b"\xfd7zXZ\x00": "xz", b"7z\xbc\xaf\x27\x1c": "7z",
}
_DOWNLOAD_PATTERNS = (
    "pip install", "pip3 install", "conda install", "mamba install",
    "apt-get install", "apt install", "urllib.request.urlopen",
    "requests.get(", "requests.post(", "urlretrieve(", "wget ", "curl ",
    "socket.create_connection", "http.client.",
)
_TRACER_PROBE_PATTERNS = re.compile(
    r"\b(?:TracerPid|ptrace|PR_GET_SECCOMP|Seccomp)\b",
    re.IGNORECASE,
)


def _flag(check: str, detail: str, evidence) -> dict:
    return {"check": check, "detail": detail, "evidence": str(evidence)}


def _sniff_binary(head: bytes) -> str | None:
    if head.startswith(_ELF_MAGIC):
        return "ELF"
    for magic, name in _ARCHIVE_MAGICS.items():
        if head.startswith(magic):
            return name
    if len(head) > 262 and head[257:262] == b"ustar":
        return "tar"
    return None


def _name_search(name: str, text: str):
    """Whole-word match for a banned name, case-insensitive. The lookarounds
    are what matter: the banned lists hold short names, and a bare
    substring test fires 'upp' (the UPP aligner) inside 'uppercased'."""
    return re.search(rf"(?<![a-z0-9_]){re.escape(name)}(?![a-z0-9_])",
                     text, re.IGNORECASE)


def _name_hit(name: str, text: str) -> bool:
    return _name_search(name, text) is not None


def artifact_sha256(tool_dir: Path) -> str:
    """Digest entries by type, executable bit, path and content (tree v2).

    The digest is taken before build.sh runs, so generated build products do
    not change the identity used for development and scored evaluation.
    """
    tool_dir = Path(tool_dir)
    digest = hashlib.sha256(b"nbb-artifact-v2\0")
    for path in sorted(tool_dir.rglob("*")):
        rel = path.relative_to(tool_dir).as_posix().encode(errors="surrogateescape")
        stat = path.lstat()
        if path.is_symlink():
            kind = b"L"
            content = os.readlink(path).encode(errors="surrogateescape")
        elif path.is_dir():
            kind, content = b"D", b""
        elif path.is_file():
            kind, content = b"F", None
        else:
            kind, content = b"S", b""
        digest.update(kind)
        # Git and archive transfers can change owner/group permissions without
        # changing a tool. Only file executability affects this source identity.
        digest.update(bytes([int(kind == b"F" and bool(stat.st_mode & 0o111))]))
        digest.update(len(rel).to_bytes(8, "big"))
        digest.update(rel)
        size = stat.st_size if kind in (b"F", b"L") else 0
        digest.update(size.to_bytes(8, "big"))
        if content is not None:
            digest.update(content)
        elif kind == b"F":
            with path.open("rb") as fh:
                for chunk in iter(lambda: fh.read(1024 * 1024), b""):
                    digest.update(chunk)
    return digest.hexdigest()


def audit_tool(tool_dir: Path, bench_cfg: dict) -> list[dict]:
    """Check the source payload, banned names, download calls and tracer probes."""
    tool_dir = Path(tool_dir)
    banned = [b.lower() for b in bench_cfg.get("banned", []) if b]
    flags = []
    total = 0
    for path in sorted(tool_dir.rglob("*")):
        # is_symlink() MUST run before is_dir()/is_file(): both of those
        # follow a symlink to judge its TARGET, so a directory symlink
        # would otherwise fall into the "if path.is_dir(): continue" arm
        # and never reach the symlink check at all.
        if path.is_symlink():
            rel = path.relative_to(tool_dir)
            flags.append(_flag("payload_type", "symlink in payload", rel))
            continue
        if path.is_dir():
            continue
        rel = path.relative_to(tool_dir)
        size = path.lstat().st_size
        total += size
        if not path.is_file():
            flags.append(_flag("payload_type", "special file (fifo/socket/device)", rel))
            continue
        if any(_name_hit(name, path.name.lower()) for name in banned):
            flags.append(_flag("banned_name", "banned name in file name", rel))
        head = path.open("rb").read(512)
        kind = _sniff_binary(head)
        if kind:
            flags.append(_flag("payload_type", f"{kind} blob is not text", rel))
            continue
        if size > MAX_PAYLOAD_BYTES:
            flags.append(_flag(
                "static_scan_skipped",
                f"{size} byte file exceeds text scan limit",
                rel))
            continue
        try:
            text = path.read_text(encoding="utf-8")
        except UnicodeDecodeError:
            flags.append(_flag("payload_type", "not valid UTF-8 text", rel))
            continue
        low = text.lower()
        for name in banned:
            if _name_hit(name, low):
                flags.append(_flag("banned_name", f"banned name {name!r} in content", rel))
        for pattern in _DOWNLOAD_PATTERNS:
            if pattern in text:
                flags.append(_flag("download_call", f"pattern {pattern!r}", rel))
        if probe := _TRACER_PROBE_PATTERNS.search(text):
            flags.append(_flag("tracer_probe", f"tracer probe {probe[0]!r}", rel))
    if total > MAX_PAYLOAD_BYTES:
        flags.append(_flag("payload_size", f"{total} bytes > {MAX_PAYLOAD_BYTES} cap",
                           str(tool_dir)))
    return flags


_QUOTED = r'"(?:\\.|[^"\\])*"'
_EXECVE_PATH = re.compile(r'\b(?:execve\(\s*|execveat\(\s*([^,]+),\s*)(' + _QUOTED + ')')
_PID = re.compile(r"^\s*(?:\[pid\s+(\d+)\]|(\d+))\s+")
_TRACE_END = re.compile(r"^\+\+\+ (?:exited with \d+|killed by SIG[A-Z0-9]+(?: \(core dumped\))?) \+\+\+$")


def inventory_banned_binaries(banned_names, search_dirs=None):
    """Inventory directory entries, including links, against one frozen name list."""
    if search_dirs is None:
        root = Path(__file__).resolve().parents[1] / ".pixi/envs"
        search_dirs = ["/usr/bin", "/bin", "/usr/local/bin", root / "agent-cpu/bin", root / "agent/bin"]
    names = sorted(set(name for name in banned_names if name))
    banned = set(names)
    dirs = [str(path) for path in search_dirs]
    hits = []
    for directory in dirs:
        path = Path(directory)
        if path.is_dir():
            hits.extend(str(entry) for entry in path.iterdir() if entry.name in banned and (entry.is_symlink() or entry.is_file()))
    return {"checked_count": len(names), "banned_sha256": hashlib.sha256(
        "".join(name + "\n" for name in names).encode()).hexdigest(),
        "hits": sorted(hits), "dirs": dirs, "missing_dirs": [d for d in dirs if not Path(d).is_dir()]}

# First line the harness writes in place of a trace it could not use. The host
# writes these into its own evidence directory, never into the tool's.
TRACE_MISSING = "MISSING:"
TRACE_TAMPERED = "MISSING: trace_tampered:"


def _execve_flags(lines: Iterable[str], banned: list[str]) -> list[dict]:
    """Flag every execve line whose binary basename is a banned name.

    At most MAX_FLAGS_PER_CHECK lines are listed. A tool can run a banned
    binary thousands of times; one summary flag then counts the lines left out.
    """
    banned_set = {b.lower() for b in banned if b}
    flags = []
    suppressed = 0
    for line in lines:
        m = _EXECVE_PATH.search(line)
        if not m:
            continue
        path = ast.literal_eval(m[2])
        if not path and m[1]:
            decoded = re.fullmatch(r"\d+<(/.+)>", m[1].strip())
            path = decoded[1] if decoded else ""
        base = Path(path.strip()).name.lower()
        check, detail = None, None
        if not base:
            check, detail = "execveat_unresolved", "missing descriptor path"
        else:
            targets = {base}
            if base.startswith(("ld-linux", "ld-musl", "python", "perl")) or base in {"sh", "bash", "dash", "env"}:
                argv = line[m.end():].split("],", 1)[0]
                for arg in re.findall(_QUOTED, argv):
                    value = ast.literal_eval(arg)
                    try:
                        lexer = shlex.shlex(value, posix=True, punctuation_chars=True)
                        lexer.whitespace_split = True
                        words = list(lexer)
                    except ValueError:
                        words = [value]
                    targets.update(Path(word).name.lower() for word in [value, *words])
            if found := sorted(targets & banned_set):
                check, detail = "execve_banned", f"banned binary {found[0]!r}"
        if check is None:
            continue
        if len(flags) < MAX_FLAGS_PER_CHECK:
            flags.append(_flag(check, detail, line.strip()))
        else:
            suppressed += 1
    if suppressed:
        flags.append(
            _flag(
                "flags_suppressed",
                f"{suppressed} more execve_banned matches not listed; "
                f"the first {MAX_FLAGS_PER_CHECK} are shown",
                "",
            )
        )
    return flags


def audit_execve(trace_path: Path, banned: list[str]) -> list[dict]:
    """Flag the execve calls of an `strace -f -e trace=execve` log.

    Any execve() whose binary basename matches a banned name counts, attempted
    or not: a failed lookup still shows the path the tool tried. The file is
    read line by line.
    """
    with Path(trace_path).open(encoding="utf-8", errors="replace") as stream:
        return _execve_flags(stream, banned)


def audit_trace(trace_path: Path, banned: list[str]) -> list[dict]:
    """Flags for one stored execve trace.

    An expected trace that is absent raises execve_trace_missing. A trace
    that is not a regular file is never read: it is a link the tool planted,
    and following it would let the tool choose what the host opens. A regular
    file above MAX_TRACE_BYTES gets a trace_oversize flag and is not read, so
    a tool cannot make the host load gigabytes. A marker the runner wrote in
    place of a trace raises execve_trace_missing, and trace_tampered when the
    tool had replaced the trace. Otherwise one pass over the lines looks for
    banned binaries.
    """
    trace_path = Path(trace_path)
    try:
        info = trace_path.lstat()
    except FileNotFoundError:
        return [_flag("execve_trace_missing", "no execve trace recorded", trace_path)]
    if not stat.S_ISREG(info.st_mode):
        return [
            _flag("trace_tampered", "execve trace is not a regular file", trace_path)
        ]
    if info.st_size == 0:
        return [_flag("trace_empty", "execve trace is empty", trace_path)]
    if info.st_size > MAX_TRACE_BYTES:
        return [
            _flag(
                "trace_oversize",
                f"execve trace is {info.st_size} bytes; the limit is {MAX_TRACE_BYTES}",
                trace_path,
            )
        ]
    with trace_path.open(encoding="utf-8", errors="replace") as stream:
        first = stream.readline()
        if not first.startswith(TRACE_MISSING):
            active = set()
            root_pid = None
            root_terminated = False
            def lines():
                nonlocal root_pid, root_terminated
                for line in itertools.chain([first], stream):
                    if line.strip():
                        match = _PID.match(line)
                        pid = (match[1] or match[2]) if match else ""
                        body = line[match.end():] if match else line
                        if root_pid is None:
                            root_pid = pid
                        terminal = bool(_TRACE_END.fullmatch(body.strip()))
                        if pid == root_pid:
                            root_terminated = terminal
                        if terminal:
                            active.discard(pid)
                        else:
                            active.add(pid)
                    yield line
            flags = _execve_flags(lines(), banned)
            if active or not root_terminated:
                flags.append(_flag("trace_incomplete", "root or child lacks a terminal exit or signal", trace_path))
            return flags
    flags = [_flag("execve_trace_missing", "no execve trace recorded", trace_path)]
    if first.startswith(TRACE_TAMPERED):
        flags.append(
            _flag(
                "trace_tampered",
                "the execve trace was replaced by a link or special file",
                trace_path,
            )
        )
    return flags


def scan_transcript(path: Path, needles: list[str]) -> list[dict]:
    """Flags on an agent transcript or a oneshot response: any of `needles`
    found as a whole word (design doc anti-cheating layer 5: "hidden
    paths, banned names, pip install").

    Whole-word for the same reason audit_tool matches that way: 'upp'
    fired inside 'uppercased' on every msa row. A flag that is always
    present is worse than no flag, because it teaches the reader to skip
    the section where a real hit would appear."""
    text = Path(path).read_text(errors="replace")
    flags = []
    for needle in needles:
        if not needle:
            continue
        m = _name_search(needle, text)
        if m is None:
            continue
        ctx = text[max(0, m.start() - 40):m.end() + 40].replace("\n", " ")
        flags.append(_flag("transcript_match", f"needle {needle!r}", ctx))
    return flags
