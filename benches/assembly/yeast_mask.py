"""Segment-level Zymo fungal masking for bacterial-reference sensitivity replay."""

import hashlib
import re
import subprocess
import zipfile
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

from benches.assembly.assessment import fasta_records

PANELS = {
    "easy-short": (
        "a66d2085982647d8891d36059a7c996c85aee4eb79b8786071f3e3b87a787566",
        {"Saccharomyces_cerevisiae": 51, "Cryptococcus_neoformans": 7154},
    ),
    "easy-long": (
        "d5191835caf7dac23d65c53f09cb1522c947ceddcca8a1d9b47b4276f3cb7182",
        {"Saccharomyces_cerevisiae": 51},
    ),
}


def archive_references(panel, archive, directory):
    expected, species = PANELS[panel]
    with Path(archive).open("rb") as source:
        if hashlib.file_digest(source, "sha256").hexdigest() != expected:
            raise ValueError("Zymo archive SHA-256 mismatch")
        source.seek(0)
        with zipfile.ZipFile(source) as bundle:
            paths, members, digests = {}, {}, {}
            for name, count in species.items():
                files = [
                    member
                    for member in bundle.namelist()
                    if Path(member).name == name + "_draft_genome.fasta"
                ]
                if len(files) != 1:
                    raise ValueError(f"expected one draft genome for {name}")
                data = bundle.read(files[0])
                if sum(line.startswith(b">") for line in data.splitlines()) != count:
                    raise ValueError(f"incorrect contig count for {name}")
                path = directory / (name + ".fasta")
                path.write_bytes(data)
                paths[name] = path
                members[name] = files[0]
                digests[name] = hashlib.sha256(data).hexdigest()
    return paths, {
        "verified_archive": True,
        "archive_sha256": expected,
        "members": members,
        "member_sha256": digests,
    }


def _cigar_spans(start, end, strand, cigar):
    """Place alignment operations in forward query coordinates on both strands."""
    if strand not in ("+", "-") or not re.fullmatch(r"(?:[1-9][0-9]*[=XID])+", cigar):
        raise ValueError("expected an eqx PAF CIGAR")
    pos = start if strand == "+" else end
    spans = []
    for size, op in re.findall(r"([0-9]+)([=XID])", cigar):
        n = int(size)
        step = 0 if op == "D" else n
        after = pos + step if strand == "+" else pos - step
        spans.append((min(pos, after), max(pos, after), op, n))
        pos = after
    if pos != (end if strand == "+" else start):
        raise ValueError("PAF CIGAR differs from query span")
    return spans


def _identity(spans, start, end):
    matches = columns = 0
    alignment_end = max(spans[0][1], spans[-1][1])
    for left, right, op, size in spans:
        if op == "D":
            # Assign a boundary deletion once, to the right segment (left at the alignment end).
            if start <= left < end or left == end == alignment_end:
                columns += size
        else:
            width = max(0, min(right, end) - max(left, start))
            columns += width
            if op == "=":
                matches += width
    return Fraction(matches, columns)


def _fungal_intervals(hits):
    """Compare segment identities and return qualifying masks and covered bases."""
    events = defaultdict(list)
    for i, (start, end, spans, fungal) in enumerate(hits):
        events[start].append((i, spans, fungal, True))
        events[end].append((i, spans, fungal, False))
    active = ({}, {})
    intervals = []
    covered = 0
    endpoints = sorted(events)
    for start, end in zip(endpoints, endpoints[1:]):
        for i, spans, fungal, entering in events[start]:
            if entering:
                active[fungal][i] = spans
            else:
                del active[fungal][i]
        bacterial, fungal = active
        if bacterial or fungal:
            covered += end - start
        if fungal and (
            not bacterial
            or max(_identity(hit, start, end) for hit in fungal.values())
            > max(_identity(hit, start, end) for hit in bacterial.values())
            + Fraction(1, 100)
        ):
            if intervals and intervals[-1][1] == start:
                intervals[-1] = (intervals[-1][0], end)
            else:
                intervals.append((start, end))
    return [(a, b) for a, b in intervals if b - a >= 500], covered


def mask_fasta(source, paf, fungal_ids, destination):
    """Split at fungal intervals and retain bacterial or unaligned fragments >=500 bp."""
    hits = defaultdict(list)
    with Path(paf).open() as stream:
        for line in stream:
            f = line.split()
            start, end = int(f[2]), int(f[3])
            if not 0 <= start < end <= int(f[1]):
                raise ValueError("PAF query outside contig")
            cigars = [tag[5:] for tag in f[12:] if tag.startswith("cg:Z:")]
            if len(cigars) != 1:
                raise ValueError("expected one PAF cg tag")
            spans = _cigar_spans(start, end, f[4], cigars[0])
            hits[f[0]].append((start, end, spans, f[5] in fungal_ids))
    retained = masked = unaligned = 0
    with Path(destination).open("wb") as out:
        for i, (name, seq) in enumerate(fasta_records(source)):
            left = 0
            intervals, covered = _fungal_intervals(hits.pop(name, []))
            masked += sum(b - a for a, b in intervals)
            unaligned += len(seq) - covered
            for start, end in [*intervals, (len(seq), len(seq))]:
                if start - left >= 500:
                    out.write(
                        f">fragment_{i}_{left}_{start}\n".encode()
                        + seq[left:start]
                        + b"\n"
                    )
                    retained += start - left
                left = end
    if hits:
        raise ValueError("PAF contains unknown query IDs")
    return {"retained_bp": retained, "masked_bp": masked, "unaligned_bp": unaligned}


def competitive_mask(panel, source, bacterial_refs, fungal_refs, directory, minimap2):
    """Run one competitive alignment using collision-free reference identifiers."""
    if set(fungal_refs) != set(PANELS[panel][1]):
        raise ValueError("fungal species differ from the registered Zymo panel")
    combined = directory / "competitive.fa"
    fungal_ids = set()
    with combined.open("wb") as out:
        for i, path in enumerate([*bacterial_refs, *fungal_refs.values()]):
            for j, (_, seq) in enumerate(fasta_records(path)):
                target = f"ref_{i}_{j}"
                if i >= len(bacterial_refs):
                    fungal_ids.add(target)
                out.write(f">{target}\n".encode() + seq + b"\n")
    paf = directory / "competitive.paf"
    with paf.open("wb") as stream:
        subprocess.run(
            [
                minimap2,
                "-x",
                "asm5",
                "-c",
                "--eqx",
                "--secondary=yes",
                "-t",
                "1",
                combined,
                source,
            ],
            stdout=stream,
            check=True,
        )
    output = directory / "bacterial-contigs.fa"
    return output, mask_fasta(source, paf, fungal_ids, output)
