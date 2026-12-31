#  PINTS: Peak Identifier for Nascent Transcripts Sequencing
#  Copyright (c) 2019-2023 Yu Lab.
#
#  This program is free software: you can redistribute it and/or modify
#  it under the terms of the GNU General Public License as published by
#  the Free Software Foundation, either version 3 of the License, or
#  (at your option) any later version.
#
#  This program is distributed in the hope that it will be useful,
#  but WITHOUT ANY WARRANTY; without even the implied warranty of
#  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
#  GNU General Public License for more details.
"""
Annotations for --epig-annotation: the user's own BED or bigBed, or that of a biosample in epig_annotations.json, which
lists the ENCODE cCREs of biosamples by version (v4, and v3 as `v3:<biosample>`) and assembly (GRCh38, mm10). The table
is made by tools/build_epig_annotations.py.

Files with ENCODE cCRE classes (any column that holds nothing but such classes) are translated to marks (DNase, H3K27ac,
H3K4me3, CTCF), and regions whose class implies no mark are left out. In any other file every region counts, and is
reported by its name (fourth column), or as "annotated" if it has none.
"""
import gzip
import json
import os
from importlib.resources import files

import numpy as np

UNNAMED = "annotated"
ASSEMBLIES = {"hg38": "GRCh38", "GRCh38": "GRCh38", "mm10": "mm10"}  # names users may give -> those of the table
DEFAULT_ASSEMBLY = "GRCh38"
VERSIONS = ("v4", "v3")
LATEST = VERSIONS[0]
_TABLE = None
_CLASS_PARTS = {"PLS", "pELS", "dELS", "DNase-H3K4me3", "DNase-only", "CTCF-only", "CTCF-bound", "Low-DNase",
                "Unclassified", "High-DNase", "High-H3K4me3", "High-H3K27ac", "High-CTCF",  # older ENCODE files
                "CA", "CA-H3K4me3", "CA-CTCF", "CA-TF", "CA-only", "TF", "TF-only"}  # registry V4
_NO_MARK = {"Low-DNase", "Unclassified", "TF", "TF-only"}
_FILE_SUFFIXES = (".bed", ".gz", ".bb", ".bigbed", ".narrowpeak", ".broadpeak", ".txt", ".tsv")


def _table():
    global _TABLE
    if _TABLE is None:
        _TABLE = json.loads(files(__package__).joinpath("epig_annotations.json").read_text(encoding="utf-8"))
    return _TABLE


def split_version(biosample):
    """(version, name) of a biosample given as `name` (the latest version) or `v3:name`."""
    version, sep, name = biosample.strip().partition(":")
    if sep and version.lower() in VERSIONS:
        return version.lower(), name.strip()
    return LATEST, biosample.strip()


def biosamples(assembly=DEFAULT_ASSEMBLY, version=LATEST):
    """Biosample -> its entry (url; with v4 also marks, the ENCODE annotation and the biosample) in an assembly."""
    return _table().get(version, {}).get(ASSEMBLIES.get(assembly, assembly), {})


def biosample_urls(assembly=DEFAULT_ASSEMBLY, version=LATEST):
    """Biosample -> URL of its annotation."""
    return {name: entry["url"] for name, entry in biosamples(assembly, version).items()}


def find_entry(biosample, assembly=DEFAULT_ASSEMBLY):
    """Entry of a biosample (`name` or `v3:name`; case does not matter), None if it is not listed."""
    version, wanted = split_version(biosample)
    wanted = wanted.lower()
    return next((e for name, e in biosamples(assembly, version).items() if name.lower() == wanted), None)


def find_url(biosample, assembly=DEFAULT_ASSEMBLY):
    """URL of the annotation of a biosample (`name` or `v3:name`; case does not matter), "" if it is not listed."""
    entry = find_entry(biosample, assembly)
    return entry["url"] if entry else ""


def similar_biosamples(biosample, assembly=DEFAULT_ASSEMBLY):
    """Listed names, of the same version, that resemble an unknown one."""
    import difflib
    version, wanted = split_version(biosample)
    prefix = "" if version == LATEST else version + ":"
    names = {name.lower(): name for name in biosamples(assembly, version)}
    return [prefix + names[n] for n in difflib.get_close_matches(wanted.lower(), names, n=3)]


def looks_like_file(source):
    """Whether a value that is not an existing file was probably meant to be one (rather than a biosample)."""
    return os.sep in source or source.lower().endswith(_FILE_SUFFIXES)


def class_marks(label):
    """
    Marks that an ENCODE cCRE class stands for. Classes of biosamples with DNase-seq (PLS, ELS, CA..., DNase-..., ...)
    imply DNase, plus H3K27ac for enhancer-like, H3K4me3 for promoter-like or ...-H3K4me3 and CTCF for ...-CTCF or
    CTCF-...; High-<mark> (biosamples without DNase-seq) only that mark. Low-DNase, Unclassified and TF (bound by a
    transcription factor, but not accessible) imply none.
    """
    marks = set()
    for part in label.split(","):
        if part.startswith("High-"):
            marks.add(part[len("High-"):])
        elif part not in _NO_MARK:
            marks.add("DNase")
            if "ELS" in part:
                marks.add("H3K27ac")
            if "H3K4me3" in part or "PLS" in part:
                marks.add("H3K4me3")
            if "CTCF" in part:
                marks.add("CTCF")
    return marks


def _is_class(value):
    return all(part in _CLASS_PARTS for part in value.split(","))


def _rows(path):
    """(chromosome, start, end, other columns) of each region of a BED (plain or gzipped) or bigBed file."""
    with open(path, "rb") as fh:
        magic = fh.read(4)
    if magic in (b"\xeb\xf2\x89\x87", b"\x87\x89\xf2\xeb"):
        import pyBigWig
        with pyBigWig.open(path) as bb:
            for chromosome, size in bb.chroms().items():
                for start, end, rest in bb.entries(chromosome, 0, size) or ():
                    yield chromosome, start, end, rest.split("\t") if rest else []
        return
    with (gzip.open if magic[:2] == b"\x1f\x8b" else open)(path, "rt") as fh:
        for n, ln in enumerate(fh, 1):
            if not ln.strip() or ln.startswith(("#", "track", "browser")):
                continue
            f = ln.rstrip("\r\n").split("\t") if "\t" in ln else ln.split()
            try:
                start, end = int(f[1]), int(f[2])
            except (IndexError, ValueError):
                raise ValueError("%s, line %d: expected chromosome, start and end" % (path, n))
            yield f[0], start, end, f[3:]


class Annotation:
    """Regions of an annotation file; `marks` gives what a peak overlaps."""

    def __init__(self, path):
        rows, columns, is_class = [], None, {}
        for chromosome, start, end, rest in _rows(path):
            for v in rest if columns is None else [rest[i] for i in columns if i < len(rest)]:
                if v not in is_class:
                    is_class[v] = _is_class(v)
            if columns is None:
                columns = [i for i, v in enumerate(rest) if is_class[v]]
            columns = [i for i in columns if i < len(rest) and is_class[rest[i]]]  # still nothing but classes
            rows.append((chromosome, start, end, rest[0] if rest else "", {i: rest[i] for i in columns}))
        if not rows:
            raise ValueError("%s has no regions" % path)
        self.has_classes = bool(columns)
        marks_of = {}
        regions = {}
        for chromosome, start, end, name, classes in rows:
            if self.has_classes:
                label = classes[columns[0]]
                if label not in marks_of:
                    marks_of[label] = class_marks(label)
                marks = marks_of[label]
            else:
                marks = {name} if name not in ("", ".") else {UNNAMED}
            if marks:
                regions.setdefault(chromosome, []).append((start, end, marks))
        self.n_regions = sum(len(v) for v in regions.values())
        self._regions = {}
        for chromosome, v in regions.items():
            v.sort(key=lambda r: r[:2])
            ends = np.array([r[1] for r in v])
            # regions may overlap or be nested: the running maximum tells where overlaps can start
            self._regions[chromosome] = (np.array([r[0] for r in v]), ends, np.maximum.accumulate(ends), [r[2] for r in v])
        self.chromosomes = set(self._regions)

    def marks(self, chromosome, start, end):
        """Marks of the regions that overlap [start, end), sorted and comma-separated; "." if there are none."""
        if chromosome not in self._regions:
            return "."
        starts, ends, max_ends, marks = self._regions[chromosome]
        found = set()
        for i in range(np.searchsorted(max_ends, start, "right"), np.searchsorted(starts, end)):
            if ends[i] > start:
                found |= marks[i]
        return ",".join(sorted(found)) if found else "."
