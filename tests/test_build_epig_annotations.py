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
"""tools/build_epig_annotations.py: which ENCODE annotation each biosample gets, from portal records (no network)."""
import json
import os
import sys

import pytest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "tools"))
import build_epig_annotations as b  # noqa: E402


def _experiment(accession, assay, target=None, treated=False, summary="Homo sapiens X"):
    e = {"accession": accession, "assay_term_name": assay, "biosample_summary": summary,
         "replicates": [{"library": {"biosample": {"treatments": [{"treatment_term_name": "drug"}] if treated else []}}}]}
    if target:
        e["target"] = {"label": target}
    return e


EXPERIMENTS = {e["accession"]: e for e in [
    _experiment("ENCSR000DN1", "DNase-seq"),
    _experiment("ENCSR000DN2", "DNase-seq", treated=True),
    _experiment("ENCSR000DN3", "DNase-seq", summary="Mus musculus liver tissue embryo (14.5 days)"),
    _experiment("ENCSR000K4A", "ChIP-seq", "H3K4me3"),
    _experiment("ENCSR000K27", "Mint-ChIP-seq", "H3K27ac"),
    _experiment("ENCSR000CTC", "ChIP-seq", "CTCF"),
    _experiment("ENCSR000POL", "ChIP-seq", "POLR2A"),
]}


def _annotation(accession, term, inputs, assembly="GRCh38", date="2022-12-20", description="", bigbed=True):
    a = {"accession": accession, "assembly": [assembly], "date_released": date, "description": description,
         "experimental_input": ["/experiments/%s/" % e for e in inputs],
         "files": [{"accession": "ENCFF" + accession[5:], "file_format": "bigBed" if bigbed else "bed",
                    "status": "released", "output_type": "candidate Cis-Regulatory Elements"}]}
    if term is not None:
        a["biosample_ontology"] = {"term_name": term}
    return a


def _pick(annotations):
    return b.choose(annotations, EXPERIMENTS)


def test_untreated_then_dnase_then_most_marks_then_latest():
    table = _pick([
        _annotation("ENCSR111AAA", "K562", ["ENCSR000DN2", "ENCSR000K4A", "ENCSR000K27", "ENCSR000CTC"]),  # treated
        _annotation("ENCSR222AAA", "K562", ["ENCSR000K4A", "ENCSR000K27", "ENCSR000CTC"]),  # no DNase-seq
        _annotation("ENCSR333AAA", "K562", ["ENCSR000DN1"]),
        _annotation("ENCSR444AAA", "k562", ["ENCSR000DN1", "ENCSR000K4A"], date="2020-01-01"),
        _annotation("ENCSR555AAA", "K562", ["ENCSR000DN1", "ENCSR000CTC"], date="2023-01-01"),
    ])
    assert list(table["GRCh38"]) == ["K562"]  # case does not make another biosample
    entry = table["GRCh38"]["K562"]
    assert entry == {"url": "https://www.encodeproject.org/files/ENCFF555AAA/@@download/ENCFF555AAA.bigBed",
                     "marks": ["CTCF", "DNase"], "annotation": "ENCSR555AAA", "biosample": "Homo sapiens X"}


def test_without_dnase_seq_the_chip_marks_are_listed():
    table = _pick([_annotation("ENCSR222AAA", "liver", ["ENCSR000K4A", "ENCSR000K27", "ENCSR000POL"])])
    assert table["GRCh38"]["liver"]["marks"] == ["H3K27ac", "H3K4me3"]  # Mint-ChIP-seq counts; POLR2A does not


def test_annotations_that_cannot_be_used_are_left_out():
    table = _pick([
        _annotation("ENCSR111AAA", "A", ["ENCSR000POL"]),  # none of the marks
        _annotation("ENCSR222AAA", "B", ["ENCSR000DN1"], bigbed=False),  # no bigBed
        _annotation("ENCSR333AAA", "C", ["ENCSR999XXX"]),  # input not found
        _annotation("ENCSR444AAA", "D", ["ENCSR000DN1"], assembly="hg19"),
    ])
    assert table == {"GRCh38": {}, "mm10": {}}


def test_assemblies_are_apart_and_agnostic_registries_are_generic():
    table = _pick([
        _annotation("ENCSR111AAA", "liver", ["ENCSR000DN1"]),
        _annotation("ENCSR222AAA", "liver", ["ENCSR000DN3"], assembly="mm10"),
        _annotation("ENCSR333AAA", None, [], assembly="mm10", description="agnostic candidate Cis-Regulatory Elements"),
        _annotation("ENCSR444AAA", None, []),  # neither a biosample nor agnostic
    ])
    assert table["GRCh38"]["liver"]["annotation"] == "ENCSR111AAA" and list(table["GRCh38"]) == ["liver"]
    assert table["mm10"]["liver"]["biosample"] == "Mus musculus liver tissue embryo (14.5 days)"
    assert table["mm10"]["Mouse (generic)"]["marks"] == list(b.MARKS)


def test_v3_entries_are_kept():
    old = {"K562": "https://e/ENCFF948HPU.bigBed", "A549": "https://e/ENCFF278KKV.bigBed"}
    table = b.build([], {}, old)
    assert table["v3"] == {"GRCh38": {"A549": {"url": "https://e/ENCFF278KKV.bigBed"},
                                      "K562": {"url": "https://e/ENCFF948HPU.bigBed"}}}
    assert b.build([], {}, json.loads(json.dumps(table)))["v3"] == table["v3"]  # from a table of the new layout


def test_a_name_like_a_version_prefix_is_refused():
    with pytest.raises(ValueError):
        _pick([_annotation("ENCSR111AAA", "v3:K562", ["ENCSR000DN1"])])
