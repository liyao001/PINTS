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
"""--epig-annotation: local files are used as they are; biosamples come from a list of URLs, or are skipped."""
import filecmp
import gzip
import logging
import os
import re
import socket
import urllib.error
import urllib.request

import pytest

import pints.calling_engine as ce
from pints import epig_annotation as ea

DATASETS = os.path.join(os.path.dirname(os.path.abspath(__file__)), "datasets")
LOCAL_BIGBED = os.path.join(DATASETS, "ENCFF948HPU.bigBed")
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def _server_down(*args, **kwargs):
    raise urllib.error.HTTPError(ea.find_url("K562"), 502, "Bad Gateway", {}, None)


def _no_network(*args, **kwargs):
    raise AssertionError("nothing should be downloaded")


def test_local_file_is_used_without_the_server(monkeypatch):
    monkeypatch.setattr(urllib.request, "urlretrieve", _no_network)
    assert ce.get_epig_annotation(LOCAL_BIGBED, "/nonexistent/prefix") == LOCAL_BIGBED


@pytest.mark.parametrize("version, assembly, n", [("v4", "GRCh38", 400), ("v4", "mm10", 80), ("v3", "GRCh38", 170)])
def test_list_of_biosamples(version, assembly, n):
    urls = ea.biosample_urls(assembly, version)
    assert len(urls) > n and len({name.lower() for name in urls}) == len(urls)
    # a few cell lines have a "/" (NT2/D1): listed names are looked up before being taken for paths
    assert all(name == name.strip() and ":" not in name and not name.lower().endswith(ea._FILE_SUFFIXES)
               for name in urls)
    assert all(re.fullmatch(r"https://\S+/[^/\s]+\.(bigBed|bed|bed\.gz)", url) for url in urls.values())
    if version == "v4":
        assert all(set(e["marks"]) <= {"CTCF", "DNase", "H3K27ac", "H3K4me3"} and e["marks"]
                   for e in ea.biosamples(assembly, version).values())


def test_biosample_lookup():
    assert ea.find_url("k562") == ea.find_url(" K562 ") == ea.biosample_urls()["K562"]
    assert ea.find_url("K562") != ea.find_url("v3:K562") == ea.find_url("V3:k562") == \
        ea.biosample_urls("GRCh38", "v3")["K562"]
    assert ea.find_url("v3:K562").endswith("/ENCFF948HPU.bigBed")  # the file PINTS used before v4
    assert ea.find_url("liver", "mm10") and ea.find_url("liver", "mm10") != ea.find_url("liver", "hg38")
    assert ea.find_url("K562", "mm10") == ea.find_url("v3:liver", "mm10") == ea.find_url("v5:K562") == ""
    assert ea.find_url("Human (generic)") and ea.find_url("Mouse (generic)", "mm10")
    assert ea.find_url("nt2/d1") == ea.biosample_urls()["NT2/D1"]
    v3_like = ea.similar_biosamples("v3:K526")
    assert "v3:K562" in v3_like and all(n.startswith("v3:") for n in v3_like) and "K562" in ea.similar_biosamples("K526")


def test_download_uses_the_listed_url(monkeypatch, tmp_path):
    asked = []

    def download(url, filename):
        asked.append(url)
        with open(filename, "wb") as f:
            f.write(b"content")

    monkeypatch.setattr(urllib.request, "urlretrieve", download)
    prefix = str(tmp_path / "ft")
    for _ in range(2):  # the second time, the file is already there
        path = ce.get_epig_annotation("k562", prefix)
        assert path == prefix + "_" + ea.find_url("K562").rsplit("/", 1)[-1] and os.path.getsize(path) == 7
    assert asked == [ea.biosample_urls()["K562"]]


def test_server_error_skips_with_a_warning_and_restores_the_timeout(monkeypatch, caplog):
    monkeypatch.setattr(urllib.request, "urlretrieve", _server_down)
    before = socket.getdefaulttimeout()
    with caplog.at_level(logging.WARNING, logger="PINTS - Caller"):
        assert ce.get_epig_annotation("k562", "/nonexistent/prefix") == ""
    assert socket.getdefaulttimeout() == before
    assert any(r.levelno == logging.WARNING and "skipping epigenomic annotation" in r.getMessage()
               for r in caplog.records)


def test_unknown_biosample_skips_with_a_warning(monkeypatch, caplog):
    monkeypatch.setattr(urllib.request, "urlretrieve", _no_network)
    with caplog.at_level(logging.WARNING, logger="PINTS - Caller"):
        assert ce.get_epig_annotation("K526", "/nonexistent/prefix") == ""
    assert any("no epigenomic annotation for biosample K526" in r.getMessage() and "K562" in r.getMessage()
               for r in caplog.records)


def test_failed_download_leaves_no_file(monkeypatch, tmp_path):
    prefix = str(tmp_path / "ft")

    def broken_download(url, filename):
        with open(filename, "wb") as f:
            f.write(b"partial")
        raise urllib.error.URLError("connection reset")

    monkeypatch.setattr(urllib.request, "urlretrieve", broken_download)
    assert ce.get_epig_annotation("k562", prefix) == ""
    assert not os.path.exists(prefix + "_" + ea.find_url("K562").rsplit("/", 1)[-1])


def test_peak_calling_without_the_annotation_when_the_server_is_down(monkeypatch, tmp_path):
    """With the server down, --epig-annotation k562 gives the same peak files as a run without it."""
    monkeypatch.setattr(urllib.request, "urlretrieve", _server_down)
    args = dict(input_bam=None, bw_pl=(os.path.join(DATASETS, "pl.chr22.bw"),),
                bw_mn=(os.path.join(DATASETS, "mn.chr22.bw"),), output_dir=str(tmp_path), fdr_target=0.1,
                thread_n=4)
    ce.peak_calling(output_prefix="ea", epig_annotation="k562", **args)
    ce.peak_calling(output_prefix="plain", **args)
    for kind in ("bidirectional", "divergent", "unidirectional"):
        assert filecmp.cmp(tmp_path / f"ea_1_{kind}_peaks.bed", tmp_path / f"plain_1_{kind}_peaks.bed",
                           shallow=False), kind


def test_annotation_marks_are_sorted_and_reproducible(tmp_path):
    """Each peak's marks were joined in set order, which changes with the hash seed of the process."""
    import pyBigWig
    import subprocess
    import sys
    with pyBigWig.open(LOCAL_BIGBED) as bb:
        entries = bb.entries("chr22", 0, bb.chroms("chr22"))[:400]
    peaks = tmp_path / "peaks.bed"
    # peaks spanning a few neighbouring annotation records, so many get several marks
    peaks.write_text("".join(f"chr22\t{entries[i][0]}\t{entries[i + 3][1]}\tp{i}\t0\t+\n"
                             for i in range(0, len(entries) - 3, 4)))
    script = ("import shutil, sys; import pints.calling_engine as ce; shutil.copy(sys.argv[1], sys.argv[2]); "
              "ce.annotate_tre_with_epig_info(sys.argv[2], sys.argv[3])")
    outputs = []
    for seed in ("1", "2", "3"):
        out = tmp_path / f"annotated_{seed}.bed"
        env = dict(os.environ, PYTHONHASHSEED=seed,
                   PYTHONPATH=os.pathsep.join(filter(None, [ROOT, os.environ.get("PYTHONPATH")])))
        subprocess.run([sys.executable, "-c", script, str(peaks), str(out), LOCAL_BIGBED], check=True, env=env)
        outputs.append(out.read_text())
    assert outputs[0] == outputs[1] == outputs[2]
    marks = [line.split("\t")[-1] for line in outputs[0].splitlines()]
    multi = [m for m in marks if "," in m]
    assert len(multi) > 10
    assert all(m.split(",") == sorted(m.split(",")) for m in multi)


def test_missing_file_is_an_error_and_not_a_biosample(monkeypatch):
    monkeypatch.setattr(urllib.request, "urlretrieve", _no_network)
    for path in ("my_peaks.bed", "/nonexistent/my_peaks", "peaks.bed.gz"):
        with pytest.raises(FileNotFoundError):
            ce.get_epig_annotation(path, "/nonexistent/prefix")


def _annotation(tmp_path, text, name="a.bed", zipped=False):
    path = tmp_path / name
    path.write_bytes(gzip.compress(text.encode()) if zipped else text.encode())
    return ea.Annotation(str(path))


@pytest.mark.parametrize("zipped", [False, True])
def test_users_bed_file(tmp_path, zipped):
    a = _annotation(tmp_path, "# mine\ntrack name=x\nchr1\t100\t200\tATAC\t5\nchr1\t150\t160\tDNase\t5\n"
                              "chr1\t300\t400\t.\t5\n", zipped=zipped)
    assert not a.has_classes
    assert a.marks("chr1", 199, 250) == "ATAC"  # the nested region before it does not hide the long one
    assert a.marks("chr1", 155, 156) == "ATAC,DNase"
    assert a.marks("chr1", 200, 300) == "."  # half-open on both sides
    assert a.marks("chr1", 399, 500) == "annotated"
    assert a.marks("chr2", 100, 200) == "."


def test_bed_with_three_columns(tmp_path):
    assert _annotation(tmp_path, "1 100 200\n").marks("1", 0, 101) == "annotated"


def test_ccre_classes_are_recognised_in_any_column(tmp_path):
    a = _annotation(tmp_path, "chr1\t100\t200\tE1\tdELS,CTCF-bound\nchr1\t300\t400\tE2\tLow-DNase\n"
                              "chr1\t500\t600\tE3\tPLS\n")
    assert a.has_classes and a.n_regions == 2
    assert [a.marks("chr1", s, s + 50) for s in (100, 300, 500)] == ["CTCF,DNase,H3K27ac", ".", "DNase,H3K4me3"]


def test_a_column_with_other_values_is_not_a_class(tmp_path):
    a = _annotation(tmp_path, "chr1\t100\t200\tPLS\nchr1\t300\t400\tmy_site\n")
    assert not a.has_classes and a.marks("chr1", 100, 400) == "PLS,my_site"


@pytest.mark.parametrize("text", ["", "chr1\tstart\tend\n", "chr1\t5\n"])
def test_unusable_files_are_errors(tmp_path, text):
    with pytest.raises(ValueError):
        _annotation(tmp_path, text)


def test_classes_without_marks_support_nothing(tmp_path):
    a = _annotation(tmp_path, "chr1\t1\t9\tLow-DNase\nchr1\t10\t19\tUnclassified\nchr1\t20\t29\tTF\n")
    assert a.has_classes and a.n_regions == 0 and a.marks("chr1", 0, 30) == "."


@pytest.mark.parametrize("label, marks", [
    ("PLS", "DNase,H3K4me3"), ("pELS", "DNase,H3K27ac"), ("dELS,CTCF-bound", "CTCF,DNase,H3K27ac"),
    ("CA-H3K4me3", "DNase,H3K4me3"), ("CA-CTCF", "CTCF,DNase"), ("CTCF-only,CTCF-bound", "CTCF,DNase"),
    ("DNase-H3K4me3", "DNase,H3K4me3"),
    ("CA-TF", "DNase"), ("CA-only", "DNase"), ("CA", "DNase"), ("DNase-only", "DNase"),  # accessible, nothing else
    ("High-H3K4me3,High-H3K27ac", "H3K27ac,H3K4me3"), ("High-CTCF", "CTCF"),  # biosamples without DNase-seq
    ("Low-DNase", ""), ("Unclassified", ""), ("TF", ""), ("TF-only", "")])
def test_class_marks(label, marks):
    assert ",".join(sorted(ea.class_marks(label))) == marks


def test_marks_match_direct_bigbed_queries():
    """The regions are held in memory; bigBed queries, as used before, give the same marks."""
    import pyBigWig
    a = ea.Annotation(LOCAL_BIGBED)
    with pyBigWig.open(LOCAL_BIGBED) as bb:
        size, n = bb.chroms("chr22"), 0
        for start in range(10_000_000, size - 5000, 9973):
            marks = set()
            for hit in bb.entries("chr22", start, start + 700) or ():
                marks |= ea.class_marks(hit[2].split("\t")[-2])
            assert a.marks("chr22", start, start + 700) == (",".join(sorted(marks)) or ".")
            n += bool(marks)
    assert n > 50


def test_peak_calling_with_a_users_bed_file(tmp_path, caplog):
    """Added elements overlap the user's regions; a file with other chromosome names adds nothing, with a warning."""
    regions = [f"{c}\t{s}\t{s + 400}\tmine\n" for c in ("chr22",) for s in range(17_000_000, 50_000_000, 2000)]
    (tmp_path / "mine.bed").write_text("".join(regions))
    (tmp_path / "other.bed").write_text("".join(r.replace("chr22", "22", 1) for r in regions))
    args = dict(input_bam=None, bw_pl=(os.path.join(DATASETS, "pl.chr22.bw"),),
                bw_mn=(os.path.join(DATASETS, "mn.chr22.bw"),), output_dir=str(tmp_path), fdr_target=0.1,
                relaxed_fdr_target=0.3, thread_n=4)
    ce.peak_calling(output_prefix="plain", **args)
    ce.peak_calling(output_prefix="mine", epig_annotation=str(tmp_path / "mine.bed"), **args)
    with caplog.at_level(logging.WARNING, logger="PINTS - Caller"):
        ce.peak_calling(output_prefix="other", epig_annotation=str(tmp_path / "other.bed"), **args)
    assert any("chromosome names" in r.getMessage() for r in caplog.records)

    def rows(name):
        return [ln.split("\t") for ln in (tmp_path / f"{name}_1_bidirectional_peaks.bed").read_text().splitlines()]
    plain = [r[:6] for r in rows("plain")]
    mine = rows("mine")
    added = [r for r in mine if r[:6] not in plain]
    assert all(r in [m[:6] for m in mine] for r in plain)
    assert added and all(r[3] == "Marginal" and r[6] == "mine" for r in added)
    assert [r[:6] for r in rows("other")] == plain


def test_a_listed_name_with_a_slash_is_a_biosample(monkeypatch, tmp_path):
    monkeypatch.setattr(urllib.request, "urlretrieve", lambda url, filename: open(filename, "wb").close())
    assert ce.get_epig_annotation("NT2/D1", str(tmp_path / "ft")).endswith(ea.find_url("NT2/D1").rsplit("/", 1)[-1])


def _recording_download(asked):
    def download(url, filename):
        asked.append(url)
        open(filename, "wb").close()
    return download


def test_epig_genome_picks_the_mouse_biosample(monkeypatch, tmp_path):
    asked = []
    monkeypatch.setattr(urllib.request, "urlretrieve", _recording_download(asked))
    assert ce.get_epig_annotation("Liver", str(tmp_path / "m"), "mm10")
    assert ce.get_epig_annotation("liver", str(tmp_path / "h"))  # hg38 by default
    assert asked == [ea.find_url("liver", "mm10"), ea.find_url("liver", "hg38")] and asked[0] != asked[1]


def test_a_biosample_of_the_other_genome_is_pointed_out(monkeypatch, caplog):
    monkeypatch.setattr(urllib.request, "urlretrieve", _no_network)
    with caplog.at_level(logging.WARNING, logger="PINTS - Caller"):
        assert ce.get_epig_annotation("K562", "/nonexistent/prefix", "mm10") == ""
        assert ce.get_epig_annotation("v3:liver", "/nonexistent/prefix", "mm10") == ""
    messages = [r.getMessage() for r in caplog.records]
    assert any("K562 in mm10" in m and "listed for hg38 (--epig-genome)" in m for m in messages)
    assert any("no v3 epigenomic annotations for mm10" in m for m in messages)


def test_epig_genome_reaches_the_lookup(monkeypatch, tmp_path):
    """pints_caller --epig-genome mm10 -> peak_calling -> get_epig_annotation(..., "mm10")."""
    import runpy
    import sys

    class Stop(Exception):
        pass

    def lookup(source, output_dir, genome="hg38"):
        raise Stop(source, genome)

    def run(extra):
        captured = {}
        monkeypatch.setattr(ce, "peak_calling", lambda *a, **kw: captured.update(kw))
        monkeypatch.setattr(sys, "argv", ["pints_caller", "--bw-pl", LOCAL_BIGBED, "--bw-mn", LOCAL_BIGBED,
                                          "--save-to", str(tmp_path), "--file-prefix", "t", "--dont-check-updates",
                                          "--epig-annotation", "liver"] + extra)
        old_hook = sys.excepthook
        try:
            runpy.run_path(os.path.join(ROOT, "scripts", "pints_caller"), run_name="__main__")
        finally:
            sys.excepthook = old_hook
        return captured

    assert run([])["epig_genome"] == "hg38"
    kwargs = run(["--epig-genome", "mm10"])
    assert kwargs["epig_genome"] == "mm10"
    with pytest.raises(SystemExit):
        run(["--epig-genome", "hg19"])
    monkeypatch.undo()
    monkeypatch.setattr(ce, "get_epig_annotation", lookup)
    with pytest.raises(Stop) as stopped:
        ce.peak_calling(None, str(tmp_path), "t", bw_pl=(os.path.join(DATASETS, "pl.chr22.bw"),),
                        bw_mn=(os.path.join(DATASETS, "mn.chr22.bw"),), epig_annotation="liver", epig_genome="mm10")
    assert stopped.value.args == ("liver", "mm10")
