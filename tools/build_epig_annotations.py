#!/usr/bin/env python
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
Build pints/epig_annotations.json, the biosamples of --epig-annotation, from the ENCODE portal.

The table has the released ENCODE v4 cCREs of each biosample, for GRCh38 and mm10, and keeps the ENCODE v3 (GRCh38)
entries of the current table as they are, for `v3:<biosample>`. A biosample (an ontology term name, case does not matter)
with more than one annotation gets the one from untreated cells, then one with DNase-seq (ENCODE also classifies
biosamples from ChIP-seq alone), then the one with the most marks among DNase, H3K4me3, H3K27ac and CTCF, then the
latest released, then the lowest accession. Each pick is logged.

    python tools/build_epig_annotations.py            # writes pints/epig_annotations.json
    python tools/build_epig_annotations.py -o x.json  # elsewhere
"""
import argparse
import datetime
import json
import logging
import os
import sys
import time
import urllib.error
import urllib.parse
import urllib.request

PORTAL = "https://www.encodeproject.org"
ASSEMBLIES = ("GRCh38", "mm10")
GENERIC = {"GRCh38": "Human (generic)", "mm10": "Mouse (generic)"}  # the biosample-agnostic registries
MARKS = ("CTCF", "DNase", "H3K27ac", "H3K4me3")
CHIP_ASSAYS = ("ChIP-seq", "Mint-ChIP-seq")
TABLE = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "pints", "epig_annotations.json")
_BATCH = 100  # accessions per search
logger = logging.getLogger("build_epig_annotations")


def search(params, fields):
    """@graph of a portal search (all hits)."""
    query = list(params) + [("limit", "all"), ("format", "json")] + [("field", f) for f in fields]
    url = PORTAL + "/search/?" + urllib.parse.urlencode(query)
    for attempt in range(4):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers={"Accept": "application/json"}),
                                        timeout=120) as response:
                return json.load(response)["@graph"]
        except urllib.error.HTTPError as ex:
            if ex.code == 404:  # a search with no hits
                return []
            if attempt == 3:
                raise
        except (urllib.error.URLError, TimeoutError):
            if attempt == 3:
                raise
        time.sleep(2 ** attempt)


def fetch_annotations():
    """Released ENCODE v4 cCRE annotations of both assemblies."""
    return search([("type", "Annotation"), ("annotation_type", "candidate Cis-Regulatory Elements"),
                   ("encyclopedia_version", "ENCODE v4"), ("status", "released")] +
                  [("assembly", a) for a in ASSEMBLIES],
                  ["accession", "assembly", "description", "date_released", "biosample_ontology.term_name",
                   "experimental_input", "files.accession", "files.file_format", "files.status", "files.output_type"])


def fetch_experiments(accessions):
    """Accession -> experiment (assay, target, treatments, biosample) of input experiments."""
    accessions = sorted(set(accessions))
    found = {}
    for i in range(0, len(accessions), _BATCH):
        for e in search([("type", "Experiment")] + [("accession", a) for a in accessions[i:i + _BATCH]],
                        ["accession", "assay_term_name", "target.label", "biosample_summary",
                         "replicates.library.biosample.treatments.treatment_term_name"]):
            found[e["accession"]] = e
    return found


def _accession(at_id):
    return at_id.rstrip("/").rsplit("/", 1)[-1]


def experiment_mark(experiment):
    """The mark an input experiment gives, or None."""
    if experiment.get("assay_term_name") == "DNase-seq":
        return "DNase"
    target = (experiment.get("target") or {}).get("label")
    return target if experiment.get("assay_term_name") in CHIP_ASSAYS and target in MARKS else None


def is_treated(experiment):
    return any(r.get("library", {}).get("biosample", {}).get("treatments") for r in experiment.get("replicates", []))


def bigbed_url(annotation):
    """URL of the released cCRE bigBed of an annotation, "" if it has none."""
    for f in annotation.get("files", []):
        if f.get("file_format") == "bigBed" and f.get("status") == "released" and \
                f.get("output_type") == "candidate Cis-Regulatory Elements":
            return "%s/files/%s/@@download/%s.bigBed" % (PORTAL, f["accession"], f["accession"])
    return ""


def choose(annotations, experiments):
    """assembly -> biosample -> entry, one annotation per biosample (see the module's docstring)."""
    candidates = {a: {} for a in ASSEMBLIES}
    for annotation in annotations:
        assembly = next((a for a in annotation.get("assembly", []) if a in candidates), None)
        url = bigbed_url(annotation)
        if assembly is None or not url:
            logger.warning("%s: no assembly of %s or no released bigBed; left out", annotation["accession"], ASSEMBLIES)
            continue
        term = (annotation.get("biosample_ontology") or {}).get("term_name")
        inputs = [experiments.get(_accession(e)) for e in annotation.get("experimental_input", [])]
        if term is None:  # the biosample-agnostic registry, built from all biosamples
            if "agnostic" not in annotation.get("description", ""):
                logger.warning("%s has no biosample; left out", annotation["accession"])
                continue
            name, marks, treated, summary = GENERIC[assembly], set(MARKS), False, annotation["description"]
        else:
            if None in inputs or not inputs:
                logger.warning("%s: input experiments not found; left out", annotation["accession"])
                continue
            name = term.strip()
            marks = {m for m in map(experiment_mark, inputs) if m}
            treated = any(map(is_treated, inputs)) or "(treated)" in annotation.get("description", "")
            summary = next((e.get("biosample_summary") for e in inputs if experiment_mark(e) == "DNase"),
                           inputs[0].get("biosample_summary", ""))
        if not marks:
            logger.warning("%s (%s) has none of %s as input; left out", annotation["accession"], name, MARKS)
            continue
        key = (treated, "DNase" not in marks, -len(marks), _negated_date(annotation.get("date_released", "")),
               annotation["accession"])
        entry = {"url": url, "marks": sorted(marks), "annotation": annotation["accession"], "biosample": summary}
        candidates[assembly].setdefault(name.lower(), []).append((key, name, entry))
    table = {}
    for assembly, by_name in candidates.items():
        table[assembly] = {}
        for options in by_name.values():
            options.sort(key=lambda o: o[0])
            _, name, entry = options[0]
            if name.lower().startswith("v3:"):
                raise ValueError("biosample %r looks like a v3: name" % name)
            table[assembly][name] = entry
            if len(options) > 1:
                logger.info("%s %s: %s (%s; %s) of %d annotations", assembly, name, entry["annotation"],
                            entry["biosample"], "+".join(entry["marks"]), len(options))
        table[assembly] = dict(sorted(table[assembly].items(), key=lambda kv: kv[0].lower()))
    return table


def _negated_date(date):
    """Sorts later dates first."""
    try:
        return -datetime.date.fromisoformat(date).toordinal()
    except ValueError:
        return 0


def v3_entries(old):
    """GRCh38 -> biosample -> entry of the v3 table, from a table in either layout (the old one: biosample -> URL)."""
    if "v3" in old:
        return old["v3"]
    return {"GRCh38": {name: {"url": url} for name, url in sorted(old.items(), key=lambda kv: kv[0].lower())}}


def build(annotations, experiments, old):
    return {
        "about": "Biosamples of --epig-annotation: version -> assembly -> biosample -> its ENCODE cCREs. v4 is "
                 "made by tools/build_epig_annotations.py from the ENCODE portal; v3 is kept as it was.",
        "built": datetime.date.today().isoformat(),
        "v4": choose(annotations, experiments),
        "v3": v3_entries(old),
    }


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[1], formatter_class=argparse.RawTextHelpFormatter)
    parser.add_argument("-o", "--output", default=TABLE, help="where to write the table (default: %(default)s)")
    parser.add_argument("--old", default=TABLE, help="table whose v3 entries are kept (default: %(default)s)")
    args = parser.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
    with open(args.old, encoding="utf-8") as fh:
        old = json.load(fh)
    annotations = fetch_annotations()
    logger.info("%d ENCODE v4 cCRE annotations", len(annotations))
    experiments = fetch_experiments(_accession(e) for a in annotations for e in a.get("experimental_input", []))
    logger.info("%d input experiments", len(experiments))
    table = build(annotations, experiments, old)
    for version in ("v4", "v3"):
        for assembly, entries in table[version].items():
            logger.info("%s %s: %d biosamples", version, assembly, len(entries))
    with open(args.output + ".part", "w", encoding="utf-8") as fh:
        json.dump(table, fh, indent=1, ensure_ascii=False)
        fh.write("\n")
    os.replace(args.output + ".part", args.output)
    logger.info("Wrote %s", args.output)


if __name__ == "__main__":
    sys.exit(main())
