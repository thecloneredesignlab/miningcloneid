"""Verify the final four-readout interval ledger and its local HTML."""

import argparse
from collections import Counter
from hashlib import sha256
from html.parser import HTMLParser
from pathlib import Path
import re
from urllib.parse import unquote, urlsplit

from records import digest, read, write
from support_bootstrap import TOTAL, summary


class Report(HTMLParser):
    def __init__(self, value):
        super().__init__()
        self.ids = set()
        self.references = set()
        self.flow = set()
        self.profiles = 0
        self.feed(value)

    def handle_starttag(self, tag, attrs):
        a = dict(attrs)
        assert tag not in {"script", "iframe", "object", "applet"}
        assert not any(k.startswith("on") for k in a)
        if "id" in a:
            assert a["id"] not in self.ids
            self.ids.add(a["id"])
        if "href" in a:
            self.references.add(a["href"])
        if "data-flow" in a:
            self.flow.add(a["data-flow"])
        if a.get("class") == "card":
            self.profiles += 1


def verify(source, run, html):
    checks = []

    def check(label, condition):
        if not condition:
            raise AssertionError(label)
        checks.append(dict(check=label, passed=True))

    receipts = read(run / "input_receipt.tsv")
    check(
        "Source input hashes match",
        all(digest(source / r["source"]) == r["sha256"] for r in receipts),
    )
    seeds = set()
    expected_flow = None
    for design in sorted((run / "anchors").glob("*/design.tsv")):
        a = design.parent
        (d,) = read(design)
        entries = read(a / "seeds.tsv")
        check(
            a.name + " seed and generator receipts",
            len(entries) == TOTAL
            and digest(a / "seeds.tsv") == d["seed_hash"]
            and digest(a / "generator.tsv") == d["generator_hash"],
        )
        local_seeds = {x["entropy"] for x in entries}
        assert len(local_seeds) == TOTAL and not (local_seeds & seeds)
        seeds.update(local_seeds)
        expected_flow = d["flow_hash"] if expected_flow is None else expected_flow
        assert d["flow_hash"] == expected_flow and d["nflow"] == "16"
        for file in a.glob("draws/*/pair.tsv"):
            (row,) = read(file)
            assert int(file.parent.name) == int(row["replicate"])
            assert digest(file.parent / "observations.tsv") == row["dataset_hash"]
            assert row["flow_hash"] == expected_flow and int(row["optimizations"]) <= 6
            if row.get("recovery_optimizations"):
                before, = read(file.parent / "pair_before_recovery.tsv")
                assert before["status"] == "unresolved" and before["dataset_hash"] == row["dataset_hash"]
                assert int(row["recovery_optimizations"]) <= 2
            if row["status"] == "verified":
                assert row["nested"] == "True" and float(row["replay_error"]) < 1e-6
                assert row["restricted_reproduced"] == row["unrestricted_reproduced"] == "True"
        if (a / "calibration.tsv").exists():
            (stored,) = read(a / "calibration.tsv")
            current = summary(a)
            assert {k: str(v) for k, v in current.items()} == stored
    directions = read(run / "endpoint_status.tsv")
    intervals = read(run / "interval_summary.tsv")
    check(
        "Fourteen parameters and both directions present",
        len(intervals) == 14
        and len(directions) == 28
        and list(Counter(r["parameter"] for r in directions).values()) == [2] * 14,
    )
    check(
        "Statistical brackets meet the registered width",
        all(
            float(x["width"]) <= 0.02000001
            for x in directions
            if x["status"] == "Statistical endpoint bracket"
        ),
    )
    text = html.read_text(encoding="utf-8")
    page = Report(text)
    check(
        "Report embeds all mechanism profiles",
        page.profiles == 14 and text.count("data-event=") == 225,
    )
    flow = {r["sample"] for r in read(source / "inputs/flow.tsv") if r["series"] == "linked"}
    check(
        "Only the linked flow profiles are in the primary calendar",
        page.flow == flow and len(flow) == 16,
    )
    for href in page.references:
        url = urlsplit(href)
        assert not url.netloc and not url.scheme and not url.query
        if url.path:
            dest = (html.parent / unquote(url.path)).resolve()
            assert dest.is_relative_to(html.parent.resolve()) and dest.is_file(), href
        else:
            assert url.fragment in page.ids, href
    check("All anchors and local evidence links resolve", True)
    check(
        "English anonymous static report",
        not re.search(
            r"/Users/|\bnoemi\b|\btao\b|mailto:|application/json|\bjavascript:|[\u3400-\u9fff]",
            text,
            re.I,
        )
        and not any(
            f.suffix.lower() in (".js", ".java", ".json", ".jsonl", ".jar")
            for f in run.rglob("*")
            if f.is_file()
        ),
    )
    write(run / "delivery_checks.tsv", checks)
    write(
        run / "result_hashes.tsv",
        [
            dict(file=str(f.relative_to(run)), sha256=digest(f))
            for f in sorted(run.rglob("*.tsv"))
            if f.name != "result_hashes.tsv"
        ]
        + [dict(file=html.name, sha256=sha256(html.read_bytes()).hexdigest())],
    )
    print(f"{len(checks)} support delivery checks passed", flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    for item in ("source", "run", "html"):
        ap.add_argument(item, type=Path)
    args = ap.parse_args()
    verify(args.source.resolve(), args.run.resolve(), args.html.resolve())
