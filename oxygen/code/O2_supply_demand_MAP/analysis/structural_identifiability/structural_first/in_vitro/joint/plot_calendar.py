"""Render the plotted culture calendar from the frozen observation manifest."""

from collections import defaultdict, Counter
from datetime import datetime, timedelta
import argparse
from pathlib import Path
from xml.etree import ElementTree as E
from records import read, write


def svg(parent, tag, **args):
    return E.SubElement(parent, tag, {k.replace("_", "-"): str(v) for k, v in args.items()})


def label(parent, x, y, text, size=12, **args):
    svg(parent, "text", x=x, y=y, font_size=size, **args).text = text


def render(run, path):
    data = run / "inputs"
    events = read(data / "events.tsv")
    flows = read(data / "flow.tsv")
    graph = read(data / "passages.tsv")
    per = defaultdict(set)
    rows = {}
    for r in events:
        per[r["event"]].add(r["modality"])
        rows[r["event"]] = r
    seeds = {
        r["confirmed_event_id"]: r
        for r in read(data / "specimens.tsv")
        if r["recorded_event_role"] == "seeding" and r["readout"] == "corrected_count"
    }
    dates = {e: datetime.fromisoformat(r["timestamp"]) for e, r in rows.items()}
    start = min(
        datetime.fromisoformat(r["timestamp_as_recorded"])
        for k, r in seeds.items()
        if k in {s["passage_id"] for s in graph}
    )
    end = max(dates.values())
    left, right = 164, 1320

    def xx(dt):
        return left + (right - left) * (dt - start).total_seconds() / (end - start).total_seconds()

    def yy(k):
        part = k.split("_NLS_")[1].split("_")
        lane = part[1]
        return (215 if part[0] == "2N" else 479) + {"dp": 70, "C": 0, "O1": 76, "O2": 152}[lane]

    root = E.Element(
        "svg",
        dict(
            xmlns="http://www.w3.org/2000/svg",
            width="1390",
            height="782",
            viewBox="0 0 1390 782",
            role="img",
        ),
    )
    root.set("font-family", "Arial, Helvetica, sans-serif")
    root.set("fill", "#223748")
    svg(root, "title").text = "Culture observation sources after adding flow cytometry"
    svg(root, "desc").text = (
        "Documented count, death and chromosome collection dates. Each flow symbol is placed conditionally at the last harvest of its passage, before transfer."
    )
    svg(root, "rect", width=1390, height=782, fill="white")
    label(root, 34, 47, "Culture observation sources and harvest dates", 32, font_weight="bold")
    label(root, 35, 77, "SUM-159 cultures  ·  Calendar time  ·  Donor-linked passage history", 16)
    legend = [
        (38, "#304962", "Visible-object count (225)"),
        (287, "#007d7c", "Death fraction (195)"),
        (532, "#d07a16", "Chromosome counts (6)"),
        (802, "#76398f", "Flow, donor-linked (16)"),
        (1080, "white", "Flow, additional (4)"),
    ]
    for x, c, txt in legend:
        if txt.startswith("Flow"):
            svg(
                root,
                "polygon",
                points=f"{x+6},108 {x+13},115 {x+6},122 {x-1},115",
                fill="#ebd9f1" if c == "white" else c,
                stroke="#76398f",
                stroke_width=2,
            )
        elif txt.startswith("Chromosome"):
            svg(root, "rect", x=x, y=109, width=12, height=12, fill=c)
        else:
            svg(root, "circle", cx=x + 6, cy=115, r=6, fill=c)
        label(root, x + 19, 120, txt, 14)
    d = start.replace(day=1, hour=0, minute=0, second=0)
    while d <= end:
        if d >= start:
            x = xx(d)
            svg(root, "line", x1=x, x2=x, y1=158, y2=674, stroke="#e1e7e8")
            label(root, x, 150, d.strftime("%b %y"), 12, text_anchor="middle")
        d = (d.replace(day=28) + timedelta(days=4)).replace(day=1)
    for c, y in [("2N", 215), ("4N", 479)]:
        label(root, 34, y - 36, c + " starting background", 19, font_weight="bold")
        for l, offset in [("Control", 0), ("O1", 76), ("O2", 152)]:
            label(root, 81, y + offset + 5, l, 14)
    ends = defaultdict(list)
    for e, r in rows.items():
        ends[r["passage"]].append(dates[e])
    for r in graph:
        if r["donor_passage"] and r["donor_timestamp"]:
            ends[r["donor_passage"]].append(datetime.fromisoformat(r["donor_timestamp"]))
    for r in graph:
        node = r["passage_id"]
        endp = max(ends[node])
        y = yy(node)
        t = seeds.get(node)
        begin = datetime.fromisoformat(t["timestamp_as_recorded"]) if t else min(ends[node])
        x = xx(begin)
        x2 = xx(endp)
        svg(root, "line", x1=x, x2=x2, y1=y, y2=y, stroke="#9aaab1", stroke_width=2)
        if r["donor_passage"] and r["donor_timestamp"]:
            xp = xx(datetime.fromisoformat(r["donor_timestamp"]))
            svg(
                root,
                "line",
                x1=xp,
                y1=yy(r["donor_passage"]),
                x2=x,
                y2=y,
                stroke="#adb8bc",
                stroke_width=1,
            )
    ledger = []
    for e, r in sorted(rows.items(), key=lambda it: dates[it[0]]):
        x = xx(dates[e])
        y = yy(r["passage"])
        mods = per[e]
        g = svg(root, "g", data_event=e)
        svg(g, "title").text = e + " | " + r["timestamp"] + " | " + " / ".join(sorted(mods))
        svg(g, "circle", cx=x, cy=y, r=3.8, fill="#304962")
        if "death_fraction" in mods:
            svg(g, "circle", cx=x, cy=y - 8, r=3.2, fill="#007d7c")
        if "karyotype" in mods:
            svg(g, "rect", x=x - 4, y=y - 21, width=8, height=8, fill="#d07a16")
        ledger.append(
            dict(
                event=e,
                passage=r["passage"],
                time=r["timestamp"],
                measurements="|".join(sorted(mods)),
                flow="",
            )
        )
    for f in flows:
        x = xx(dates[f["event"]])
        y = yy(f["passage"]) + 10
        g = svg(root, "g", data_flow=f["sample"])
        svg(g, "title").text = (
            f["sample"] + " | " + f["event"] + " | " + f["harvest_time"] + " | " + f["series"]
        )
        svg(
            g,
            "polygon",
            points=" ".join(f"{x+dx},{y+dy}" for dx, dy in [(0, 0), (6, 6), (0, 12), (-6, 6)]),
            stroke="#76398f",
            stroke_width=2,
            fill="#76398f" if f["series"] == "linked" else "#ebd9f1",
        )
        label(g, x, y + 27, f["passage"].split("_")[-2], 9, text_anchor="middle", fill="#65277d")
        next(r for r in ledger if r["event"] == f["event"])["flow"] = f["series"]
    label(
        root,
        35,
        715,
        "Flow dates assume sampling at the last recorded harvest, before transfer. Pale diamonds identify four passages without a downstream donor reference.",
        14,
    )
    label(
        root,
        35,
        743,
        "Six chromosome harvests contain 104 sampled metaphases. Visible-object counts and classifier fractions retain their original denominators.",
        14,
    )
    E.ElementTree(root).write(path, encoding="utf-8", xml_declaration=True)
    actual = E.parse(path).getroot()
    assert len([q for q in actual.iter() if "data-event" in q.attrib]) == 225
    assert len([q for q in actual.iter() if "data-flow" in q.attrib]) == 20
    write(run / "calendar_events.tsv", ledger)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("run", type=Path)
    ap.add_argument("svg", type=Path)
    a = ap.parse_args()
    render(a.run, a.svg)
