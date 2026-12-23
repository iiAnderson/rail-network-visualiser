"""Generate route maps for many stations in parallel. Resumable: stations that already have a
map are skipped, so you can stop it and run it again (or raise --top later to add more).

    python3 generate_all.py --patterns ../data/national_patterns.csv --tiplocs ../data/tiplocs.csv \
        --network ../data/nr_schematic.json --top 300 --workers 6

Stations are ranked by how many trains an hour call there (busiest first) and the busiest --top
that have at least --min-tph are drawn. Besides the SVGs, the output folder gets index.html (a
station selector), stations.js (its station list) and manifest.json (per-map results).
"""
import argparse
import collections
import json
import multiprocessing as mp
import os
import re
import time
import traceback

import hub_map as hm
import station_route_map as base

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = NR = None  # set before the pool is created so forked workers inherit them
OUT = None
SINGLE = False


def rank_stations(data):
    """Trains per hour (each way) calling at each station inside the daytime window."""
    lo, hi = base.WINDOW
    slots = data.days * (hi - lo)
    calls = collections.Counter()
    for _toc, stops, times in data.services:
        for c, t in zip(stops, times):
            if lo <= int(t[:2]) < hi:
                calls[c] += 1
    return {c: n / slots / 2 for c, n in calls.items()}


def set_window(lo, hi):
    """Count calls from hour lo up to hour hi. Modules that imported WINDOW by name hold their own copy, so
    every loaded one is updated; set before the pool forks."""
    import sys
    assert 0 <= lo < hi <= 24, "window must be within 0-24"
    for m in list(sys.modules.values()):
        if getattr(m, "WINDOW", None) is not None and m.__name__ != __name__:
            m.WINDOW = (lo, hi)


def work(crs):
    started = time.time()
    try:
        if SINGLE:   # every grouped pattern on one page
            res = hm.build_map(DATA, NR, crs, verbose=False, mode="all")
            pages = [res] if res else []
        else:
            pages = hm.build_pages(DATA, NR, crs, verbose=False)
        if not pages:
            return crs, "no routes", None, time.time() - started
        for k, (svg, routes, spacing, report, omitted) in enumerate(pages):
            with open(os.path.join(OUT, crs + ("" if k == 0 else "_%d" % (k + 1)) + ".svg"), "w") as fh:
                fh.write(svg)
        svg, routes, spacing, report, omitted = pages[0]
        report = {k: v for k, v in report.items() if k != "where"}
        report.update(spacing=spacing, routes=len(routes), omitted=omitted, pages=len(pages),
                      page_routes=[len(p[1]) for p in pages],
                      page_reports=[{k: v for k, v in p[3].items() if k != "where"} for p in pages])
        return crs, "ok", report, time.time() - started
    except Exception:  # keep the batch going; the traceback is logged
        return crs, "error", traceback.format_exc(), time.time() - started


HUB_BOX = re.compile(r'<rect x="([-\d.]+)" y="([-\d.]+)" width="([\d.]+)" height="([\d.]+)" rx="15"')
VIEWBOX = re.compile(r'viewBox="([-\d.]+) ([-\d.]+) ([\d.]+) ([\d.]+)"')


_HUB_AT = {}   # (path, mtime) -> result: write_selector runs after every station, so without this a build re-reads
               # every SVG drawn so far each time (quadratic; hours for ~2,700 stations)


def hub_at(out, crs):
    """Where the station itself is on its map: [x, y] as fractions of the drawing, and the drawing's width in map
    units, so the viewer can open zoomed in on it. Read from the SVG (the hub is the one box drawn with rx=15)."""
    path = os.path.join(out, crs + ".svg")
    try:
        key = (path, os.path.getmtime(path))
    except OSError:
        return None
    if key not in _HUB_AT:
        _HUB_AT[key] = _read_hub_at(path)
    return _HUB_AT[key]


def _read_hub_at(path):
    try:
        head = open(path).read()
    except OSError:
        return None
    vb, hb = VIEWBOX.search(head), HUB_BOX.search(head)
    if not vb or not hb:
        return None
    x0, y0, w, h = map(float, vb.groups())
    hx, hy, hw, hh = map(float, hb.groups())
    return [round((hx + hw / 2 - x0) / w, 4), round((hy + hh / 2 - y0) / h, 4), round(w)]


def write_selector(manifest, tph, out=None):
    out = out or OUT
    rows = []
    for crs, m in manifest.items():
        rows.append({"crs": crs, "name": m["name"], "tph": round(tph.get(crs, 0), 1),
                     "routes": m.get("routes"), "spacing": m.get("spacing"),
                     "pages": m.get("pages", 1), "page_routes": m.get("page_routes"), "hub": hub_at(out, crs)})
    rows.sort(key=lambda r: -r["tph"])
    with open(os.path.join(out, "stations.js"), "w") as fh:
        fh.write("window.STATIONS = " + json.dumps(rows) + ";\n")
    with open(os.path.join(out, "manifest.json"), "w") as fh:
        json.dump(manifest, fh, indent=1)


def refresh_selector(out):
    """Rewrite stations.js for maps already drawn (keeps each station's tph from the current stations.js)."""
    old = open(os.path.join(out, "stations.js")).read()
    tph = {r["crs"]: r["tph"] for r in json.loads(old[old.index("["):old.rindex("]") + 1])}
    write_selector(json.load(open(os.path.join(out, "manifest.json"))), tph, out)


def write_viewer(out, maps_base="", site_head="", stations_v=""):
    """The station viewer (web/index.html) beside the maps. maps_base is where it finds them relative to itself;
    site_head is markup for its <head> when it is published as a page of rail.robbiea.co.uk (tools/site.sh), and
    stations_v a query string ("?v=<hash>") that makes a rebuilt stations.js a new URL there."""
    page = open(os.path.join(HERE, "..", "web", "index.html")).read()
    page = page.replace("__MAPS_BASE__", maps_base).replace("<!--site-head-->", site_head)
    page = page.replace("__STATIONS_V__", stations_v)
    with open(os.path.join(out, "index.html"), "w") as fh:
        fh.write(page)


def main():
    global DATA, NR, OUT, SINGLE
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--patterns", required=True)
    ap.add_argument("--tiplocs", required=True)
    ap.add_argument("--network", default=None, help="nr_schematic.json (optional)")
    ap.add_argument("--out", default=os.path.join(HERE, "..", "maps"))
    ap.add_argument("--top", type=int, default=300, help="how many of the busiest stations to draw")
    ap.add_argument("--min-tph", type=float, default=2.0, help="ignore stations with fewer calling trains/hour")
    ap.add_argument("--workers", type=int, default=max(1, (os.cpu_count() or 2) - 2))
    ap.add_argument("--stations", nargs="*", help="draw exactly these CRS codes instead of ranking")
    ap.add_argument("--timeout", type=float, default=20, help="minutes before one station is given up on")
    ap.add_argument("--force", action="store_true", help="redraw maps that already exist")
    ap.add_argument("--engine", choices=[e[0] for e in hm.ENGINES], default="old",
                    help="evidence: take stations between two stops from other services' calling patterns, then the PDF")
    ap.add_argument("--single", action="store_true", help="one page per station with every service pattern on it")
    ap.add_argument("--window", default=None, metavar="FROM-TO",
                    help="hours of the day whose calls count, e.g. 6-23 (default %d-%d)" % base.WINDOW)
    a = ap.parse_args()

    if a.window:
        set_window(*(int(h) for h in a.window.split("-")))
    SINGLE = a.single
    hm.set_engine(hm.engine(a.engine))
    OUT = os.path.abspath(a.out)
    os.makedirs(OUT, exist_ok=True)
    write_viewer(OUT)
    DATA = base.Data(a.patterns, a.tiplocs)
    NR = hm.load_network(a.network, DATA)

    tph = rank_stations(DATA)
    if a.stations:
        todo = list(a.stations)
    else:
        ranked = sorted(tph, key=lambda c: -tph[c])
        todo = [c for c in ranked if tph[c] >= a.min_tph and c in DATA.names][: a.top]
    manifest_path = os.path.join(OUT, "manifest.json")
    manifest = json.load(open(manifest_path)) if os.path.exists(manifest_path) else {}
    if not a.force:
        todo = [c for c in todo if not os.path.exists(os.path.join(OUT, c + ".svg"))]
    print("%d stations to draw (%d already done), %d workers" % (len(todo), len(manifest), a.workers), flush=True)
    write_selector(manifest, tph)

    t0, done, failed = time.time(), 0, []
    ctx = mp.get_context("fork")
    queue = ctx.Queue()

    def child(crs):
        queue.put(work(crs))

    pending, running = list(todo), {}   # crs -> (process, started)
    while pending or running:
        while pending and len(running) < a.workers:
            crs = pending.pop(0)
            p = ctx.Process(target=child, args=(crs,), daemon=True)
            p.start()
            running[crs] = (p, time.time())
        try:
            crs, status, info, secs = queue.get(timeout=5)
            running.pop(crs)[0].join()
        except Exception:  # nothing finished yet: look for crashed or runaway workers
            for crs, (p, started) in list(running.items()):
                if not p.is_alive() and queue.empty():
                    status, info = "crashed (exit %s)" % p.exitcode, None
                elif time.time() - started > a.timeout * 60:
                    p.kill()
                    status, info = "timed out", None
                else:
                    continue
                running.pop(crs)
                done += 1
                failed.append((crs, status))
                print("[%d/%d] %s %s" % (done, len(todo), crs, status), flush=True)
            continue
        done += 1
        if status == "ok":
            manifest[crs] = dict(info, name=DATA.names.get(crs, crs))
            write_selector(manifest, tph)
            print("[%d/%d] %s %-28s %5.0fs  spacing %s  %s" % (
                done, len(todo), crs, DATA.names.get(crs, crs)[:28], secs, info["spacing"],
                {k: v for k, v in info.items() if k in ("label_collision", "crossings", "dot_on_line", "branch_overlap", "retrace")}),
                flush=True)
        else:
            failed.append((crs, status))
            print("[%d/%d] %s %s%s" % (done, len(todo), crs, status, "" if status == "no routes" else "\n" + str(info)),
                  flush=True)
    print("finished %d maps in %.0f min; %d skipped/failed: %s" % (
        done - len(failed), (time.time() - t0) / 60, len(failed), failed[:20]), flush=True)


if __name__ == "__main__":
    main()
