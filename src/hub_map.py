"""Route map centred on a station, drawn to explicit rules.

    poetry run python3 hub_map.py BRI DON RDG --patterns national.csv --tiplocs tiplocs_geo.csv

Rules (each is measured; the report is printed per map and drives the spacing search):
  dots      one dot per route per station, never closer than DOT_GAP
  junctions only a station where two routes that both stop there go different ways is marked
            as an interchange; stations merely served by several routes are not
  lanes     parallel lanes, ordered by where each route goes next, so lines only change
            side where they diverge; no line runs under another
  crossings none, except inside the hub / interchange marks
  routes    drawn in full to their termini; stations no shown route stops at are omitted;
            at most MAX_ROUTES routes, near-identical patterns merged
The PDF route map (data/nr_schematic.json) is used only for topology: which stations a fast
service passes between two stops.
"""
import argparse
import collections
import copy
import math
import os

import numpy as np
import shapely
from shapely.geometry import LineString, Point, Polygon, box
from shapely.ops import nearest_points
from shapely.strtree import STRtree

import station_route_map as base
from station_route_map import (PALETTE, FONT, LINE_W, WINDOW, Data, add, badge, discover_routes, esc, f,
                               fmt_tph, label_candidate, layout, legend, route_tree_nodes, unit)
import nr_route_map as nrm

HERE = os.path.dirname(os.path.abspath(__file__))
SPACINGS = [250, 180, 130, 100, 80, 64, 52, 47]
MAX_ROUTES = 24      # upper bound (the palette size); in practice routes are added only while the map stays clean
CLEAN_MIN_TPH = 0.3   # the clean view only considers patterns at least this frequent
MIN_ROUTES = 6       # the busiest routes are always drawn
ROUTE_TOLERANCE = 1  # a further route may add at most this many rule failures
PROBE_SPACINGS = ((130, 80), (64, 170))  # (spacing, hub gap)
HUB_GAPS = (80, 170)
LABEL_MAX = 30.0  # a label may start at most this far from its own station's dots
MAJOR_TPH = 3.0   # an interchange capsule needs at least this many tph calling
DOT_R = 3.9
DOT_GAP = 8.4
base.PITCH = 9.5
PITCH = base.PITCH


NARROW, WIDE = set("iljtfrI.,'-() "), set("mwMW")


def text_w(txt, size, bold=False):
    """Estimated rendered width of a Helvetica-like string (a little generous, never short)."""
    w = sum(0.32 if c in NARROW else 0.88 if c in WIDE else 0.66 if c.isupper() else 0.58 for c in txt)
    return w * size * (1.07 if bold else 1.0) + 3


# ------------------------------------------------------------------ topology from the PDF
def load_network(path, data):
    """The PDF-derived network, or None (the map is then built from the services alone)."""
    path = path or os.path.join(HERE, "..", "data", "nr_schematic.json")
    if not os.path.exists(path):
        print("note: no network file at %s; fast services will not pick up stations they pass" % path)
        return None
    nr = nrm.Network(path)
    nr.build_anchors(data)
    return nr


DETOUR_MAX = 2.5   # a path more than this many times the straight line (plus 120 units) is not trusted


def detour(nr, p):
    """How much longer a graph path is than the straight line between its ends, as a ratio to the allowed
    length (above 1 means too long)."""
    a, b = nr.node[p[0]], nr.node[p[-1]]
    straight = math.hypot(a["x"] - b["x"], a["y"] - b["y"])
    run = sum(nr.adj[x][y] for x, y in zip(p, p[1:]))
    return run / (straight * 2.5 + 120) * DETOUR_MAX


PDF_FILTER = False    # insert stations other routes call at between two stops, else the PDF's, dropping those well off the straight line
EVIDENCE_DETOUR = 1.45  # an evidence chain longer than this times the straight line is another line (see evidence_chain)
EVIDENCE_PASSES = 4     # passes of refine_by_evidence (a stretch filled in from another route can fill in a third)
MERGE_SLACK = 0.03      # two stopping patterns between the same stations are one line if merged they are this close to as direct
SOON = 3                  # how many of its next stops a train is checked against (expand_via_pdf)
ON_THE_WAY = 1.08         # a station is on the way if passing it makes the hop at most this much longer
OFF_LINE_RATIO = 0.22  # (a station is off the line by more than this share of the hop ...
OFF_LINE_MIN = 900.0   # ... and by more than this many metres)


def evidence_chain(seqs, pos, k, a, c, xy=None, loops=False):
    """The stations between a and c that another route's timetable calls at, if any: real calling patterns are
    better evidence of the line a train takes than the PDF graph. A chain is judged whole by how direct it is
    (its length over the straight line, chain_ratio): one longer than EVIDENCE_DETOUR is another line that also
    links a and c (Leeds-York via Harrogate) and is not used. Of the rest the one with the most stations wins
    (a short chain is always nearly straight, so directness alone would pick it), then the more direct.
    seqs[j]: the stations of route j (its stops, or later its whole path); pos[j]: station -> index in seqs[j]."""
    cands = []
    for j, seq in enumerate(seqs):
        if j == k or a not in pos[j] or c not in pos[j]:
            continue
        i, m = pos[j][a], pos[j][c]
        if len(pos[j]) != len(seq):
            if not loops:
                continue   # a path still being filled in that repeats a station is no evidence of a corridor
            # real stops (loops=True): a loop service passes some stations twice: the shortest of its stretches between the two (the Kingston
            # loop is the only train that calls at every station from Putney to Richmond)
            i, m = min(((x, y) for x, s in enumerate(seq) if s == a for y, t in enumerate(seq) if t == c),
                       key=lambda xy_: abs(xy_[0] - xy_[1]))
        if abs(i - m) < 2:
            continue
        sub = seq[i:m + 1] if i < m else seq[m:i + 1][::-1]
        if len(set(sub)) == len(sub):
            cands.append((chain_ratio(xy, sub) if xy else 1.0, sub))
    cands = [(q, sub) for q, sub in cands if q <= EVIDENCE_DETOUR]
    return max(cands, key=lambda t: (len(t[1]), -t[0]))[1] if cands else None


def chain_ratio(xy, chain):
    """Length of a chain of stations over the straight line between its ends (stations without coordinates are
    skipped; 1.0 when too few have them)."""
    pts = [xy[s] for s in chain if s in xy]
    if len(pts) < 2:
        return 1.0
    run = sum(math.hypot(q[0] - p[0], q[1] - p[1]) for p, q in zip(pts, pts[1:]))
    return run / (math.hypot(pts[-1][0] - pts[0][0], pts[-1][1] - pts[0][1]) or 1.0)


def off_line(xy, a, c, b):
    """True if b, inserted between a and c, lies far to the side of the line from a to c, or beyond its ends: the PDF graph can
    link two stations the long way round (Clapham Junction to Vauxhall via Balham) and the train does not
    pass the stations on that detour. Stations without coordinates are kept."""
    if a not in xy or c not in xy or b not in xy:
        return False
    L = math.hypot(xy[c][0] - xy[a][0], xy[c][1] - xy[a][1]) or 1.0
    perp = abs((xy[b][0] - xy[a][0]) * (xy[c][1] - xy[a][1]) - (xy[b][1] - xy[a][1]) * (xy[c][0] - xy[a][0])) / L
    along = ((xy[b][0] - xy[a][0]) * (xy[c][0] - xy[a][0]) + (xy[b][1] - xy[a][1]) * (xy[c][1] - xy[a][1])) / L
    past = max(-along, along - L)   # beyond either end (West Ealing to Ealing Broadway via Acton Main Line)
    off = max(perp, past)
    return off > OFF_LINE_MIN and off > OFF_LINE_RATIO * L


def on_the_way(xy, a, b, c):
    """True if b lies between a and c: short of c, and going by it adds next to nothing. False without coordinates."""
    if not all(s in xy for s in (a, b, c)):
        return False
    if (xy[c][0] - xy[b][0]) * (xy[c][0] - xy[a][0]) + (xy[c][1] - xy[b][1]) * (xy[c][1] - xy[a][1]) <= 0:
        return False
    return chain_ratio(xy, [a, b, c]) <= ON_THE_WAY


def expand_via_pdf(routes, nr, data):
    """Insert, between two consecutive stops, the shown stations the service passes (per the PDF)."""
    if nr is None:
        for r in routes:
            r["path"] = list(r["seq"])
        close_triangles(routes, data)
        return
    universe = {c for r in routes for c in r["seq"]}
    node_of, crs_of = {}, {}
    for c in universe:
        n = nr.match(c, data.names.get(c, c), data)
        if n is not None and n not in crs_of:
            node_of[c], crs_of[n] = n, c
    pos = [{c: i for i, c in reversed(list(enumerate(r["seq"])))} for r in routes]
    for k, r in enumerate(routes):
        seq = r["seq"]
        out = [seq[0]]
        loop = len(set(seq)) != len(seq)
        for i, c in enumerate(seq[1:], 1):
            a = out[-1]
            # a train does not pass its next few stops on the way to this one, unless they really lie on the way
            # (Hampden Park, before and after the reversal at Eastbourne): given Edinburgh between Inverkeithing and
            # Haymarket, it would run out to Haymarket and back. Stops much later it may pass (out by Mortlake, round
            # by Hounslow and home by Barnes and Putney, which it also ran through on the way out)
            later = {b for b in seq[i + 1:i + 1 + SOON] if not on_the_way(data.xy, a, b, c)} if PDF_FILTER and not loop else set()
            last = None if PDF_FILTER and len(seq) - 1 > i + SOON else seq[-1]
            chain = evidence_chain([o["seq"] for o in routes], pos, k, a, c, data.xy, loops=True) if PDF_FILTER else None
            if chain and later & set(chain[1:-1]):
                chain = None
            if chain:   # another service really calls at these stations between a and c: take them all (dropping
                # some would join the ones kept by a line that is not there). A loop service (one that calls
                # somewhere twice) really does pass some stations twice, so it takes the chain whole.
                out += [cc for cc in chain[1:-1] if loop or (cc not in out and cc != c and cc != last)]
            elif a in node_of and c in node_of:
                p = nr.path(node_of[a], node_of[c])
                if p and detour(nr, p) > DETOUR_MAX:
                    p = None  # the graph only links these two the long way round (e.g. via Tube lines)
                if p and len(p) < 70:
                    for n in p[1:-1]:
                        cc = crs_of.get(n)
                        if cc and cc not in out and cc not in later and cc != c and cc != last and not (PDF_FILTER and off_line(data.xy, a, c, cc)):
                            out.append(cc)
            out.append(c)
        r["path"] = out
    if PDF_FILTER:
        refine_by_evidence(routes, data.xy)
    close_triangles(routes, data)


def refine_by_evidence(routes, xy):
    """Fill in each route's path from the other routes' paths, until nothing changes. The first pass takes
    chains from other routes' stops; a route that itself runs non-stop leaves a gap in such a chain (Gatwick
    Express given Purley, East Croydon, Clapham Junction from a semi-fast that does not stop at Balham), and
    drawn as it is the gap is a line that is not there (East Croydon-Clapham Junction, beside the real one).
    Here a gap between two consecutive path stations is filled from another path that has stations between
    them, judged by evidence_chain; a chain that would repeat a station already on the path is not used, except
    by a loop service (one whose stops repeat a station: Waterloo-Kingston-Waterloo passes Vauxhall both ways)."""
    for _ in range(EVIDENCE_PASSES):
        seqs = [r["path"] for r in routes]
        pos = [{c: i for i, c in reversed(list(enumerate(p)))} for p in seqs]
        changed = False
        for k, r in enumerate(routes):
            path = r["path"]
            loop = len(set(r["seq"])) != len(r["seq"])
            out = [path[0]]
            for c in path[1:]:
                a = out[-1]
                chain = evidence_chain(seqs, pos, k, a, c, xy)
                if chain and (loop or not set(chain[1:-1]) & set(path)):
                    out += chain[1:-1]
                    changed = True
                out.append(c)
            r["path"] = out
        if merge_stopping_patterns(routes, xy):
            changed = True
        if not changed:
            break


def merge_stopping_patterns(routes, xy, limit=500):
    """merge_one_stopping_pattern until none is left. Returns True if any path changed."""
    n = 0
    while n < limit and merge_one_stopping_pattern(routes, xy):
        n += 1
    return n > 0


def merge_one_stopping_pattern(routes, xy):
    """Two routes that both run from a to c with no station in common between them, each calling at stations the
    other passes, are one line with two stopping patterns (Garforth-East Garforth-Micklefield-York and
    Garforth-Church Fenton-York: both pass all four), unless a and c are joined by two lines. Merged in order
    along a->c, one line is about as direct as the more roundabout of the two, while two lines zig-zag between
    them; so the stretches are merged (in both routes) when the merged chain is within MERGE_SLACK of the less
    direct one and under EVIDENCE_DETOUR. Merges one stretch; returns True if it did."""
    for x in routes:
        for y in routes:
            if x is y:
                continue
            px, py = x["path"], y["path"]
            if len(set(px)) != len(px) or len(set(py)) != len(py):
                continue   # a route that calls somewhere twice is a loop, not a corridor
            ipy = {c: i for i, c in enumerate(py)}
            shared = [(i, c) for i, c in enumerate(px) if c in ipy]
            for (i, a), (k, c) in zip(shared, shared[1:]):
                ja, jc = ipy[a], ipy[c]
                if k - i < 2 or abs(jc - ja) < 2:
                    continue   # one of the two runs a-c without stopping: refine_by_evidence fills that in
                sx = px[i:k + 1]
                sy = py[ja:jc + 1] if ja < jc else py[jc:ja + 1][::-1]
                inner = set(sx[1:-1]) | set(sy[1:-1])
                if set(sx[1:-1]) & set(sy[1:-1]) or not all(s in xy for s in inner | {a, c}):
                    continue
                ax, ay = xy[a]
                dx, dy = xy[c][0] - ax, xy[c][1] - ay
                merged = [a] + sorted(inner, key=lambda s: (xy[s][0] - ax) * dx + (xy[s][1] - ay) * dy) + [c]
                q = chain_ratio(xy, merged)
                if q > EVIDENCE_DETOUR or q > max(chain_ratio(xy, sx), chain_ratio(xy, sy)) + MERGE_SLACK:
                    continue
                x["path"] = px[:i] + merged + px[k + 1:]
                y["path"] = (py[:ja] + merged + py[jc + 1:]) if ja < jc else (py[:jc] + merged[::-1] + py[ja + 1:])
                return True   # paths changed under the loops: the caller starts again
    return False


def close_triangles(routes, data):
    """If routes use a-b and b-c, a route going straight a->c passes b when b lies roughly between
    them (the PDF sometimes draws a bypass line past a station the train really goes through)."""
    xy = data.xy

    def dist(p, q):
        return math.hypot(xy[p][0] - xy[q][0], xy[p][1] - xy[q][1])

    def between(a, b, c):
        ax, ay, cx, cy = xy[a][0], xy[a][1], xy[c][0], xy[c][1]
        L2 = (cx - ax) ** 2 + (cy - ay) ** 2 or 1.0
        t = ((xy[b][0] - ax) * (cx - ax) + (xy[b][1] - ay) * (cy - ay)) / L2
        return -0.05 < t < 1.05

    for _ in range(4):
        edges = collections.defaultdict(set)
        for r in routes:
            for a, b in zip(r["path"], r["path"][1:]):
                edges[a].add(b)
                edges[b].add(a)
        changed = False
        for r in routes:
            out = [r["path"][0]]
            for i, c in enumerate(r["path"][1:], 1):
                a = out[-1]
                soon = [b for b in r["path"][i + 1:i + 1 + SOON] if not on_the_way(xy, a, b, c)] if PDF_FILTER else ()
                if a in xy and c in xy:
                    for b in sorted(edges[a] & edges[c]):   # (sorted: a set's order differs from run to run)
                        if b in xy and b not in out and b not in soon and b != c and b != r["path"][-1] \
                                and dist(a, b) + dist(b, c) <= 2.0 * dist(a, c) and between(a, b, c):
                            out.append(b)
                            changed = True
                            break
                out.append(c)
            r["path"] = out
        if not changed:
            break


# ------------------------------------------------------------------ geometry helpers
def cubic(p0, p1, p2, p3, t):
    a, b, c, d = (1 - t) ** 3, 3 * (1 - t) ** 2 * t, 3 * (1 - t) * t * t, t ** 3
    return (a * p0[0] + b * p1[0] + c * p2[0] + d * p3[0], a * p0[1] + b * p1[1] + c * p2[1] + d * p3[1])


def quad(p0, p1, p2, t):
    a, b, c = (1 - t) ** 2, 2 * (1 - t) * t, t * t
    return (a * p0[0] + b * p1[0] + c * p2[0], a * p0[1] + b * p1[1] + c * p2[1])


def path_geom(rid, nodes, off, P):
    """SVG path data plus a polyline sample of it (for crossing checks). Turns are collected first, then drawn:
    two corners that fall on one point and cancel out (a jog of zero length) are dropped, and a corner's radius
    shrinks to fit a short segment, so neither draws a zig-zag. (Blocks engine only for now: the tree engine's
    output stays as it was.)"""
    tidy = LAYOUT == "blocks"
    first = add(P[nodes[0]], off(rid, nodes[0], nodes[1]))
    end = add(P[nodes[-1]], off(rid, nodes[-2], nodes[-1]))
    ops = []      # ("L", point) | ("T", p1, c1, c2, e) | ("C", c, t1, t2)
    for i in range(1, len(nodes) - 1):
        a, v, b = nodes[i - 1], nodes[i], nodes[i + 1]
        o1, o2 = off(rid, a, v), off(rid, v, b)
        t1, t2 = unit(P[a], P[v]), unit(P[v], P[b])
        p1, p2 = add(P[v], o1), add(P[v], o2)
        cross = t1[0] * t2[1] - t1[1] * t2[0]
        if abs(cross) < 1e-6 and t1[0] * t2[0] + t1[1] * t2[1] < 0:
            # the route turns round here (out to a spur's end station and back): go all the way out
            ops.append(("L", p1))
            continue
        if abs(cross) < 1e-6:
            if abs(o1[0] - o2[0]) < 1e-6 and abs(o1[1] - o2[1]) < 1e-6:
                continue
            T = base.TRANSITION
            e = add(p2, t2, T)
            ops.append(("T", p1, add(p1, t1, T * 0.55), add(e, t2, -T * 0.55), e))
        else:
            ops.append(("C", base.intersect(p1, t1, p2, t2), t1, t2))
    # a jog that collapsed: two corners on one point, the second undoing the first
    k = 0
    while tidy and k + 1 < len(ops):
        x, y = ops[k], ops[k + 1]
        if x[0] == "C" and y[0] == "C" and math.dist(x[1], y[1]) < 0.5:
            if abs(x[2][0] - y[3][0]) < 1e-6 and abs(x[2][1] - y[3][1]) < 1e-6:
                del ops[k:k + 2]
            else:
                ops[k:k + 2] = [("C", x[1], x[2], y[3])]
            continue
        k += 1

    def exit_pt(o):
        return o[1] if o[0] in ("L", "C") else o[4]

    def entry_pt(o):
        return o[1]

    d = ["M%s %s" % (f(first[0]), f(first[1]))]
    pts = [first]
    for k, o in enumerate(ops):
        if o[0] == "L":
            d.append("L%s %s" % (f(o[1][0]), f(o[1][1])))
            pts.append(o[1])
        elif o[0] == "T":
            _, p1, c1, c2, e = o
            d.append("L%s %s C%s %s %s %s %s %s" % (f(p1[0]), f(p1[1]), f(c1[0]), f(c1[1]), f(c2[0]), f(c2[1]),
                                                   f(e[0]), f(e[1])))
            pts += [cubic(p1, c1, c2, e, j / 8) for j in range(9)]
        else:
            _, c, t1, t2 = o
            prev = exit_pt(ops[k - 1]) if k else first
            nxt = entry_pt(ops[k + 1]) if k + 1 < len(ops) else end
            # half a segment shared with another corner, all of one that runs straight to an end or transition
            r_in = math.dist(prev, c) * (0.5 if k and ops[k - 1][0] == "C" else 1.0)
            r_out = math.dist(c, nxt) * (0.5 if k + 1 < len(ops) and ops[k + 1][0] == "C" else 1.0)
            r = min(base.CORNER_R, r_in, r_out) if tidy else base.CORNER_R
            s_, e_ = add(c, t1, -r), add(c, t2, r)
            d.append("L%s %s Q%s %s %s %s" % (f(s_[0]), f(s_[1]), f(c[0]), f(c[1]), f(e_[0]), f(e_[1])))
            pts += [quad(s_, c, e_, j / 6) for j in range(7)]
    d.append("L%s %s" % (f(end[0]), f(end[1])))
    pts.append(end)
    return " ".join(d), pts


def safe_buffers(pts, radius, chunk=10):
    """Buffer a polyline in short pieces, splitting where it doubles back. GEOS can crash (not just
    raise) on long lines that retrace themselves, which would take a whole worker process down."""
    pieces, cur = [], [pts[0]]
    for i in range(1, len(pts)):
        cur.append(pts[i])
        reverses = False
        if i + 1 < len(pts):
            a = (pts[i][0] - pts[i - 1][0], pts[i][1] - pts[i - 1][1])
            b = (pts[i + 1][0] - pts[i][0], pts[i + 1][1] - pts[i][1])
            na, nb = math.hypot(*a), math.hypot(*b)
            reverses = na > 1e-9 and nb > 1e-9 and (a[0] * b[0] + a[1] * b[1]) / (na * nb) < -0.9
        if reverses or len(cur) >= chunk:
            pieces.append(cur)
            cur = [pts[i]]
    if len(cur) >= 2:
        pieces.append(cur)
    return [LineString(c).buffer(radius) for c in pieces if len(c) >= 2]


PAGE = ""   # " (page 2 of 3)" while a later page of a station is drawn
LAYOUT = "tree"   # "tree": spanning tree with patched loops; "blocks": cycles laid out as graphs (block_layout)


def render(data, hub, routes, spacing, hub_gap=80.0, loops=True, omitted=()):
    if LAYOUT == "blocks":
        import block_render
        return block_render.render(data, hub, routes, spacing, hub_gap, loops, omitted)
    base.SPACING = float(spacing)
    base.HUB_GAP = float(hub_gap)
    L = layout(routes, hub, data, loops)
    parent, children, P = L["parent"], L["children"], L["P"]
    chords = L["chords"]
    hub_r = L["hub_r"]
    for r in routes:
        tn = []
        for n in route_tree_nodes(r["path"], parent, chords):
            # an out-and-back detour is dropped only if the route does not stop at the station it visits
            if len(tn) >= 2 and tn[-2] == n and tn[-1] != hub and tn[-1] not in r["calls"]:
                tn.pop()
            else:
                tn.append(n)
        dn = [tn[0]]
        for a, b in zip(tn, tn[1:]):
            if parent.get(b) == a:
                seg = L["edge_path"][(a, b)]
            elif parent.get(a) == b:
                seg = L["edge_path"][(b, a)][::-1]
            else:  # a step along a drawn loop
                info = chords[frozenset((a, b))]
                seg = info["nodes"] if a == info["from"] else info["nodes"][::-1]
            dn += seg[1:]
        r["draw"], r["tree_nodes"] = dn, tn
    # a route that runs out along a branch and turns back on itself (instead of joining where the
    # branches meet) is a drawing failure; ends of a route are fine
    retrace = sum(1 for r in routes for i in range(1, len(r["tree_nodes"]) - 1)
                  if r["tree_nodes"][i - 1] == r["tree_nodes"][i + 1])
    if base.DEBUG_LOOPS:
        for r in routes:
            for i in range(1, len(r["tree_nodes"]) - 1):
                if r["tree_nodes"][i - 1] == r["tree_nodes"][i + 1]:
                    print("   retrace", r["id"], r["toc"], r["tree_nodes"][i - 1:i + 2], "path", [x for x in r["path"] if x in r["tree_nodes"][i - 1:i + 2]])

    pre, subtree, depth = {}, {}, {hub: 0}

    def dfs(u):
        pre[u] = len(pre)
        for c in children[u]:
            depth[c] = depth[u] + 1
        members = {u}
        for c in L["order"].get(u, []):
            members |= dfs(c)
        subtree[u] = members
        return members

    dfs(hub)

    canon, tree_of_draw = {}, {}
    all_paths = [(c, seq) for (p, c), seq in L["edge_path"].items()]
    all_paths += [(info["to"], info["nodes"]) for info in chords.values()]
    for c, seq in all_paths:
        for a, b in zip(seq, seq[1:]):
            canon[(a, b)] = canon[(b, a)] = (a, b)
            tree_of_draw[(a, b)] = (a, c) if b == "j:" + a else (None, c)
    lanes = {}
    for ab, (shared, c) in tree_of_draw.items():
        members = (subtree[shared] - {shared}) if shared else subtree[c]
        users = []
        for r in routes:
            dr = r["draw"]
            if any({dr[i], dr[i + 1]} == set(ab) for i in range(len(dr) - 1)):
                inside = [n for n in r["tree_nodes"] if n in members]
                if inside:
                    # rule: lane order follows where each route goes next. Compare the stations each route
                    # visits (outward, left to right), so routes that part and rejoin are ordered by the
                    # way they part, not by the station they both end at
                    seq = inside if depth[inside[0]] <= depth[inside[-1]] else inside[::-1]
                    users.append((tuple(pre[n] for n in seq), r["id"]))
        lanes[ab] = [rid for _, rid in sorted(users)]

    # lanes keep their absolute offset along a bundle (a route leaving just peels away; nothing
    # re-centres), so lines do not wiggle after a junction. Only the hub's edges are centred.
    # where a drawn loop rejoins, its lanes arrive on the side the bypass came from
    chord_hops = set()
    for key, info in chords.items():
        nd = info["nodes"]
        chord_hops |= {canon[(a, b)] for a, b in zip(nd[:-2], nd[1:-1])}
        merge = canon[(nd[-2], nd[-1])]
        first = canon[tuple(L["chord_first"][key])]
        hop_in = canon[(nd[-3], nd[-2])]
        if merge in lanes and hop_in in lanes and first in lanes:
            mine = [rid for rid in lanes[first] if rid in lanes[hop_in]]
            rest = [rid for rid in lanes[merge] if rid not in mine]
            lanes[merge] = mine + rest if L["chord_side"][key] > 0 else rest + mine
    end_edge = {}
    for ab in lanes:  # a merge point is "reached" by the main line, not the bypass
        if ab in chord_hops:
            end_edge[ab[1]] = ab
    for ab in lanes:
        if ab not in chord_hops:
            end_edge[ab[1]] = ab
    offs = {}

    def solve(ab):
        if ab in offs:
            return
        order = lanes[ab]
        n = len(order)
        par = end_edge.get(ab[0]) if ab[0] != hub else None
        if par is not None and par in lanes:
            solve(par)
            cur = {rid: offs[par][rid] for rid in order if rid in offs[par]}
            if len(cur) == n:
                offs[ab] = cur
                return
        offs[ab] = {rid: ((n - 1) / 2 - i) * PITCH for i, rid in enumerate(order)}

    for ab in lanes:
        solve(ab)
    ext = {ab: (min(o.values()), max(o.values())) for ab, o in offs.items() if o}

    def off(rid, a, b):
        ab = canon[(a, b)]
        s = offs[ab].get(rid)
        if s is None:  # route backtracks over this edge: park it outside the bundle
            s = ext[ab][1] + PITCH
        d = unit(P[ab[0]], P[ab[1]])
        return (d[1] * s, -d[0] * s)

    scene = {"P": P, "hub_r": hub_r, "off": off, "ext": ext, "lanes": lanes, "end_edge": end_edge,
             "is_leaf": lambda n: not children.get(n), "dirs": L["dir"], "retrace": retrace, "n_loops": len(chords),
             "junction_centres": []}
    return draw_scene(data, hub, routes, scene, spacing, omitted)


DOT_ON_LINE_WEIGHT = 3                       # what a dot left on a foreign line costs in hard() and failures
FOREIGN_CLEAR = DOT_R + LINE_W / 2 + 1.0   # a dot this close to a line's centre touches it
SLIDE_STEP, SLIDE_GAP = 2.0, 18.0           # how finely a station slides, and how near its neighbours it may go


def foreign_dots(routes, dots, route_line):
    """Stop dots that touch the drawn line of a route that does not pass the station: such a dot reads as a stop on
    that route. Measured on the lines as drawn (curves and lanes), not on the straight edges between stations.
    Returns [(station, dot's route, foreign route)]."""
    passes = collections.defaultdict(set)
    for r in routes:
        for n in r["draw"]:
            passes[n].add(r["id"])
    out = []
    for rid, n, pt in dots:
        p = Point(pt)
        for other, lss in route_line.items():
            if other in passes[n]:
                continue
            if any(ls.distance(p) < FOREIGN_CLEAR for ls in lss):
                out.append((n, rid, other))
    return out


def slide_off_foreign_lines(routes, dots, route_line, scene, hub):
    """Move stations whose dots touch a foreign route's line (foreign_dots) along their own straight stretch of
    line to the nearest spot where every dot is clear and none comes near another station's dots. Only a station
    with two drawn neighbours in a straight line is moved, so no line changes shape: the station, its dots and
    its label move, nothing else. Returns new positions {station: point}; empty if nothing could be moved."""
    P = scene["P"]
    adj = collections.defaultdict(set)
    for a, b in scene["lanes"]:
        adj[a].add(b)
        adj[b].add(a)
    moved = {}
    for n in dict.fromkeys(x[0] for x in foreign_dots(routes, dots, route_line)):
        if n == hub or n.startswith("j:") or len(adj[n]) != 2:
            continue
        a, b = sorted(adj[n])
        t1, t2 = unit(P[a], P[n]), unit(P[n], P[b])
        if abs(t1[0] * t2[1] - t1[1] * t2[0]) > 1e-3 or t1[0] * t2[0] + t1[1] * t2[1] < 0:
            continue    # a bend or a turn-back at the station: moving it would reshape the lines
        own = [d for d in dots if d[1] == n]
        others = [Point(d[2]) for d in dots if d[1] != n]
        passes = {r["id"] for r in routes if n in r["draw"]}
        foreign = [ls for rid, lss in route_line.items() if rid not in passes for ls in lss]
        lo = -math.dist(P[a], P[n]) + SLIDE_GAP
        hi = math.dist(P[n], P[b]) - SLIDE_GAP
        steps = sorted((k * SLIDE_STEP for k in range(int(lo / SLIDE_STEP), int(hi / SLIDE_STEP) + 1)), key=abs)
        for s in steps:
            if s == 0:
                continue
            pts = [Point(add(d[2], t2, s)) for d in own]
            if all(ls.distance(p) >= FOREIGN_CLEAR for ls in foreign for p in pts) \
                    and all(p.distance(q) >= DOT_GAP for p in pts for q in others):
                moved[n] = add(P[n], t2, s)
                break
    return moved


def draw_scene(data, hub, routes, scene, spacing, omitted=()):
    """Draw routes whose draw-node lists, lane offsets and positions are decided: dots, interchange capsules,
    labels, the rule report and the SVG. The tree layout (render) and the block layout (block_render) both
    end here. scene: P (positions), hub_r, off(rid, a, b) (lane offset on a drawn edge), ext[ab] (min and max
    offset on a drawn edge), lanes[ab] (route ids on it), end_edge[n] (the drawn edge that reaches station
    n), is_leaf(n), dirs[n] (direction of the line through n), retrace, n_loops, junction_centres
    ((node, radius) pairs where crossings are allowed but reported)."""
    P, hub_r, off, ext, lanes = scene["P"], scene["hub_r"], scene["off"], scene["ext"], scene["lanes"]
    end_edge, is_leaf, dirs = scene["end_edge"], scene["is_leaf"], scene["dirs"]
    retrace, n_loops = scene["retrace"], scene["n_loops"]
    junction_centres = [(Point(P[n]), rad) for n, rad in scene["junction_centres"]]
    colours = {r["id"]: PALETTE[i % len(PALETTE)] for i, r in enumerate(routes)}
    paths, dots = [], []
    end_leaf, end_label = collections.defaultdict(list), collections.defaultdict(list)
    for r in routes:
        dn = r["draw"]
        k = dn.index(hub)
        for part in (dn[: k + 1], dn[k:]):
            if len(part) >= 2:
                d, pts = path_geom(r["id"], part, off, P)
                paths.append((r["id"], d, pts))
        for end, nxt in ((dn[0], dn[1]), (dn[-1], dn[-2])):
            if end == hub:
                continue
            if is_leaf(end):
                end_leaf[end].append((r["id"], unit(P[nxt], P[end])))
            else:
                end_label[end].append(r["id"])
        for i, n in enumerate(dn):
            if n in r["calls"] and n != hub and not n.startswith("j:"):
                a, b = (dn[i - 1], n) if i else (n, dn[1])
                if not any(d[0] == r["id"] and d[1] == n for d in dots):
                    dots.append((r["id"], n, add(P[n], off(r["id"], a, b))))

    tph = collections.defaultdict(float)
    for r in routes:
        for c in r["calls"]:
            tph[c] += r["tph"]

    # interchange rule: two routes that both stop here and then go different ways
    ways = collections.defaultdict(set)
    for r in routes:
        path = r["path"]
        for c in r["calls"]:
            if c in path and c != hub:
                i = path.index(c)
                ways[c].add(frozenset(x for x in (path[i - 1] if i else None,
                                                  path[i + 1] if i + 1 < len(path) else None) if x))
    interchange = {c for c, w in ways.items() if len(w) >= 2 and tph[c] >= MAJOR_TPH}

    bundle = collections.defaultdict(float)
    obstacles, edge_geoms = [], []
    for ab, order in lanes.items():
        mn, mx = ext.get(ab, (0.0, 0.0))
        half_w = max(abs(mn), abs(mx)) + PITCH / 2
        w = half_w + 3
        edge_geoms.append((ab, LineString([P[ab[0]], P[ab[1]]]), w))
        for n in ab:
            bundle[n] = max(bundle[n], half_w)
    pill = Point(P[hub]).buffer(hub_r * 1.45)
    obstacles.append(pill)
    for _rid, _d, _pts in paths:  # labels must clear the real lines, not the whole bundle width
        obstacles.extend(safe_buffers(_pts, LINE_W / 2 + 2.3))
    # every stop dot sits on its own route's drawn line, at the point of that line nearest where the lanes put it
    # (on a straight line that is the same point; on a curve it is the point the line really passes)
    route_line = collections.defaultdict(list)
    for rid, _d, pts in paths:
        if len(pts) >= 2:
            route_line[rid].append(LineString(pts))
    for i, (rid, n, pt) in enumerate(dots):
        best = None
        for ls in route_line.get(rid, []):
            q = ls.interpolate(ls.project(Point(pt)))
            if best is None or q.distance(Point(pt)) < best.distance(Point(pt)):
                best = q
        if best is not None:
            dots[i] = (rid, n, (best.x, best.y))
    # a dot on a line its train does not run on reads as a stop on that line: slide the station clear, then draw
    # again with the new positions (once: what cannot be moved is reported as dot_on_line)
    if not scene.get("slid"):
        moved = slide_off_foreign_lines(routes, dots, route_line, scene, hub)
        if moved:
            return draw_scene(data, hub, routes, dict(scene, P={**P, **moved}, slid=True), spacing, omitted)
    # an interchange is drawn where its bundle runs straight: on the busiest drawn edge at the station, as close to
    # the station as every stopping route on that edge is straight (not in the curve of a junction, where the lanes
    # cross the station's own position at scattered points). Its dots go where the routes cross that cross-section,
    # one lane apart, and the capsule lies across them; a stopping route that arrives another way keeps its
    # snapped dot and the capsule reaches over to it.
    def cross_section(n):
        """Where an interchange's dots go: (direction across which the capsule lies, {route: dot position}, the
        routes placed). Candidates: on each edge at n, the first point where all its stopping routes run straight
        (12 px short of the far end); and lines through n at every 22.5 degrees, where each stopping route crosses
        them (at a turn the lanes cross the corner's bisector side by side). A stopping route a candidate does not
        reach gets the point of its own line nearest the candidate's centre. Dots in a row (at most 24 px deep)
        first, then fewest dots closer than DOT_GAP, then the smallest capsule."""
        stoppers = sorted({rid for rid, nn, _ in dots if nn == n})
        if not stoppers:
            return None

        def nearest_on(rid, q):
            pts = [ls.interpolate(ls.project(Point(q))) for ls in route_line.get(rid, [])]
            best = min(pts, key=lambda x: x.distance(Point(q)), default=None)
            return (best.x, best.y) if best is not None else None

        def straight_at(rid, q, t):
            """The route's line passes q running along t (not merely through q: just past a turn, a lane's point on
            the cross-section can lie on the same route's line where it still runs the other way)."""
            for ls in route_line.get(rid, []):
                if ls.distance(Point(q)) >= 0.8:
                    continue
                s0 = ls.project(Point(q))
                a_, b_ = ls.interpolate(max(0.0, s0 - 3)), ls.interpolate(min(ls.length, s0 + 3))
                dx, dy = b_.x - a_.x, b_.y - a_.y
                L_ = math.hypot(dx, dy)
                if L_ > 1e-6 and abs(dx * t[1] - dy * t[0]) / L_ < 0.03:
                    return True
            return False

        cands = []      # (t: direction the capsule lies across, {route: point}, centre)
        for ab, order in lanes.items():
            if n not in ab or not order:
                continue
            m = ab[1] if ab[0] == n else ab[0]
            on = [rid for rid in order if rid in stoppers]
            if not on:
                continue
            t, L = unit(P[n], P[m]), math.dist(P[n], P[m])
            d = 0.0
            while d <= L - 12:
                C = (P[n][0] + t[0] * d, P[n][1] + t[1] * d)
                pts_ = {rid: add(C, off(rid, n, m)) for rid in order}
                if all(straight_at(rid, pts_[rid], t) for rid in on):
                    cands.append((t, pts_, C))
                    break
                d += 2.0
        reach = 2 * max([abs(v) for o in ext.values() for v in o] + [20.0]) + 40
        for j in range(8):
            th = j * math.pi / 8
            u = (math.cos(th), math.sin(th))
            seg = LineString([(P[n][0] - u[0] * reach, P[n][1] - u[1] * reach), (P[n][0] + u[0] * reach, P[n][1] + u[1] * reach)])
            pts_ = {}
            for rid in stoppers:
                hits = []
                for ls in route_line.get(rid, []):
                    x = ls.intersection(seg)
                    hits += [g for g in getattr(x, "geoms", [x]) if g.geom_type == "Point"]
                if hits:
                    q = min(hits, key=lambda g: g.distance(Point(P[n])))
                    pts_[rid] = (q.x, q.y)
            if pts_:
                cands.append(((u[1], -u[0]), pts_, P[n]))

        best = None
        for t, pts_, C in cands:
            dots_ = {}
            for rid in stoppers:
                q = pts_.get(rid) or nearest_on(rid, C)
                if q is not None:
                    dots_[rid] = q
            ps = list(dots_.values())
            close = sum(1 for i_ in range(len(ps)) for j_ in range(i_ + 1, len(ps)) if math.dist(ps[i_], ps[j_]) < DOT_GAP)
            # the capsule: extent along t and across it, over the dots (and the bundle where the candidate has one)
            v = (-t[1], t[0])
            al = [(q[0] - C[0]) * t[0] + (q[1] - C[1]) * t[1] for q in ps]
            ac = [(q[0] - C[0]) * v[0] + (q[1] - C[1]) * v[1] for q in list(pts_.values()) + ps]
            area = (max(al) - min(al) + 16) * (max(ac) - min(ac) + 16)
            # dots in a row across the line read as one station; scattered they do not, even with none too close
            key = (max(al) - min(al) > 24, close, area)
            if best is None or key < best[0]:
                span = [q for rid, q in pts_.items()]
                best = (key, t, dots_, span)
        if best is None:
            return None
        _, t, dots_, span = best
        return t, dots_, list(dots_), span

    by_stn = collections.defaultdict(list)
    for i, (rid, n, pt) in enumerate(dots):
        by_stn[n].append(i)
    caps = {}
    for n in interchange:
        cs = cross_section(n)
        if cs is not None:
            t, lane_pts, on, span = cs
            for i in by_stn.get(n, []):
                rid = dots[i][0]
                if rid in on:
                    dots[i] = (rid, n, lane_pts[rid])
            th = math.atan2(t[1], t[0])
            ref = lane_pts[on[0]]
        else:
            th = dirs.get(n, 0.0)
            ref = P[n]
            span = []
        u, v = (math.cos(th), math.sin(th)), (-math.sin(th), math.cos(th))   # along the line, across it
        a_lo = b_lo = math.inf
        a_hi = b_hi = -math.inf
        # (point, padding along the line, padding across it): the bundle's lanes, then the dots
        marks = [(q, 8.0, PITCH / 2 + 5) for q in span] + [(dots[i][2], DOT_R + 4, DOT_R + 4) for i in by_stn.get(n, [])]
        for (x, y), pa, pb in marks:
            a = (x - ref[0]) * u[0] + (y - ref[1]) * u[1]
            b = (x - ref[0]) * v[0] + (y - ref[1]) * v[1]
            a_lo, a_hi = min(a_lo, a - pa), max(a_hi, a + pa)
            b_lo, b_hi = min(b_lo, b - pb), max(b_hi, b + pb)
        if a_lo == math.inf:
            continue
        a_lo, a_hi = min(a_lo, -8.0), max(a_hi, 8.0)
        ac, bc = (a_lo + a_hi) / 2, (b_lo + b_hi) / 2
        cx_, cy_ = ref[0] + u[0] * ac + v[0] * bc, ref[1] + u[1] * ac + v[1] * bc
        hw, ht = (b_hi - b_lo) / 2, (a_hi - a_lo) / 2
        caps[n] = (cx_, cy_, math.degrees(th), hw, ht)
        c, s_ = math.cos(th), math.sin(th)
        obstacles.append(Polygon([(cx_ + x * c - y * s_, cy_ + x * s_ + y * c)
                                  for x, y in [(-ht, -hw), (ht, -hw), (ht, hw), (-ht, hw)]]).buffer(3))
    if LAYOUT == "blocks":
        # a route that ends at an interchange ends at its dot: the capsule may sit short of the station's own
        # position, and the line would poke out beyond it
        at_dot = {(rid, n): pt for rid, n, pt in dots if n in caps}
        ends = {r["id"]: (r["draw"][0], r["draw"][-1]) for r in routes}
        for i, (rid, d, pts) in enumerate(paths):
            first, last = ends[rid]
            if math.dist(pts[0], P[hub]) > math.dist(pts[-1], P[hub]):     # runs in to the hub: starts at an end
                q = at_dot.get((rid, first))
                if q and len(pts) > 2 and LineString(pts[:2]).distance(Point(q)) < 0.5:
                    paths[i] = (rid, "M%s %s" % (f(q[0]), f(q[1])) + d[d.index(" L"):], [q] + pts[1:])
            else:
                q = at_dot.get((rid, last))
                if q and len(pts) > 2 and LineString(pts[-2:]).distance(Point(q)) < 0.5:
                    paths[i] = (rid, d[:d.rindex("L")] + "L%s %s" % (f(q[0]), f(q[1])), pts[:-1] + [q])
    for _, _, (x, y) in dots:
        obstacles.append(Point(x, y).buffer(5))
    for end, lst in end_leaf.items():
        ux, uy = lst[0][1]
        m = len(lst)
        for j in range(m):
            sft = (j - (m - 1) / 2) * 21
            obstacles.append(Point(P[end][0] + ux * 26 - uy * sft, P[end][1] + uy * 26 + ux * sft).buffer(11))

    # ---- labels
    placed, labels, leaders = [], [], []
    label_fail = 0
    dot_pts = collections.defaultdict(list)
    for _rid, _n, _pt in dots:
        dot_pts[_n].append(Point(_pt))
    all_dots = [(_n, pt) for _n, pts in dot_pts.items() for pt in pts]
    hname = data.names.get(hub, hub)
    htxt = fmt_tph(sum(r["tph"] for r in routes))
    hw_ = text_w(hname, 22, True) + 6 + text_w(htxt, 15, True)
    hx, hy = P[hub]
    hbest = None
    cands = []
    for extra in (0, 12, 26, 44):
        r0 = hub_r + 8 + extra
        cands += [("A", hx, hy - r0 - 4, "middle", box(hx - hw_ / 2, hy - r0 - 22, hx + hw_ / 2, hy - r0 + 2)),
                  ("B", hx, hy + r0 + 18, "middle", box(hx - hw_ / 2, hy + r0 - 2, hx + hw_ / 2, hy + r0 + 22)),
                  ("R", hx + r0, hy + 8, "start", box(hx + r0 - 2, hy - 12, hx + r0 + hw_, hy + 14)),
                  ("L", hx - r0, hy + 8, "end", box(hx - r0 - hw_, hy - 12, hx - r0 + 2, hy + 14)),
                  ("AR", hx + 4, hy - r0 - 4, "start", box(hx + 2, hy - r0 - 22, hx + hw_, hy - r0 + 2)),
                  ("AL", hx - 4, hy - r0 - 4, "end", box(hx - hw_, hy - r0 - 22, hx - 2, hy - r0 + 2)),
                  ("BR", hx + 4, hy + r0 + 18, "start", box(hx + 2, hy + r0 - 2, hx + hw_, hy + r0 + 22)),
                  ("BL", hx - 4, hy + r0 + 18, "end", box(hx - hw_, hy + r0 - 2, hx - 2, hy + r0 + 22))]
    for pref, (_m, tx, ty, anchor, poly) in enumerate(cands):
        cost = pref * 0.5
        for ob in obstacles:
            if ob is not pill and ob.intersects(poly):
                cost += 1000 + ob.intersection(poly).area
        if hbest is None or cost < hbest[0]:
            hbest = (cost, tx, ty, anchor, poly)
    label_fail += hbest[0] >= 1000
    placed.append(hbest[4])

    stations = sorted((n for n in P if not n.startswith("j:") and n != hub and tph.get(n)),
                      key=lambda n: -bundle[n])
    tree = STRtree(obstacles)
    obst_arr = np.array(obstacles, dtype=object)
    dot_tree = STRtree([pt for _, pt in all_dots])
    dot_owner = [m for m, _ in all_dots]
    dot_arr = np.array([pt for _, pt in all_dots], dtype=object)

    cand_cache = {}

    def candidates_for(n):
        if n not in cand_cache:
            x, y = P[n]
            name = data.names.get(n, n)
            tw = text_w(name, FONT) + 6 + text_w(fmt_tph(tph[n]), 12, True) + 24 * len(end_label.get(n, []))
            th_n = dirs.get(n, 0.0)
            ab_n = end_edge.get(n)
            anchors = [(x, y)]
            if ab_n and ab_n in ext:
                dn_ = unit(P[ab_n[0]], P[ab_n[1]])
                mn_, mx_ = ext[ab_n]
                anchors = [(x + dn_[1] * mx_, y - dn_[0] * mx_)]
                if mx_ - mn_ > 1e-6:
                    anchors.append((x + dn_[1] * mn_, y - dn_[0] * mn_))
            out = []
            for extra in (0, 10, 20, 34, 50):
                for ax, ay in anchors:
                    out += nrm.candidates(ax, ay, 12 + extra, tw,
                                          (math.cos(th_n), math.sin(th_n)))
            # fixed part of the cost: lines, dots and ownership do not depend on other labels
            scored = []
            own = np.array(dot_pts.get(n, []), dtype=object)
            for pref, (mode, poly, tx, ty, anchor, rot) in enumerate(out):
                cost = pref * 2.0
                hit = tree.query(poly, predicate="intersects")
                if len(hit):
                    cost += 1000 * len(hit) + float(shapely.area(shapely.intersection(poly, obst_arr[hit])).sum())
                d_own = float(shapely.distance(poly, own).min()) if len(own) else 0.0
                d_other = 1e9
                near = [i for i in dot_tree.query(poly.buffer(d_own + 4)) if dot_owner[i] != n]
                if near:
                    d_other = float(shapely.distance(poly, dot_arr[near]).min())
                if d_own > LABEL_MAX:
                    cost += 1000
                if d_other < d_own + 3:
                    cost += 1000
                scored.append((cost, poly, tx, ty, anchor, rot, d_own))
            cand_cache[n] = scored
        return cand_cache[n]

    def run(order):
        res, bad = {}, set()
        taken = [hbest[4]]
        for n in order:
            best = None
            for cost, poly, tx, ty, anchor, rot, d_own in candidates_for(n):
                if best is not None and cost >= best[0]:
                    continue
                for pl in taken:
                    if pl.intersects(poly):
                        cost += 1000 + pl.intersection(poly).area
                        if best is not None and cost >= best[0]:
                            break
                if best is None or cost < best[0]:
                    best = (cost, poly, tx, ty, anchor, rot, d_own)
            cost, poly, tx, ty, anchor, rot, d_own = best
            line = None
            own_pts = dot_pts.get(n, [])
            if own_pts:
                dd, pt_ = min(((poly.distance(pt), pt) for pt in own_pts), key=lambda z: z[0])
                if dd > 12:  # a label that had to sit away from its dots gets a leader line to them
                    q = nearest_points(poly, pt_)[0]
                    line = (q.x, q.y, pt_.x, pt_.y)
                    cost = max(0.0, cost - 1000 * (dd > LABEL_MAX))
                    taken.append(LineString([(q.x, q.y), (pt_.x, pt_.y)]).buffer(0.8))
            if cost >= 1000:
                bad.add(n)
            taken.append(poly)
            res[n] = (poly, tx, ty, anchor, rot, line)
        return res, bad

    order = list(stations)
    best_run = None
    stale = 0
    for _ in range(10):  # re-place with the labels that clashed first, until none do (or no progress)
        res, bad = run(order)
        if best_run is None or len(bad) < len(best_run[1]):
            best_run, stale = (res, bad), 0
        else:
            stale += 1
        if not bad or stale >= 2:
            break
        order = [n for n in order if n in bad] + [n for n in order if n not in bad]
    res, bad = best_run
    label_fail += len(bad)
    bad_names = sorted(data.names.get(n, n) for n in bad) + (([hname] if hbest[0] >= 1000 else []))
    for n in stations:
        poly, tx, ty, anchor, rot, line = res[n]
        placed.append(poly)
        labels.append((n, tx, ty, anchor, rot, data.names.get(n, n), fmt_tph(tph[n])))
        if line:
            leaders.append(line)
    # ---- rule report
    pts_all = [(d[1], d[2]) for d in dots]
    dot_overlap = 0
    where = {"dots": [], "cross": [], "labels": bad_names}
    for i, a in enumerate(pts_all):
        for b in pts_all[i + 1:]:
            if math.hypot(a[1][0] - b[1][0], a[1][1] - b[1][1]) < DOT_GAP:
                dot_overlap += 1
                where["dots"].append((data.names.get(dots[0][1], ""), ))
    where["dots"] = []
    for i, a in enumerate(dots):
        for b in dots[i + 1:]:
            if math.hypot(a[2][0] - b[2][0], a[2][1] - b[2][1]) < DOT_GAP:
                where["dots"].append((data.names.get(a[1], a[1]), a[0], b[0], round(math.hypot(a[2][0] - b[2][0], a[2][1] - b[2][1]), 1)))
    lines = collections.defaultdict(list)
    for rid, _, pts in paths:
        lines[rid].append(LineString(pts))
    # crossings inside an interchange are part of the junction: the zone is the bundle at the station (as wide as
    # its widest edge), whatever shape the capsule took
    def zone(n):
        w = max([abs(v) for ab, o in ext.items() if n in ab for v in o] + [0.0])
        return max(w + PITCH / 2 + 5, caps[n][3], caps[n][4]) + 10
    centres = [(Point(P[hub]), hub_r * 1.5)] + [(Point(P[n]), zone(n)) for n in caps]
    crossings = junction_crossings = all_crossings = 0
    ids = list(lines)
    for i, a in enumerate(ids):
        for b in ids[i + 1:]:
            for la in lines[a]:
                for lb in lines[b]:
                    if not la.crosses(lb):  # touching at a shared vertex is not a crossing
                        continue
                    x = la.intersection(lb)
                    if x.is_empty:
                        continue
                    for p in ([x] if x.geom_type == "Point" else
                              [g for g in getattr(x, "geoms", []) if g.geom_type == "Point"]):
                        if p.distance(centres[0][0]) > centres[0][1]:
                            all_crossings += 1
                        if all(p.distance(c) > rad for c, rad in centres):
                            if any(p.distance(c) <= rad for c, rad in junction_centres):
                                junction_crossings += 1     # at a junction of the drawn graph: allowed, but reported
                                continue
                            crossings += 1
                            if len(where["cross"]) < 40:
                                nn = min((n for n in P if not n.startswith("j:")), key=lambda n: p.distance(Point(P[n])))
                                where["cross"].append((a, b, data.names.get(nn, nn), round(p.distance(Point(P[nn]))), round(p.x), round(p.y)))
    # lines of different routes running on top of each other (closer than a lane gap) for any real length
    branch_overlap = 0
    keep_out = [c.buffer(rad) for c, rad in centres + junction_centres]
    thin = {rid: [g for ln in lns for g in safe_buffers(list(ln.coords), 2.4)] for rid, lns in lines.items()}
    for i, a_ in enumerate(ids):
        for b_ in ids[i + 1:]:
            area = 0.0
            for ga in thin[a_]:
                for gb in thin[b_]:
                    if ga.intersects(gb):
                        x = ga.intersection(gb)
                        for k in keep_out:
                            x = x.difference(k)
                        area += x.area
            if area > 60:
                branch_overlap += 1
                where.setdefault("branch", []).append((a_, b_, round(area)))
    # a station whose dot touches the drawn line of a route that does not pass it (one per station, however many
    # dots and lines): what slide_off_foreign_lines could not move
    on_line = collections.defaultdict(set)
    for n, _rid, other in foreign_dots(routes, dots, route_line):
        on_line[n].add(other)
    dot_on_line = len(on_line)
    for n, others in on_line.items():
        where["dots"].append((data.names.get(n, n), "on a line", tuple(sorted(others))))
    # a stop dot must sit on its own route's line: off it, the dot says the train stops somewhere it does not run
    dot_off_route = 0
    where["off_route"] = []
    for rid, n, pt in dots:
        dist = min((ls.distance(Point(pt)) for ls in route_line.get(rid, [])), default=0.0)
        if dist > LINE_W / 2:
            dot_off_route += 1
            where["off_route"].append((data.names.get(n, n), rid, round(dist, 1)))
    stubs = fold_stubs(routes, P)
    report = {"routes": len(routes), "loops": n_loops, "retrace": retrace, "stubs": stubs, "dot_overlap": dot_overlap, "label_collision": int(label_fail),
              "crossings": crossings, "junction_crossings": junction_crossings, "branch_overlap": branch_overlap, "dot_on_line": dot_on_line,
              "dot_off_route": dot_off_route, "leader_lines": len(leaders)}
    if LAYOUT == "blocks":
        report["capsule_crossings"] = all_crossings - crossings - junction_crossings
    # every rule failure counts fully; each leader line (a label that could not sit by its dots) counts a little
    failures = dot_overlap + int(label_fail) + crossings + 0.5 * junction_crossings + branch_overlap + DOT_ON_LINE_WEIGHT * dot_on_line + dot_off_route + retrace + 0.15 * len(leaders) + (stubs if STUB_METRIC else 0)

    # ---- svg
    xs = [p[0] for p in P.values()] + [q.bounds[0] for q in placed] + [q.bounds[2] for q in placed]
    ys = [p[1] for p in P.values()] + [q.bounds[1] for q in placed] + [q.bounds[3] for q in placed]
    x0, x1, y0, y1 = min(xs) - 60, max(xs) + 60, min(ys) - 60, max(ys) + 60
    note = list(omitted[:14]) + (['and %d more' % (len(omitted) - 14)] if len(omitted) > 14 else [])
    head, leg_h = 150, 70 + 27 * len(routes) + (40 + 19 * len(note) if note else 0)
    W = max(x1 - x0, 840)
    H = y1 - y0 + head + leg_h + 40
    o = ['<svg xmlns="http://www.w3.org/2000/svg" viewBox="%s %s %s %s" font-family="Helvetica Neue, '
         'Helvetica, Arial, sans-serif">' % (f(x0), f(y0 - head), f(W), f(H)),
         '<rect x="%s" y="%s" width="%s" height="%s" fill="#fff"/>' % (f(x0), f(y0 - head), f(W), f(H)),
         '<text x="%s" y="%s" font-size="56" font-weight="300" fill="#c2185b">%s Routes%s</text>'
         % (f(x0 + 30), f(y0 - head + 70), esc(hname), PAGE),
         '<text x="%s" y="%s" font-size="19" fill="#444">Normal daytime service pattern: average trains per hour '
         '(tph) each way, Tue&#8211;Thu %02d:00&#8211;%02d:00, median of Jun&#8211;Oct 2026</text>'
         % (f(x0 + 32), f(y0 - head + 102), WINDOW[0], WINDOW[1]),
         '<text x="%s" y="%s" font-size="14" fill="#777">Source: National Rail Darwin Push Port</text>'
         % (f(x0 + 32), f(y0 - head + 126)),
         '<text x="%s" y="%s" font-size="14" fill="#777">Number beside a station: tph calling. White dot: the route '
         'stops. Capsule: major interchange between routes going different ways.</text>'
         % (f(x0 + 32), f(y0 - head + 145))]
    for rid, d, _ in paths:
        o.append('<path d="%s" fill="none" stroke="%s" stroke-width="%s" stroke-linejoin="round"/>'
                 % (d, colours[rid], LINE_W))
    for lx1, ly1, lx2, ly2 in leaders:
        o.append('<line x1="%s" y1="%s" x2="%s" y2="%s" stroke="#777" stroke-width="1"/>'
                 % (f(lx1), f(ly1), f(lx2), f(ly2)))
    o.append('<rect x="%s" y="%s" width="%s" height="%s" rx="15" fill="#fff" stroke="#111" stroke-width="3.5"/>'
             % (f(hx - hub_r), f(hy - hub_r), f(2 * hub_r), f(2 * hub_r)))
    for n, (cx, cy, deg, hw, ht) in caps.items():
        o.append('<rect x="%s" y="%s" width="%s" height="%s" rx="8" fill="#fff" stroke="#111" stroke-width="2.4" '
                 'transform="rotate(%s %s %s)"/>' % (f(cx - ht), f(cy - hw), f(2 * ht), f(2 * hw), f(deg), f(cx), f(cy)))
    for rid, n, (x, y) in dots:
        o.append('<circle cx="%s" cy="%s" r="%s" fill="#fff" stroke="#111" stroke-width="1.5"/>' % (f(x), f(y), DOT_R))
    _, htx, hty, hanchor, _ = hbest
    o.append('<text x="%s" y="%s" font-size="22" font-weight="700" fill="#111" text-anchor="%s" stroke="#fff" '
             'stroke-width="5" paint-order="stroke">%s <tspan fill="#c2185b" font-size="15">%s</tspan></text>'
             % (f(htx), f(hty), hanchor, esc(hname), htxt))
    for n, tx, ty, anchor, rot, name, t in labels:
        tr = ' transform="rotate(%d %s %s)"' % (rot, f(tx), f(ty)) if rot else ""
        o.append('<text x="%s" y="%s" font-size="%s" fill="#1a1a1a" text-anchor="%s" stroke="#fff" stroke-width="4" '
                 'stroke-linejoin="round" paint-order="stroke"%s><tspan font-weight="500">%s'
                 '</tspan><tspan dx="6" font-size="12" fill="#c2185b" font-weight="700">%s</tspan></text>'
                 % (f(tx), f(ty), FONT, anchor, tr, esc(name), t))
        for j, rid in enumerate(end_label.get(n, [])):
            w = text_w(name, FONT) + 6 + text_w(t, 12, True) + 14 + 20 * j
            a = math.radians(rot)
            sg = 1 if anchor == "start" else -1
            o.append(badge(colours[rid], rid, tx + sg * w * math.cos(a), ty + sg * w * math.sin(a) - 4, 8.5))
    for end, lst in end_leaf.items():
        ux, uy = lst[0][1]
        m = len(lst)
        for j, (rid, _) in enumerate(lst):
            sft = (j - (m - 1) / 2) * 21
            o.append(badge(colours[rid], rid, P[end][0] + ux * 26 - uy * sft, P[end][1] + uy * 26 + ux * sft, 9.5))
    o.append(legend(routes, colours, data, x0 + 30, y1 + 30))
    if note:
        ny = y1 + 30 + 70 + 27 * len(routes)
        o.append('<text x="%s" y="%s" font-size="15" font-weight="500" fill="#555">Also stops here, not drawn (rarer or would '
                 'overlap):</text>' % (f(x0 + 30), f(ny)))
        for i, line in enumerate(note):
            o.append('<text x="%s" y="%s" font-size="13" fill="#777">%s</text>' % (f(x0 + 44), f(ny + 22 + 19 * i), esc(line)))
    o.append("<!-- spacing %s report %s -->" % (spacing, {k: v for k, v in report.items()}))
    o.append("</svg>")
    report["where"] = where
    return "\n".join(o), report, failures


STUB_METRIC = False   # count stubs (see fold_stubs) as hard failures
STUB_WEIGHT = 6       # a station that looks like a terminus misleads more than any single clash


def fold_stubs(routes, P):
    """Calls where a route's drawn line doubles back on itself at a station it does not end at: the line runs
    into the station and leaves the way it came, so the station looks like a terminus (or the route like two)."""
    n = 0
    for r in routes:
        dn = r["draw"]
        for i in range(1, len(dn) - 1):
            b = dn[i]
            if b not in r["calls"] or b.startswith("j:") or dn[i - 1] not in P or b not in P or dn[i + 1] not in P:
                continue
            v1 = (P[b][0] - P[dn[i - 1]][0], P[b][1] - P[dn[i - 1]][1])
            v2 = (P[dn[i + 1]][0] - P[b][0], P[dn[i + 1]][1] - P[b][1])
            l1, l2 = math.hypot(*v1), math.hypot(*v2)
            if l1 > 1 and l2 > 1 and (v1[0] * v2[0] + v1[1] * v2[1]) / (l1 * l2) < -0.85:
                n += 1
    return n


def hard(rep):
    """Rule failures that count fully (leader lines are only a mild charge)."""
    # a route turning back on itself is the defect that misleads most, so it counts double; a stop dot on a line
    # its train does not run on says a train stops where it does not, so it counts three times
    return (sum(rep.get(k, 0) for k in ("dot_overlap", "label_collision", "crossings", "branch_overlap",
                                        "dot_off_route"))
            + DOT_ON_LINE_WEIGHT * rep.get("dot_on_line", 0) + 2 * rep["retrace"] + 0.5 * (rep.get("junction_crossings", 0) + rep.get("capsule_crossings", 0))
            + (STUB_WEIGHT * rep.get("stubs", 0) if STUB_METRIC else 0))


def letters(routes):
    for i, r in enumerate(routes):
        r["id"] = chr(65 + i) if i < 26 else str(i)


PROBE_BUDGET = 80    # direction-search evaluations per block while probing a route set (the full search is for the final map)


def probe(data, nr, hub, routes, spacings=None):
    """Fewest hard rule failures of this route set over a few spacings (a cheap stand-in for the full search)."""
    trial = copy.deepcopy(routes)
    letters(trial)
    expand_via_pdf(trial, nr, data)
    # each loop is judged later, so a trial gets the better of every loop drawn and none drawn
    parent, _ = base.build_tree(trial, hub)
    modes = (True, False) if LAYOUT == "tree" and base.find_chords(trial, parent) else (True,)
    if LAYOUT == "blocks":
        import block_layout
        saved, block_layout.BUDGET = block_layout.BUDGET, PROBE_BUDGET
        try:
            return min(hard(render(data, hub, trial, sp, hg)[1]) for sp, hg in (spacings or PROBE_SPACINGS))
        finally:
            block_layout.BUDGET = saved
    return min(hard(render(data, hub, trial, sp, hg, lp)[1]) for sp, hg in (spacings or PROBE_SPACINGS) for lp in modes)


BIG_HUB_ROUTES = 14     # more candidate routes than this: probe at one spacing only
CORRIDOR_TOLERANCE = 6  # the first route to each far terminus may add this many failures: a destination is never dropped lightly


def corridor_order(hub, every):
    """Busiest first, but the busiest route to each distinct far terminus comes before the repeats, so
    short suburban variants never crowd out Glasgow, Brighton or Portsmouth."""
    seen, first, rest = set(), [], []
    for r in every:
        key = frozenset(e for e in r["true_ends"] if e != hub)
        (rest if key in seen else first).append(r)
        seen.add(key)
    return first + rest, {id(r) for r in first}


def choose_routes(data, nr, hub, every, verbose=False):
    """Busiest routes first; a further route is kept only if drawing it adds at most ROUTE_TOLERANCE rule
    failures. Routes that tangle the map are skipped, so a hub shows as many of its routes as stay clean."""
    every, firsts = corridor_order(hub, every)
    sp = PROBE_SPACINGS[:1] if len(every) > BIG_HUB_ROUTES else None   # big hubs: one probe spacing, or the search takes hours
    chosen = list(every[:MIN_ROUTES])
    cur = probe(data, nr, hub, chosen, sp)
    for r in every[MIN_ROUTES:MAX_ROUTES]:
        tol = CORRIDOR_TOLERANCE if id(r) in firsts else ROUTE_TOLERANCE
        f = probe(data, nr, hub, chosen + [r], sp)
        if verbose:
            print("   + route %-4s %.1f tph  failures %d -> %d  %s" % (
                r["toc"], r["tph"], cur, f, "kept" if f <= cur + tol else "skipped"))
        if f <= cur + tol:
            chosen.append(r)
            cur = f
    return chosen


def render_has_chords(data, hub, routes):
    parent, _ = base.build_tree(routes, hub)
    return bool(base.find_chords(routes, parent))


ALL_MIN_TPH = 0.1   # the "all service patterns" view draws every grouped pattern down to this frequency
ALL_SPACINGS = (250, 160, 130, 115, 100, 80, 52)
ALL_GAPS = (80, 170)
COMPACT_SLACK = 2.0    # blocks engine: a spacing within this many hard failures of the best ...
COMPACT_RATIO = 0.05   # ... or this share of the best, counts as good enough, and the tightest such spacing wins


def _omitted_text(data, every, covered):
    return ["%s – %s (%s tph, %s)" % (data.names.get(r["true_ends"][0], r["true_ends"][0]),
                                      data.names.get(r["true_ends"][1], r["true_ends"][1]),
                                      fmt_tph(r["tph"]) if r["tph"] >= 0.1 else "<0.1", r["toc"])
            for r in every if (r["toc"], tuple(r["seq"])) not in covered]


MAX_PAGES = 4


def build_pages(data, nr, hub, verbose=True):
    """The clean map first, then further maps for the services it left out, until every grouped pattern
    (at least ALL_MIN_TPH) is on some page. Each page is chosen and laid out like a clean map, so
    nothing is crowded. Returns a list of build_map results, one per page."""
    base.K_STOPS = 999
    base.MAX_ROUTES = 40
    base.MIN_TPH = ALL_MIN_TPH
    every = discover_routes(data, hub)
    if not every:
        return []
    key = lambda r: (r["toc"], tuple(r["seq"]))
    pool = [r for r in every if r["tph"] >= CLEAN_MIN_TPH][:MAX_ROUTES]
    if not pool:
        return []
    picks, covered, remaining = [], set(), list(every)
    while remaining and len(picks) < MAX_PAGES:
        picked = choose_routes(data, nr, hub, pool, verbose)
        picks.append(picked)
        covered |= {key(r) for r in picked}
        remaining = [r for r in every if key(r) not in covered]
        pool = remaining[:MAX_ROUTES]
    global PAGE
    out = []
    try:
        for k, picked in enumerate(picks):
            PAGE = " (page %d of %d)" % (k + 1, len(picks)) if len(picks) > 1 else ""
            out.append(_render_best(data, nr, hub, copy.deepcopy(picked), _omitted_text(data, every, covered),
                                    "clean", verbose))
    finally:
        PAGE = ""
    return out


# An engine is a named set of module settings; build_map_best draws a station with each and keeps the best.
# name, PDF evidence + filter, layout.
ENGINES = [("old", False, "tree"),
           ("evidence", True, "tree"),
           ("blocks", True, "blocks")]


def engine(name):
    return next(e for e in ENGINES if e[0] == name)


def set_engine(cfg):
    global PDF_FILTER, LAYOUT
    PDF_FILTER, LAYOUT = cfg[1], cfg[2]


def with_engine(cfg, fn):
    """Run fn() with the given engine settings, restoring the module settings afterwards."""
    global PDF_FILTER, STUB_METRIC, LAYOUT
    saved = (PDF_FILTER, STUB_METRIC, LAYOUT)
    PDF_FILTER, STUB_METRIC, LAYOUT = cfg[1], True, cfg[2]
    try:
        return fn()
    finally:
        PDF_FILTER, STUB_METRIC, LAYOUT = saved


def build_map_best(data, nr, hub, verbose=False, mode="all"):
    """Draw the station with each engine setting and keep the one with the fewest hard failures (stubs
    included), so no station is ever drawn worse than the old engine would have drawn it."""
    best = None
    for cfg in ENGINES:
        res = with_engine(cfg, lambda: build_map(data, nr, hub, verbose=False, mode=mode))
        if res is None:
            return None
        res[3]["engine"] = cfg[0]
        score = (with_engine(cfg, lambda: hard(res[3])), res[3]["leader_lines"])
        if verbose:
            print("   engine %-18s hard %d" % (cfg[0], score[0]))
        if best is None or score < best[0]:
            best = (score, res)
    return best[1]


def build_map(data, nr, hub, verbose=True, mode="clean"):
    """mode "clean": the routes that stay legible (busiest first, kept while they add at most one rule
    failure), with the rest listed under the legend. mode "all": every grouped pattern, however crowded."""
    base.K_STOPS = 999          # routes are drawn in full
    base.MAX_ROUTES = 40
    base.MIN_TPH = ALL_MIN_TPH
    every = discover_routes(data, hub)
    if not every:
        return None
    clean_pool = [r for r in every if r["tph"] >= CLEAN_MIN_TPH][:MAX_ROUTES]
    if mode == "all":
        routes = copy.deepcopy(every)
        omitted = ()
    else:
        if not clean_pool:
            return None
        picked = choose_routes(data, nr, hub, clean_pool, verbose)
        keep = {(r["toc"], tuple(r["seq"])) for r in picked}
        routes = copy.deepcopy(picked)
        omitted = _omitted_text(data, every, keep)
    return _render_best(data, nr, hub, routes, omitted, mode, verbose)


def _render_best(data, nr, hub, routes, omitted, mode, verbose):
    letters(routes)
    expand_via_pdf(routes, nr, data)
    spacings, gaps = (ALL_SPACINGS, ALL_GAPS) if mode == "all" else (SPACINGS, HUB_GAPS)

    def search(loops):
        out = []
        for hg in gaps:
            for sp in spacings:
                svg, rep, fail = render(data, hub, routes, sp, hg, loops, omitted)
                out.append((sp, (hard(rep), fail), rep, svg, hg))
                if verbose:
                    print("   loops %d spacing %3d gap %3d failures %d %s" % (
                        loops, sp, hg, fail, {k: v for k, v in rep.items() if k != "where"}))
        return out

    def pick(rs):
        best = min(r[1][0] for r in rs)  # fewest hard failures first, then the fewest leader lines, then tightest
        if LAYOUT == "blocks":
            # a few more failures are worth a much smaller map: within the margin, the tightest spacing wins
            ok = [r for r in rs if r[1][0] <= best + max(COMPACT_SLACK, COMPACT_RATIO * best)]
            return min(ok, key=lambda r: (r[0], r[1][0], r[1][1]))
        return min((r for r in rs if r[1][0] == best), key=lambda r: (r[1][1], r[0]))

    chosen = pick(search(True))
    parent, _ = base.build_tree(routes, hub)
    chords = sorted(base.find_chords(routes, parent), key=sorted) if LAYOUT == "tree" else []
    if chosen[1][0] > 0 and chords:
        # a loop that does not help (or makes things worse) is dropped on its own, so trouble elsewhere
        # on the map cannot decide it; each is judged at the layout already chosen
        keep = set(chords)
        for c in chords:
            svg, rep, fail = render(data, hub, routes, chosen[0], chosen[4], keep - {c}, omitted)
            if (hard(rep), fail) < chosen[1]:
                keep.discard(c)
                chosen = (chosen[0], (hard(rep), fail), rep, svg, chosen[4])
        if not keep:  # every loop was dropped: the full search may find better without them
            other = pick(search(False))
            if other[1] < chosen[1]:
                chosen = other
    return chosen[3], routes, chosen[0], chosen[2], len(omitted)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("stations", nargs="+")
    ap.add_argument("--patterns", required=True)
    ap.add_argument("--tiplocs", required=True)
    ap.add_argument("--out", default=os.path.join(HERE, "..", "maps"))
    ap.add_argument("--network", default=None, help="nr_schematic.json from extract_nr_schematic.py (optional)")
    ap.add_argument("--mode", choices=("clean", "all"), default="clean",
                    help="clean: legible routes; all: every grouped service pattern")
    ap.add_argument("--engine", choices=[e[0] for e in ENGINES], default="old",
                    help="blocks: cycles laid out as graphs; evidence: tree layout with evidence-first expansion")
    ap.add_argument("-v", action="store_true")
    a = ap.parse_args()
    set_engine(engine(a.engine))
    os.makedirs(a.out, exist_ok=True)
    data = Data(a.patterns, a.tiplocs)
    nr = load_network(a.network, data)
    for crs in a.stations:
        res = build_map(data, nr, crs, verbose=a.v, mode=a.mode)
        if res is None:
            print(crs, "no routes")
            continue
        svg, routes, sp, rep = res[:4]
        open(os.path.join(a.out, crs + ("_all" if a.mode == "all" else "") + ".svg"), "w").write(svg)
        print(crs, data.names.get(crs), "spacing", sp, {k: v for k, v in rep.items() if k != "where"})
        if a.v:
            print("   dots:", rep["where"]["dots"][:6])
            print("   crossings:", rep["where"]["cross"][:10])


if __name__ == "__main__":
    main()
