"""Draw a station's routes on the block layout (block_layout.layout).

Each route walks its real stations over the drawn graph. Lanes on a corridor are ordered by where each route
goes after the corridor's far junction (the signed turn at each junction ahead, compared lexicographically),
then by where it came from before the near junction; routes that end inside the corridor sit on the left,
earliest end first. Offsets are fixed per corridor and inherited from the corridor the routes arrive by, so
lines do not wiggle after a junction. Dots, capsules, labels, the rule report and the SVG come from
hub_map.draw_scene, shared with the tree layout.
"""
import collections
import math

from shapely.geometry import LineString, Point

import block_layout
import hub_map as hm
import station_route_map as base
from station_route_map import unit

PITCH = base.PITCH
REACH = 90.0        # how far from a junction lines are checked for tangles when bundles are shifted
SHIFT_MAX = 1.5 * PITCH     # a bundle's outer lane may lie this far beyond where it would if centred (block_layout.SEP_GAP is the room)
SHIFT_PASSES = 2
WOBBLE = 0.5         # cost of one route sidestepping at a junction, in crossings
LAST = None         # the lane bookkeeping of the last render (for debugging)


def wrap(a):
    return (a + math.pi) % (2 * math.pi) - math.pi


class LaneOrder:
    """Which of two routes sharing a drawn edge runs on the left.

    Two routes share a run of drawn edges. At each end of the run they part (one side is then the right one for
    each), or one of them ends (either side will do). The answer is one per run, not one per corridor, so two
    routes change sides at most once, and only when the two ends of their run demand opposite sides:
      - one end decides, or both agree: that side, all along the run;
      - the ends disagree: the crossing is unavoidable. A run that touches the hub crosses under the hub's
        box, so on each side of it the outer end decides; any other follows its end farther from the hub and crosses where the routes meet at the nearer one;
      - neither decides (the routes run together until one ends): the one that ends first on the left, then the
        order of the routes, both seen along the direction of the first route."""

    def __init__(self, routes, P, hub, depth):
        self.P, self.hub, self.depth = P, hub, depth
        self.rank = {r["id"]: i for i, r in enumerate(routes)}
        self.seq = {}
        self.at = {}
        for r in routes:
            for way, dn in ((1, r["draw"]), (-1, r["draw"][::-1])):
                self.seq[(r["id"], way)] = dn
                at = self.at[(r["id"], way)] = {}
                for i, e in enumerate(zip(dn, dn[1:])):
                    at.setdefault(e, i)

    def _find(self, rid, edge):
        for way in (1, -1):
            i = self.at[(rid, way)].get(edge)
            if i is not None:
                return self.seq[(rid, way)], i, way
        return None

    def _segments(self, seq, m):
        """The straight pieces of seq from its m-th node on: (length, direction), collinear edges joined."""
        cur = None
        for a, b in zip(seq[m:], seq[m + 1:]):
            L = math.dist(self.P[a], self.P[b])
            if L < 1e-6:
                continue
            th = math.atan2(self.P[b][1] - self.P[a][1], self.P[b][0] - self.P[a][0])
            if cur and abs(wrap(th - cur[1])) < 1e-6:
                cur[0] += L
            else:
                if cur:
                    yield cur
                cur = [L, th]
        if cur:
            yield cur

    def _part(self, sa, i, sb, j):
        """Side of route a where it parts from b: -1 left, 1 right, 0 if one of them ends or turns back there.
        sa[i] == sb[j] is the last node they share. Followed as drawn: of two routes that set off the same way,
        the one that turns first is on the side it turns to (Craven Arms: the Heart of Wales line)."""
        P = self.P
        th = math.atan2(P[sa[i]][1] - P[sa[i - 1]][1], P[sa[i]][0] - P[sa[i - 1]][0])
        ga, gb = self._segments(sa, i), self._segments(sb, j)

        def side(t):
            return 0 if abs(abs(t) - math.pi) < 1e-6 or abs(t) < 1e-6 else (1 if t > 0 else -1)

        while True:
            x, y = next(ga, None), next(gb, None)
            if x is None or y is None:
                return 0
            ta, tb = wrap(x[1] - th), wrap(y[1] - th)
            if abs(wrap(ta - tb)) > 1e-6:
                if not side(ta) and abs(ta) > 1 or not side(tb) and abs(tb) > 1:
                    return 0        # one of them turns back
                return -1 if ta < tb else 1
            th = x[1]
            if abs(x[0] - y[0]) > 1e-3:
                first, s = (ga, 1) if x[0] < y[0] else (gb, -1)
                z = next(first, None)
                return s * side(wrap(z[1] - th)) if z else 0

    def _node_depth(self, n):
        return (self.depth.get(n[2:] if n.startswith("j:") else n, 1e9), n)

    def side(self, a, b, edge):
        """(-1 if a is left of b going along edge, else 1; strength: 2 both ends agree or one decides, 1 the ends
        disagree, 0.5 only the far side of the hub decides, 0 free; whole run as a pair of its end nodes), or None if they do not share the edge."""
        fa, fb = self._find(a, edge), self._find(b, edge)
        if fa is None or fb is None:
            return None
        (sa, i, wa), (sb, j, wb) = fa, fb
        i1, j1 = i + 1, j + 1
        while i1 + 1 < len(sa) and j1 + 1 < len(sb) and sa[i1 + 1] == sb[j1 + 1]:
            i1, j1 = i1 + 1, j1 + 1
        while i and j and sa[i - 1] == sb[j - 1]:
            i, j = i - 1, j - 1
        run = (sa[i], sa[i1])
        fut = self._part(sa, i1, sb, j1)
        na, nb = len(sa) - 1, len(sb) - 1
        past = -self._part(sa[::-1], na - i, sb[::-1], nb - j)
        if self.hub in sa[i:i1 + 1] and (fut or past):
            # lines change sides for nothing under the hub's box: the end on this side of it decides, and the
            # other only where this one leaves it open
            out = self._node_depth(edge[1]) >= self._node_depth(edge[0])
            near, far = (fut, past) if out else (past, fut)
            return (near, 2, run) if near else (far, 0.5, run)
        if fut and past and fut != past:
            out = self._node_depth(run[1]) >= self._node_depth(run[0])
            return (fut if out else past), 1, run
        if fut or past:
            return fut or past, 2, run
        a_first = self.rank[a] < self.rank[b]
        flip = 1 if (wa if a_first else wb) == 1 else -1
        ends = [(i1 == na, j1 == nb), (i == 0, j == 0)]
        for ea, eb in ends if flip == 1 else ends[::-1]:
            if ea != eb:
                return (-1 if ea else 1) * flip, 0, run
        return (-1 if a_first else 1) * flip, 0, run

    def order(self, rs, edges, stops=None):
        """Left-to-right order of routes rs along the drawn edges (a corridor, or one edge). The pairs are taken
        strongest first; one that contradicts those before it is dropped. stops[r] (optional): the stations r calls
        at inside the corridor; where two routes share no more than this corridor and neither end decides, a route
        may move next to routes that stop where it does, so a station's dots sit side by side under one label
        (Streatham Common: the two stopping trains, not the two outer lanes of a bundle of fast ones)."""
        rs = sorted(rs, key=self.rank.get)
        inside = {n for e in edges for n in e}
        pairs = []
        for i, a in enumerate(rs):
            for b in rs[i + 1:]:
                got = next((g for g in (self.side(a, b, e) for e in edges) if g), None)
                if got:
                    s, strength, run = got
                    pairs.append((-strength, i, a, b, s, strength == 0 and set(run) <= inside))
        full = {r: set() for r in rs}       # every accepted pair
        firm = {r: set() for r in rs}       # those that a grouping of stops may not undo
        for _, _, a, b, s, loose in sorted(pairs, key=lambda t: (t[0], t[1], self.rank[t[3]])):
            l, r = (a, b) if s < 0 else (b, a)
            if not _reaches(full, r, l):
                full[l].add(r)
                if not loose:
                    firm[l].add(r)
        out, left = [], list(rs)
        while left:
            r = next(x for x in left if not any(x in full[y] for y in left))
            left.remove(r)
            out.append(r)
        return _group_stoppers(out, stops, lambda a, b: _reaches(firm, a, b)) if stops else out


def _reaches(adj, a, b):
    stack, seen = [a], {a}
    while stack:
        x = stack.pop()
        if x == b:
            return True
        for y in adj[x] - seen:
            seen.add(y)
            stack.append(y)
    return False


def _group_stoppers(out, stops, reaches):
    """Move each route to the allowed position (no ordering constraint broken) next to the most routes that stop
    at the same stations on this corridor, when that is more than it has now."""
    def score(order, i):
        r = order[i]
        return sum(1 for j in (i - 1, i + 1) if 0 <= j < len(order) and stops.get(order[j]) == stops[r])

    for r in list(out):
        if not stops.get(r):
            continue
        i = out.index(r)
        best, best_s = None, score(out, i)
        rest = out[:i] + out[i + 1:]
        for k in range(len(rest) + 1):
            if any(reaches(r, x) for x in rest[:k]) or any(reaches(y, r) for y in rest[k:]):
                continue
            trial = rest[:k] + [r] + rest[k:]
            sc = score(trial, k)
            if sc > best_s:
                best, best_s = trial, sc
        if best is not None:
            out = best
    return out


def render(data, hub, routes, spacing, hub_gap=80.0, loops=True, omitted=()):
    base.SPACING, base.HUB_GAP = float(spacing), float(hub_gap)
    G = block_layout.layout(routes, hub, data)
    sk, P, EP = G["skeleton"], G["P"], G["edge_path"]

    def step_path(a, b):
        if (a, b) in EP:
            return EP[(a, b)]
        return EP[(b, a)][::-1]

    # ---- the drawn nodes of every route; a fold-back is now only a real reversal in the timetable
    retrace = 0
    for r in routes:
        path = [p for i, p in enumerate(r["path"]) if i == 0 or p != r["path"][i - 1]]
        dn = [path[0]]
        for a, b in zip(path, path[1:]):
            dn += step_path(a, b)[1:]
        r["draw"], r["tree_nodes"] = dn, path
        retrace += sum(1 for i in range(1, len(path) - 1) if path[i - 1] == path[i + 1])

    # ---- corridors oriented away from the hub; drawn edges in that orientation
    depth = sk.depth
    ost = {}            # cid -> oriented station list
    for c in sk.corridors:
        st = c["stations"]
        ost[c["id"]] = st if depth.get(st[0], 1e9) <= depth.get(st[-1], 1e9) else st[::-1]
    canon, edges_of, cors_of_edge = {}, {}, collections.defaultdict(set)
    for cid, st in ost.items():
        seq = [st[0]]
        for a, b in zip(st, st[1:]):
            seq += step_path(a, b)[1:]
        edges_of[cid] = []
        for x, y in zip(seq, seq[1:]):
            ab = canon.get((x, y)) or (x, y)
            canon[(x, y)] = canon[(y, x)] = ab
            edges_of[cid].append(ab)
            cors_of_edge[ab].add(cid)

    # ---- lane order per corridor
    order, uses = {}, collections.defaultdict(dict)     # uses[cid][rid] = (i0, i1, forward walk)
    for r in routes:
        path = r["tree_nodes"]
        at = {}
        for i, s in enumerate(path):
            for a, b in ((path[i - 1], s) if i else (None, None), (s, path[i + 1]) if i + 1 < len(path) else (None, None)):
                if a is not None:
                    at.setdefault(sk.edge_corridor[frozenset((a, b))], []).append(i)
        for cid, idx in at.items():
            st = ost[cid]
            pos = {s: j for j, s in enumerate(st)}
            i0, i1 = min(idx), max(idx)
            fwd = pos[path[i0]] <= pos[path[i1]] if path[i0] != path[i1] else True
            walk = path if fwd else path[::-1]
            w0, w1 = (i0, i1) if fwd else (len(path) - 1 - i1, len(path) - 1 - i0)
            uses[cid][r["id"]] = (w0, w1, walk)
    def direction(x, y):
        return math.atan2(P[y][1] - P[x][1], P[y][0] - P[x][0])

    lane_order = LaneOrder(routes, P, hub, depth)
    calls = {r["id"]: set(r["calls"]) for r in routes}
    for cid, rs in uses.items():
        inner = set(ost[cid][1:-1])
        stops = {rid: frozenset(inner & calls[rid]) for rid in rs}
        order[cid] = lane_order.order(rs, edges_of[cid], stops)

    # ---- offsets: per corridor, inherited from the corridor every route on it arrives by, so a route keeps its
    # lateral position through a junction (the hub's corridors are centred, as in the tree layout). The offset
    # keeps its sign when the previous corridor's canonical direction runs on into this one, and flips when the
    # previous corridor is oriented away from the shared junction.
    offs = {}
    pred = {}
    for cid, rs in uses.items():
        st = ost[cid]
        froms = collections.Counter()
        for rid, (w0, w1, walk) in rs.items():
            if walk[w0] == st[0] and w0 > 0 and st[0] != hub:
                froms[sk.edge_corridor[frozenset((walk[w0 - 1], walk[w0]))]] += 1
        # the corridor its routes arrive by: one that all of them run on (a loop service runs on it too, though it
        # may come round to this one the other way: Clapham Junction to Barnes)
        p = next((c for c, _ in froms.most_common() if set(rs) <= set(uses[c])), None)
        if p is not None and ost[p][0] == ost[p][-1]:
            p = None                    # a balloon: no single direction to carry on from
        pred[cid] = (p, 1.0 if (p is not None and ost[p][-1] == st[0]) else -1.0) if p is not None else None

    def arrival(cid, p):
        """Direction (unit vector) the routes of pred corridor p arrive at cid's first station in."""
        v, pst = ost[cid][0], ost[p[0]]
        if p[1] > 0 and pst[-1] == v and len(pst) > 1:
            a = step_path(pst[-2], v)[-2]
        elif p[1] < 0 and pst[0] == v and len(pst) > 1:
            a = step_path(v, pst[1])[1]
        else:
            return None
        return unit(P[a], P[v])

    def jog_shift(cid, p):
        """Sideways distance from the line the routes arrive on (through the junction) to the first segment of
        cid's corridor polyline that runs parallel to it, if that segment comes within two segments of the
        junction; None otherwise."""
        poly = G["corridor_poly"].get(cid)
        d = arrival(cid, p)
        if not poly or d is None or len(poly) < 3:
            return None
        v = ost[cid][0]
        if math.dist(poly[0], P[v]) > 0.5:
            poly = poly[::-1]
        if math.dist(poly[0], P[v]) > 0.5:
            return None
        nrm = (d[1], -d[0])
        for q0, q1 in list(zip(poly, poly[1:]))[1:3]:
            u = unit(q0, q1)
            if abs(u[0] - d[0]) < 1e-6 and abs(u[1] - d[1]) < 1e-6:
                return nrm[0] * (q0[0] - P[v][0]) + nrm[1] * (q0[1] - P[v][1])
        return None

    def close_gaps(o):
        """Inherited lanes with holes where other routes turned off: the longest unbroken run of lanes stays where
        it is and the rest close up beside it, keeping their order (one line moves over, not the whole bundle)."""
        rs_ = sorted(o, key=lambda r: -o[r])
        if len(rs_) < 2:
            return o
        runs, s = [], 0
        for i in range(1, len(rs_) + 1):
            if i == len(rs_) or abs((o[rs_[i - 1]] - o[rs_[i]]) - PITCH) > 1e-6:
                runs.append((i - s, s))
                s = i
        _, s = max(runs, key=lambda t: (t[0], -abs(o[rs_[t[1]]])))
        return {r: o[rs_[s]] - (i - s) * PITCH for i, r in enumerate(rs_)}

    shift = {}          # cid -> sideways shift of its whole bundle (settle_shifts); corridors after it inherit it

    def solve(cid, stack=()):
        if cid not in offs:
            o = own_lanes(cid, stack)
            offs[cid] = {rid: v + shift.get(cid, 0.0) for rid, v in o.items()}
        return offs[cid]

    def own_lanes(cid, stack):
        rs = order[cid]
        n = len(rs)
        p = pred.get(cid)
        if p is not None and p[0] not in stack and p[0] in order:
            po = solve(p[0], stack + (cid,))
            # keep the inherited offsets only while the bundle stays about as compact as a centred one: the
            # layout kept corridors apart by their own lane counts, so a lone route cannot ride 20 px off its axis
            st = ost[cid]
            # ... except straight on through a plain station where a side branch leaves (its first drawn step has
            # no waypoint): re-centred there, the routes going on would jog sideways across the branch's lanes
            straight_on = st[0] not in G["junctions"] and st[0] != hub and len(st) > 1 and len(step_path(st[0], st[1])) == 2
            if not straight_on and st[0] != hub and len(st) > 1:
                # ... or straight on through a junction (the main line on through Clapham Junction while the Windsor
                # lines turn off): re-centred, the whole bundle would jog sideways there
                d_in = arrival(cid, p)
                first = step_path(st[0], st[1])
                d_out = unit(P[first[0]], P[first[1]])
                straight_on = d_in is not None and abs(d_in[0] - d_out[0]) < 1e-6 and abs(d_in[1] - d_out[1]) < 1e-6
            if all(rid in po for rid in rs) and (straight_on or max(abs(po[rid]) for rid in rs) <= (n - 1) / 2 * PITCH + PITCH + 1e-6):
                return close_gaps({rid: p[1] * po[rid] for rid in rs})
            if all(rid in po for rid in rs):
                # a corridor that leaves the junction by a short jog onto a line parallel to the one its routes
                # arrive on (Streatham Hill beside Streatham Common at Balham): measured from that parallel line,
                # the routes' arriving lanes may already be compact, so they keep them and run straight on
                D = jog_shift(cid, p)
                if D is not None:
                    shifted = {rid: p[1] * po[rid] - D for rid in rs}
                    if max(abs(v) for v in shifted.values()) <= (n - 1) / 2 * PITCH + PITCH + 1e-6:
                        return shifted
                # re-centred, but in the order the routes arrive in, so they do not swap sides at the junction
                rs = sorted(rs, key=lambda rid: -p[1] * po[rid])
        return {rid: ((n - 1) / 2 - i) * PITCH for i, rid in enumerate(rs)}

    runs_on = {}        # (cid, rid) -> the drawn edges of the corridor the route runs on
    for cid, rs in uses.items():
        for rid, (w0, w1, walk) in rs.items():
            seq = []
            for a, b in zip(walk[w0:w1 + 1], walk[w0 + 1:w1 + 1]):
                seq += step_path(a, b)[1:] if seq else step_path(a, b)
            runs_on[(cid, rid)] = {canon.get(e) for e in zip(seq, seq[1:])}

    def edge_lanes():
        """Lanes, offsets and outermost offsets of every drawn edge, for the corridors' current shifts."""
        offs.clear()
        for cid in order:
            solve(cid)
        # a side branch off a spoke leaves from a waypoint just beyond its station, straight on from the line it came
        # by: on that stub its routes keep the lanes they arrived in, and move to the branch's own lanes only as it
        # turns away (re-centred on the stub, they would cut across the routes going straight on, which keep theirs)
        stub = collections.defaultdict(dict)
        for cid, st in ost.items():
            p = pred.get(cid)
            if p is None or p[0] not in offs or cid not in offs or len(st) < 2:
                continue
            seq = step_path(st[0], st[1])
            if len(seq) != 3 or seq[1] != "j:" + str(st[0]):
                continue   # only the straight stub a spoke's side branch leaves by (not a corridor's own bend points)
            po = offs[p[0]]
            if all(rid in po for rid in offs[cid]):
                stub[canon[(seq[0], seq[1])]].update({rid: p[1] * po[rid] for rid in offs[cid]})
        # drawn edges: lanes and offsets; an edge shared by several corridors (a junction stub) takes them all
        lanes, eoffs = {}, {}
        for ab, cids in cors_of_edge.items():
            here = {}
            for cid in cids:
                if cid not in offs:
                    continue
                for rid in order[cid]:
                    if ab in runs_on[(cid, rid)]:
                        here[rid] = offs[cid][rid]
            if len(cids) > 1 and here:
                # a shared stub: keep every route's offset from its corridor only if they do not collide
                vals = sorted(here.values())
                if any(b - a < PITCH - 1e-6 for a, b in zip(vals, vals[1:])):
                    rs = lane_order.order(here, [ab])
                    n = len(rs)
                    here = {rid: ((n - 1) / 2 - i) * PITCH for i, rid in enumerate(rs)}
            lanes[ab] = sorted(here, key=lambda rid: -here[rid])
            eoffs[ab] = here
        for ab, here in stub.items():
            vals = sorted(here.values())
            if set(here) == set(eoffs.get(ab, {})) and all(b - a >= PITCH - 1e-6 for a, b in zip(vals, vals[1:])):
                eoffs[ab] = here
                lanes[ab] = sorted(here, key=lambda rid: -here[rid])
        ext = {ab: (min(o.values()), max(o.values())) for ab, o in eoffs.items() if o}
        return lanes, eoffs, ext

    lanes, eoffs, ext = edge_lanes()

    def off(rid, a, b):
        ab = canon[(a, b)]
        s = eoffs.get(ab, {}).get(rid)
        if s is None:
            s = ext.get(ab, (0.0, 0.0))[1] + PITCH
        d = unit(P[ab[0]], P[ab[1]])
        return (d[1] * s, -d[0] * s)

    # ---- shift whole bundles sideways where that keeps lines apart at a junction. A bundle that turns off is
    # centred on its corridor, which can carry it across the routes it turns away from (Ashford: the Folkestone
    # lines cut the corner of the Canterbury line). Judged on the curves as drawn within REACH of each junction.
    drawn = {r["id"]: r["draw"] for r in routes}
    passing = {}        # junction -> [(route, the part of its drawn nodes near the junction)]
    for v in sk.nodes:
        if v == hub or len(sk.ends[v]) < 2:
            continue
        for rid, dn in drawn.items():
            for i, n in enumerate(dn):
                if n != v:
                    continue
                lo = hi = i
                while lo > 0 and dn[lo] != hub and (lo == i or math.dist(P[dn[lo]], P[v]) < REACH):
                    lo -= 1
                while hi + 1 < len(dn) and dn[hi] != hub and (hi == i or math.dist(P[dn[hi]], P[v]) < REACH):
                    hi += 1
                passing.setdefault(v, []).append((rid, tuple(dn[lo:hi + 1])))
    curves, costs = {}, {}

    def wobbles(rid, nodes):
        """How often a route sidesteps while running straight on: same direction, another lane."""
        k = 0
        for a, b, c in zip(nodes, nodes[1:], nodes[2:]):
            if b != hub and abs(wrap(direction(a, b) - direction(b, c))) < 1e-6:
                k += math.dist(off(rid, a, b), off(rid, b, c)) > 0.5
        return k

    def curve(rid, part, v):
        key = (rid, part, v) + tuple(round(eoffs.get(canon[e], {}).get(rid, 0.0), 2) for e in zip(part, part[1:]))
        if key not in curves:
            line = LineString(hm.path_geom(rid, part, off, P)[1])
            curves[key] = (key, line.intersection(Point(P[v]).buffer(REACH, 8)), wobbles(rid, part))
        return curves[key]

    def tangle(v):
        """Crossings between routes near junction v, half for each pair that touch without crossing, and WOBBLE for
        each route that sidesteps (without it the 21 main lines through Clapham Junction all moved over by a lane
        to save one crossing with the lines turning off)."""
        got = [curve(rid, part, v) for rid, part in passing[v]]
        key = tuple(k for k, _, _ in got)
        if key not in costs:
            total = WOBBLE * sum(w for _, _, w in got)
            for i, ((ka, *_), la, _) in enumerate(got):
                for (kb, *_), lb, _ in got[i + 1:]:
                    if ka == kb or la.distance(lb) >= base.LINE_W + 0.6:
                        continue
                    x = la.intersection(lb)
                    total += max(0.5, sum(1 for g in getattr(x, "geoms", [x]) if g.geom_type == "Point" and not g.is_empty))
            costs[key] = total
        return costs[key]

    def settle_shifts():
        nonlocal lanes, eoffs, ext

        def total():
            return sum(tangle(v) for v in passing)

        now = total()
        for _ in range(SHIFT_PASSES):
            before = now
            for cid in sorted(order, key=lambda c: (depth.get(ost[c][0], 1e9), c)):
                ends = [v for v in (ost[cid][0], ost[cid][-1]) if v in passing]
                if hub in (ost[cid][0], ost[cid][-1]) or not any(tangle(v) for v in ends):
                    continue
                was = shift.get(cid, 0.0)
                room = (len(order[cid]) - 1) / 2 * PITCH + SHIFT_MAX
                best = (now, abs(was), was)
                for k in range(-4, 5):
                    shift[cid] = k * PITCH / 2
                    lanes, eoffs, ext = edge_lanes()
                    if k and max(abs(x) for x in offs[cid].values()) > room + 1e-6:
                        continue
                    best = min(best, (total(), abs(shift[cid]), shift[cid]))
                shift[cid] = best[2]
                now = best[0]
                lanes, eoffs, ext = edge_lanes()
            if now >= before:
                break

    settle_shifts()

    # ---- the drawn edge that reaches every station (for capsules and label anchors)
    end_edge = {}
    for cid, st in ost.items():
        prev = st[0]
        for s in st[1:]:
            seq = step_path(prev, s)
            end_edge.setdefault(s, canon[(seq[-2], seq[-1])])
            prev = s
    for cid, st in ost.items():
        if st[0] not in end_edge and edges_of[cid]:
            end_edge[st[0]] = edges_of[cid][0]
    bundle_r = {}
    for n in G["junctions"] | {hub}:
        w = max([abs(v) for ab in cors_of_edge for v in ext.get(ab, (0, 0)) if n in ab] or [0.0])
        bundle_r[n] = w + PITCH + 10
    # two wide bundles leaving the hub 45 degrees apart cross just outside the pill: allowed there, but reported
    bundle_r[hub] = max(bundle_r[hub] * 2.2, G["hub_r"] * 1.5 + PITCH)
    # a junction's dots and capsule lie across its busiest line (York: across the main line, not the Harrogate
    # line that happened to place it first)
    for n in G["junctions"]:
        if n == hub:
            continue
        busiest = max(((len(o), str(ab), ab) for ab, o in eoffs.items() if n in ab and o), default=None)
        if busiest:
            a, b = busiest[2]
            G["tangent"][n] = math.atan2(P[b][1] - P[a][1], P[b][0] - P[a][0])
    scene = {"P": P, "hub_r": G["hub_r"], "off": off, "ext": ext, "lanes": lanes, "end_edge": end_edge,
             "is_leaf": lambda n: n in G["leaf"], "dirs": G["tangent"], "retrace": retrace,
             "n_loops": sum(1 for c in sk.corridors if c["block"] is not None),
             "junction_centres": [(n, bundle_r[n]) for n in G["junctions"] | {hub}]}
    global LAST
    LAST = {"order": order, "offs": offs, "eoffs": eoffs, "ost": ost, "pred": pred, "G": G}
    svg, report, failures = hm.draw_scene(data, hub, routes, scene, spacing, omitted)
    report["wobbles"] = sum(wobbles(r["id"], r["draw"]) for r in routes)
    report["blocks"] = {b: dict(info) for b, info in G["blocks"].items()}
    return svg, report, failures
