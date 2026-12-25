"""Skeleton extraction and block layout on toy networks (plans/BLOCK_LAYOUT.md)."""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))
import skeleton  # noqa: E402


def routes_of(*paths, tph=1.0):
    return [{"id": chr(65 + i), "path": list(p), "calls": set(p), "tph": tph, "toc": "T"} for i, p in enumerate(paths)]


# A Horsham-shaped network: the hub, a split station S, two arms to M (one with a leaf off it), and a line
# beyond M.  stations: hub-s ; s-a1-a2-m ; s-b1-b2-b3-m ; b2-leaf ; m-n1-n2
XY = {"hub": (0, 0), "s": (1000, 0), "a1": (2000, 300), "a2": (3000, 300), "m": (4000, 0),
      "b1": (2000, -400), "b2": (3000, -400), "b3": (3500, -300), "leaf": (3000, -900), "n1": (5000, 0), "n2": (6000, 0)}
HORSHAM = routes_of(["hub", "s", "a1", "a2", "m", "n1", "n2"],
                    ["hub", "s", "b1", "b2", "b3", "m", "n1", "n2"],
                    ["hub", "s", "b1", "b2", "leaf"])


def test_skeleton_corridors_and_blocks():
    sk = skeleton.Skeleton(HORSHAM, "hub", XY)
    assert sk.nodes == {"hub", "s", "m", "b2", "leaf", "n2"}   # leaves end a corridor too
    by_ends = {(c["a"], c["b"]): c for c in sk.corridors}
    assert set(by_ends) == {("hub", "s"), ("s", "m"), ("s", "b2"), ("b2", "m"), ("b2", "leaf"), ("m", "n2")}
    assert by_ends[("s", "m")]["stations"] == ["s", "a1", "a2", "m"]
    assert by_ends[("s", "b2")]["block"] is not None and by_ends[("hub", "s")]["block"] is None
    assert by_ends[("b2", "leaf")]["block"] is None and by_ends[("m", "n2")]["block"] is None
    assert by_ends[("s", "m")]["routes"] == {"A"} and by_ends[("s", "b2")]["routes"] == {"B", "C"}
    assert len(sk.blocks) == 1 and sk.entry(0) == "s"
    # bearings: the corridor to a1 leaves s pointing east and a little south (SVG y down: +y)
    b = sk.bearing[(by_ends[("s", "m")]["id"], 0)]
    assert abs(b) < 0.5


def test_balloon_loop_and_parallel_corridors():
    # a loop that returns to the junction it left, and two corridors between the same two junctions
    xy = {"h": (0, 0), "j": (1000, 0), "k1": (1500, 400), "k2": (2000, 0), "k3": (1500, -400),
          "p": (3000, 0), "q1": (2500, 300), "q2": (2500, -300)}
    rs = routes_of(["h", "j", "k1", "k2", "k3", "j"], ["h", "j", "q1", "p"], ["h", "j", "q2", "p"])
    sk = skeleton.Skeleton(rs, "h", xy)
    # p has two neighbours, but both routes end there and none runs through: two corridors meet at p (Liverpool Lime
    # Street, from Manchester by two lines), not one corridor from j back to j folded flat.  The balloon k1-k2-k3,
    # which a route does run round, stays one corridor
    assert sk.nodes == {"h", "j", "p"}
    balloons = [c["stations"] for c in sk.corridors if c["a"] == "j" and c["b"] == "j"]
    assert len(balloons) == 1 and set(balloons[0]) == {"j", "k1", "k2", "k3"}
    assert sorted(c["stations"][1] for c in sk.corridors if {c["a"], c["b"]} == {"j", "p"}) == ["q1", "q2"]
    assert len(sk.ends["j"]) == 5   # h-j, the balloon twice, and the two ways to p
    # with a line beyond p, p becomes a junction and the two ways to it are two corridors between j and p
    rs2 = rs + routes_of(["h", "j", "q1", "p", "x"])
    rs2[-1]["id"] = "D"
    sk2 = skeleton.Skeleton(rs2, "h", dict(xy, x=(4000, 0)))
    assert sk2.nodes == {"h", "j", "p", "x"}
    assert sum(1 for c in sk2.corridors if {c["a"], c["b"]} == {"j", "p"}) == 2


# ---------------------------------------------------------------- whole maps with the blocks engine
import pathlib  # noqa: E402
import tempfile  # noqa: E402

import pandas as pd  # noqa: E402

import hub_map as hm  # noqa: E402
import station_route_map as base  # noqa: E402

# Doncaster-Sheffield shape: two ways from the hub to shf (via rc or via mh), lines beyond, other spokes
DON_XY = dict(hub=(0, 0), c1=(-1000, -200), mx=(-2000, -300), sw=(-2500, -400), rc=(-3000, -800), mh=(-1000, -1200),
              shf=(-2000, -1800), der=(-2000, -3000), yrk=(0, 2500), lds=(-3000, 2500), kgx=(2000, -3000), hul=(3000, 1000))
DON_SERVICES = [("N", "lds hub kgx", 6), ("N", "hub c1 mx sw rc mh shf", 2), ("X", "yrk hub mh shf der", 3),
                ("T", "hul hub mh shf", 2), ("G", "lds hub", 2)]
HORSHAM_SERVICES = [("T", "hub s a1 a2 m n1 n2", 6), ("T", "hub s b1 b2 b3 m n1 n2", 4), ("T", "hub s b1 b2 leaf", 3),
                    ("U", "hub s a1 m n2", 2)]


def toy_data(tmp, xy, services):
    tmp = pathlib.Path(tmp)
    pd.DataFrame([{"TiplocCode": c, "CrsCode": c, "StationName": c.upper(), "easting": e, "northing": n}
                  for c, (e, n) in xy.items()]).to_csv(tmp / "t.csv", index=False)
    rows = []
    for toc, pat, n in services:
        seq = pat.split()
        for day in ("20260908", "20260909"):
            for hour in range(9, 16):
                for k in range(max(1, n // 2)):
                    for s in (seq, seq[::-1]):
                        times = ["%02d:%02d:00" % (hour, (5 * i + 3 * k) % 60) for i in range(len(s))]
                        rows.append({"service_date": day, "rid": "%s%s%d%d%s" % (day, s[0], hour, k, toc), "toc": toc,
                                     "train_id": "1A00", "pattern": ",".join(s), "times": ",".join(times)})
    pd.DataFrame(rows).to_csv(tmp / "p.csv", index=False)
    return base.Data(str(tmp / "p.csv"), str(tmp / "t.csv"))


def build(data, hub, engine, monkeypatch, spacing=80):
    monkeypatch.setattr(hm, "SPACINGS", [spacing])
    monkeypatch.setattr(hm, "HUB_GAPS", [80])
    monkeypatch.setattr(hm, "ALL_SPACINGS", [spacing])
    monkeypatch.setattr(hm, "ALL_GAPS", [80])
    monkeypatch.setattr(hm, "STUB_METRIC", True)
    return hm.with_engine(hm.engine(engine), lambda: hm.build_map(data, None, hub, verbose=False, mode="all"))


def test_horsham_ring_has_no_fold_back(tmp_path, monkeypatch):
    data = toy_data(tmp_path, {k: v for k, v in XY.items()}, HORSHAM_SERVICES)
    svg, routes, spacing, report, omitted = build(data, "hub", "blocks", monkeypatch)
    assert len(routes) == 4
    assert report["retrace"] == 0 and report["stubs"] == 0 and report["crossings"] == 0
    assert report["dot_overlap"] == 0 and report["branch_overlap"] == 0
    assert report["blocks"][0]["cross"] == 0 and report["blocks"][0]["slack"] < 0.5


def test_second_corridor_is_drawn_where_the_tree_folds_back(tmp_path, monkeypatch):
    data = toy_data(tmp_path, DON_XY, DON_SERVICES)
    _svg, _routes, _sp, old, _ = build(data, "hub", "old", monkeypatch)
    _svg, routes, _sp, new, _ = build(data, "hub", "blocks", monkeypatch)
    assert old["stubs"] > 0                      # the tree engine runs the Rotherham route out and back
    assert new["stubs"] == 0 and new["retrace"] == 0 and new["crossings"] == 0
    assert len(routes) == 5 and hm.hard(new) < hm.hard(old)


def test_engine_toggle_restores_settings():
    saved = (hm.LAYOUT, hm.PDF_FILTER)
    assert hm.with_engine(hm.engine("blocks"), lambda: hm.LAYOUT) == "blocks"
    assert (hm.LAYOUT, hm.PDF_FILTER) == saved


def test_nested_blocks_and_a_route_through_the_hub_twice(tmp_path, monkeypatch):
    """A block the hub is not in (entered along a spoke), a second block beyond it along another spoke, and a
    loop that leaves the hub and returns to it (a route calling at the hub twice)."""
    xy = dict(hub=(0, 0), t1=(1000, 0), s=(2000, 0), a1=(3000, 400), b1=(3000, -400), m=(4000, 0), n1=(5000, 0),
              u1=(0, 1000), v=(0, 2000), v1=(-500, 3000), v2=(500, 3000), w=(0, 4000), x=(0, 5000),
              l1=(-1000, -1000), l2=(-2000, -1500), l3=(-2000, -500))
    # (different operators, so route discovery does not merge the near-identical patterns)
    services = [("T", "hub t1 s a1 m n1", 4), ("S", "hub t1 s b1 m n1", 2),
                ("U", "hub u1 v v1 w x", 3), ("V", "hub u1 v v2 w x", 2),
                ("L", "hub l1 l2 l3 hub", 2)]
    data = toy_data(tmp_path, xy, services)
    svg, routes, _sp, rep, _ = build(data, "hub", "blocks", monkeypatch)
    assert len(routes) == 5
    assert rep["retrace"] == 0 and rep["stubs"] == 0 and rep["crossings"] == 0 and rep["dot_overlap"] == 0
    assert len(rep["blocks"]) == 3 and all(b["cross"] == 0 and b["slack"] < 0.5 for b in rep["blocks"].values())


def test_every_stop_dot_sits_on_its_route(tmp_path, monkeypatch):
    """A stop dot off its own route's line says the train stops where it does not run: a bundle turning at an
    interchange (Reading, Didcot) used to spread its dots evenly along the capsule instead of on the lanes."""
    import importlib.util, pathlib
    spec = importlib.util.spec_from_file_location("toy_station", pathlib.Path(__file__).parent.parent / "tools" / "toy_station.py")
    toy = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(toy)
    for net in ("clj", "vic", "don", "horsham"):
        xy, services, hub = toy.NETS[net]
        data = toy.make(tmp_path / net if (tmp_path / net).mkdir() is None else tmp_path / net, xy, services)
        for engine in ("blocks", "old"):
            rep = build(data, hub, engine, monkeypatch)[3]
            assert rep["dot_off_route"] == 0, (net, engine, rep["where"]["off_route"])


# ---------------------------------------------------------------- lanes at junctions
import block_render  # noqa: E402


def lane_order(paths, P, depth):
    rs = [{"id": chr(65 + i), "draw": p.split()} for i, p in enumerate(paths)]
    return block_render.LaneOrder(rs, P, "h", depth)


def test_route_that_turns_first_is_on_the_side_it_turns_to():
    """Craven Arms: one line turns right at the junction, the other goes straight on and turns right later. Both
    next turns are the same angle; the one that turns first must still be the right-hand lane."""
    P = dict(h=(0, 0), j=(0, 100), a=(-100, 200), b=(0, 200), c=(-100, 300))
    lo = lane_order(["h j b c", "h j a"], P, dict(h=0, j=1, a=2, b=2, c=3))
    assert lo.order(["A", "B"], [("h", "j")]) == ["A", "B"]


def test_routes_free_at_both_ends_keep_their_sides_when_a_corridor_runs_the_other_way():
    """Barry and Bridgend: two routes together to their ends swapped sides at each corridor whose direction
    (away from the hub) was opposite to the last one's."""
    P = dict(h=(0, 0), j=(0, 100), k=(0, 200), m=(0, 300))
    lo = lane_order(["h j k m", "h j k m", "m k j h"], P, dict(h=0, j=1, k=2, m=3))
    out = lo.order(["A", "B", "C"], [("j", "k")])
    assert lo.order(["A", "B", "C"], [("k", "j")]) == out[::-1]
    assert lo.order(["A", "B", "C"], [("k", "m")]) == out


def test_unavoidable_crossing_happens_once():
    """Two routes whose ends demand opposite sides cross at one end of their run, not at a corridor in between."""
    P = dict(h=(0, 0), s=(-100, 0), t=(100, 0), j=(0, 100), k=(0, 200), x=(-100, 300), y=(100, 300))
    # A comes from the left as seen going down the page and leaves to the other side; so does B
    lo = lane_order(["h s j k x", "h t j k y"], P, dict(h=0, s=1, t=1, j=2, k=3, x=4, y=4))
    a = lo.side("A", "B", ("j", "k"))
    assert lo.side("B", "A", ("j", "k"))[0] == -a[0] and lo.side("A", "B", ("k", "j"))[0] == -a[0]


def test_a_later_stop_is_not_passed_on_the_way_to_an_earlier_one():
    """Edinburgh: a train calling at Inverkeithing, Haymarket, Edinburgh was given Edinburgh before Haymarket
    from another train's stops, and ran out to Haymarket and back."""
    xy = dict(ink=(0, 1000), edb=(300, 0), hym=(0, 0), ber=(2000, 0))

    class Data:
        names = {}

    class NoNetwork:
        def match(self, *a):
            return None
    Data.xy = xy
    routes = [{"id": "A", "seq": ["ink", "hym", "edb", "ber"]}, {"id": "B", "seq": ["ink", "edb", "hym"]}]
    hm.with_engine(hm.engine("blocks"), lambda: hm.expand_via_pdf(routes, NoNetwork(), Data))
    assert routes[0]["path"] == ["ink", "hym", "edb", "ber"]


def test_station_beyond_the_next_stop_is_off_the_line():
    xy = dict(wea=(0, 0), eal=(1000, 0), act=(3000, 100), mid=(500, 50))
    assert hm.off_line(xy, "wea", "eal", "act") and hm.off_line(xy, "eal", "wea", "act")
    assert not hm.off_line(xy, "wea", "eal", "mid")


class NoNetwork:
    def match(self, *a):
        return None


def paths_of(xy, *seqs):
    data = type("D", (), {"names": {}, "xy": xy})
    routes = [{"id": chr(65 + i), "seq": s.split()} for i, s in enumerate(seqs)]
    hm.with_engine(hm.engine("blocks"), lambda: hm.expand_via_pdf(routes, NoNetwork(), data))
    return [" ".join(r["path"]) for r in routes]


def test_a_loop_train_passes_its_last_stops_on_the_way_out():
    """Waterloo-Hounslow loop: out non-stop through Putney and Barnes, round, and home calling at both."""
    xy = {k: (i * 1000, j * 1000) for k, i, j in [("wat", 0, 0), ("clj", 3, 0), ("wnt", 4, 0), ("put", 5, 0), ("bar", 6, 0),
          ("mor", 7, 0), ("ric", 9, 0), ("twi", 10, -1), ("hou", 9, 2), ("bre", 8, 2), ("chi", 7, 1)]}
    got = paths_of(xy, "wat clj mor ric twi hou bre chi bar put wnt", "wat clj wnt put bar mor ric")
    assert got[0] == "wat clj wnt put bar mor ric twi hou bre chi bar put wnt"


def test_a_real_reversal_passes_the_station_before_it_twice():
    """Eastbourne: non-stop through Hampden Park, reverse, and call at Hampden Park on the way back."""
    xy = dict(lew=(-20000, 0), pol=(0, 0), hmd=(3000, 0), ebn=(6000, 0), bex=(15000, 6000))
    got = paths_of(xy, "lew pol ebn hmd bex", "lew pol hmd ebn")
    assert got[0] == "lew pol hmd ebn hmd bex"


def test_no_guessed_name_match_without_coordinates():
    import nr_route_map as nrm
    net = nrm.Network.__new__(nrm.Network)
    node = {"id": 1, "x": 0, "y": 0, "name": "Mossley", "station": True}
    net.node, net.index, net.anchors, net.un_ids = {1: node}, {nrm.norm("Mossley"): {1: node}}, None, []
    net.adj = {1: {}}
    data = type("D", (), {"xy": {}})
    assert net.match("MOSLEY", "Mosley", data) is None and net.match("MSL", "Mossley", data) == 1


def clapham(n_main, n_branch):
    """Main-line routes straight on through j, branch routes turning off there, and a loop train out by the branch
    and back by the main line."""
    xy = dict(hub=(0, 0), j=(-2000, -2000), m1=(-4000, -4000), m2=(-6000, -6000), b1=(-5000, -2000),
              b2=(-8000, -2000), k=(-8000, -5000))
    services = [("L", "hub j b1 b2 k m2 m1 j hub", 2)]
    for i in range(n_main):
        xy["e%d" % i] = (-9000 + 900 * i, -9000 - 300 * i)
        services.append(("M%d" % i, "hub j m1 m2 e%d" % i, 2))
    for i in range(n_branch):
        xy["w%d" % i] = (-11000, -2500 + 900 * i)
        services.append(("W%d" % i, "hub j b1 b2 w%d" % i, 2))
    return xy, services


def test_main_line_runs_straight_through_a_junction(tmp_path, monkeypatch):
    """Clapham Junction from Waterloo: the loop train has to cross a line somewhere, and the whole main line
    sidestepped at the junction to save that one crossing."""
    data = toy_data(tmp_path, *clapham(8, 1))
    _svg, routes, _sp, report, _ = build(data, "hub", "blocks", monkeypatch)
    assert len(routes) == 10
    assert report["wobbles"] == 0
