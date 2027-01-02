"""1.17: relatedness QC, origin grid across the antimeridian, cheaper MUSEUM_BIAS refits."""
import numpy as np
import pytest



def pacific_coords():
    return {"Oceania": (-18.0, 178.0), "Mexico": (20.0, -100.0), "Brazil": (-10.0, -60.0), "Asia": (21.0, 105.0)}


def test_grid_takes_the_short_way_across_the_pacific():
    from demorigin_tools import lon_arc, make_grid, on_edge
    c = pacific_coords()
    assert lon_arc([v[1] for v in c.values()]) == pytest.approx((105.0, 300.0))
    glat, glon = make_grid(c, list(c), 5.0, 5.0)
    assert glon.min() >= -180 and glon.max() < 180
    assert np.any(np.isclose(glon, 180.0) | np.isclose(glon, -180.0))          # the Pacific is searched
    assert not np.any((glon > -50) & (glon < 95))                              # Africa / the Atlantic is not
    k_mid = int(np.argmin(np.abs(glat - 0) + np.abs(np.abs(glon) - 180)))
    assert not on_edge(glat, glon, k_mid)                                       # 180 is inside the grid
    k_w = int(np.argmin(np.abs(glat - 0) + np.abs(glon - 100)))
    assert on_edge(glat, glon, k_w)                                             # the true western border


def test_grid_unchanged_away_from_the_antimeridian():
    from demorigin_tools import make_grid
    c = {"A": (0.0, 10.0), "B": (5.0, 30.0)}
    glat, glon = make_grid(c, list(c), 1.0, 2.0)
    assert glon.min() == pytest.approx(8.0) and glon.max() == pytest.approx(32.0)


def test_bootstrap_interval_across_the_antimeridian():
    from demorigin_tools import _ci
    boots = [(i, 0.0, lo) for i, lo in enumerate([178, 179, -179, -178, 177, -177] * 10)]
    ci = _ci(boots)
    w, e = ci["lon"]
    assert w > 170 and e < -170                 # [west, east] around 180, not [-178, 178]


def test_report_maps_use_a_continuous_frame():
    import make_report as mr
    c = pacific_coords()
    mr.set_plot_frame([v[1] for v in c.values()])
    try:
        assert mr.PLOT_C == pytest.approx(-157.5)
        xs = sorted(mr.px(v[1]) for v in c.values())
        assert xs == pytest.approx([-97.5, -24.5, 57.5, 97.5])   # Asia, Fiji, Mexico, Brazil in one piece
        assert mr.lon_mean([178, -100]) == pytest.approx(-141.0)  # an Oceania-Mexico ancestor in the Pacific
    finally:
        mr.PLOT_C = 0.0
    mr.set_plot_frame([10, 30])
    assert mr.PLOT_C == 0.0 and mr.px(25.0) == 25.0


def test_time_refit_keeps_tied_splits_valid():
    pytest.importorskip("moments")
    import demes
    import gadma_ci as gc
    import museum_bias as mb
    b = demes.Builder(time_units="generations")
    b.add_deme("ANC", epochs=[dict(start_size=1000, end_time=500)])
    b.add_deme("A", ancestors=["ANC"], epochs=[dict(start_size=800)])
    b.add_deme("BC", ancestors=["ANC"], epochs=[dict(start_size=900, end_time=499.9999)])  # nearly tied
    b.add_deme("B", ancestors=["BC"], epochs=[dict(start_size=700)])
    b.add_deme("C", ancestors=["BC"], epochs=[dict(start_size=600)])
    d0 = b.resolve().asdict()
    params = gc.free_parameters(d0)
    u0 = np.log([p["value"] for p in params])
    ti = [i for i, p in enumerate(params) if p["kind"] == "time"]
    assert len(ti) == 2
    # the old probe: a 2% nudge of either time breaks the graph in one direction
    for i in ti:
        bad = 0
        for sgn in (1, -1):
            try:
                gc.build(d0, params, u0 + sgn * 0.02 * np.eye(len(u0))[i])
            except Exception:
                bad += 1
        assert bad >= 1

    def valid(u):
        try:
            gc.build(d0, params, u)
            return True
        except Exception:
            return False
    x0, to_u, order = mb.time_increments(params, u0, ti, [], valid)
    assert valid(to_u(x0))
    rng = np.random.default_rng(0)
    for _ in range(50):                                   # any move of the increments stays valid
        assert valid(to_u(x0 + rng.normal(0, 2, x0.size)))
    t = np.exp(to_u(x0)[ti])
    assert t.max() == pytest.approx(500, rel=1e-3) and t.min() == pytest.approx(500, rel=1e-3)


def _family_genotypes(seed=1, L=20000):
    """8 unrelated diploids, 2 full sibs, 3 haploid sister spores of one more diploid; unlinked sites."""
    rng = np.random.default_rng(seed)
    p = rng.beta(0.6, 0.6, L)
    hap = lambda: (rng.random(L) < p).astype(int)            # noqa: E731
    G, names = [], []
    for k in range(8):
        G.append(hap() + hap())
        names.append(f"U{k}")
    mum, dad = (hap(), hap()), (hap(), hap())
    for k in range(2):
        pick = lambda par: np.where(rng.random(L) < 0.5, par[0], par[1])   # noqa: E731
        G.append(pick(mum) + pick(dad))
        names.append(f"S{k}")
    parent = (hap(), hap())
    for k in range(3):
        G.append(2 * np.where(rng.random(L) < 0.5, parent[0], parent[1]))  # haploid, on the 0..2 scale
        names.append(f"H{k}")
    return names, np.array(G, dtype=np.int8)


def test_relatedness_finds_sibs_and_sister_spores():
    import vcf_sample_qc as vq
    names, G = _family_genotypes()
    pairs, assessed = vq.relatedness(names, G, 2, {n: "P" for n in names}, ploidy={f"H{k}": 1 for k in range(3)})
    r = {(x["sample_1"], x["sample_2"]): x for x in pairs}
    unrel = [v["relatedness"] for k, v in r.items() if k[0].startswith("U") and k[1].startswith("U")]
    assert assessed["P"] and abs(np.median(unrel)) < 0.05 and max(unrel) < 0.15
    assert r[("S0", "S1")]["relatedness"] == pytest.approx(0.5, abs=0.08)
    assert r[("S0", "S1")]["relatedness_king"] == pytest.approx(0.5, abs=0.08)
    for a, b in (("H0", "H1"), ("H0", "H2"), ("H1", "H2")):
        assert r[(a, b)]["relatedness"] == pytest.approx(0.5, abs=0.08)
        assert r[(a, b)]["relatedness_king"] is None            # no hets in haploid samples
    groups = vq.relative_groups(pairs, 0.35)
    assert sorted(map(tuple, groups)) == [("H0", "H1", "H2"), ("S0", "S1")]


def test_relatedness_skips_small_populations():
    import vcf_sample_qc as vq
    names, G = _family_genotypes()
    pairs, assessed = vq.relatedness(names[:3], G[:3], 2, {n: "P" for n in names[:3]})
    assert pairs == [] and assessed == {"P": False}


def test_relatedness_two_diploids_and_three_haploid_siblings():
    """Two unrelated fruiting bodies and three sister-spore cultures: the 7 unrelated pairs set the baseline."""
    import vcf_sample_qc as vq
    names, G = _family_genotypes(seed=3)
    keep = [0, 1, 10, 11, 12]                     # U0, U1, H0, H1, H2
    sub = [names[k] for k in keep]
    pairs, assessed = vq.relatedness(sub, G[keep], 2, {n: "Oceania" for n in sub}, ploidy={f"H{k}": 1 for k in range(3)})
    groups = vq.relative_groups(pairs, 0.35)
    assert groups == [["H0", "H1", "H2"]]


def test_relatedness_not_fooled_by_masked_heterozygotes():
    """Unrelated diploids that lost most heterozygous calls (GQ-filtered low coverage, museum specimens) are
    called mostly where they are homozygous; an expectation ignoring that made them look related to everyone."""
    import vcf_sample_qc as vq
    names, G = _family_genotypes(seed=5)
    G = G.copy()
    rng = np.random.default_rng(9)
    for k in (0, 1):                               # U0, U1: 80% of hets and 10% of homs -> missing
        drop = np.where(G[k] == 1, rng.random(G.shape[1]) < 0.8, rng.random(G.shape[1]) < 0.1)
        G[k][drop] = -1
    pairs, _ = vq.relatedness(names[:8], G[:8], 2, {n: "P" for n in names[:8]})
    assert max(x["relatedness"] for x in pairs) < 0.2
    assert vq.relative_groups(pairs, 0.35) == []
