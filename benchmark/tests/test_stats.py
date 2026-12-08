from benchmark.stats import IDENTITY_BINS, identity_bin, wilson


def test_wilson_known_values():
    assert wilson(10, 10)[1] == 1.0 and abs(wilson(10, 10)[0] - 0.7225) < 1e-3
    lo, hi = wilson(5, 10)
    assert abs(lo - 0.2366) < 1e-3 and abs(hi - 0.7634) < 1e-3
    assert wilson(0, 0) == (0.0, 1.0)
    assert wilson(0, 10)[0] == 0.0 and abs(wilson(0, 10)[1] - 0.2775) < 1e-3


def test_identity_bin_boundaries():
    assert IDENTITY_BINS == ("≥99", "97–99", "95–97", "<95")
    cases = {
        0.99: "≥99",
        0.9899: "97–99",
        0.97: "97–99",
        0.9699: "95–97",
        0.95: "95–97",
        0.9499: "<95",
        None: "n/a",
    }
    for x, want in cases.items():
        assert identity_bin(x) == want
