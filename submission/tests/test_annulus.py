"""Check physical flux independently of pointwise divergence and cut location."""
import sys
from pathlib import Path
import numpy as np


def verify(root):
    def table(name, count):
        t = np.genfromtxt(root / (name + ".csv"), delimiter=",", names=True)
        assert len(t) == count and all(np.isfinite(t[k]).all() for k in t.dtype.names)
        return t

    summary = table("ring", 4)
    circles = table("circles", 12)
    trace = table("crossing", 4*513)
    radial = table("radial", 4*1001)
    np.testing.assert_allclose(summary["h"], 2.**-np.arange(3, 7))
    rate = -np.diff(np.log2(summary["rel_l2"]))
    assert (abs(rate-2) < .05).all()
    assert max(summary["edge_residual"]) < 1.e-12
    assert max(summary["cut_change"]) < 1.e-12
    assert max(summary["max_div"]) < 1.e-8 and max(summary["raw_max_div"]) < 2.e-7
    assert max(summary["rk_error"]) < 3.e-6 and min(summary["raw_rk_error"]) > .1
    np.testing.assert_allclose(summary["seam_u"], -.1/np.pi, rtol=.006)
    np.testing.assert_allclose(summary["raw_seam_u"]-summary["seam_u"], .05/summary["h"])
    np.testing.assert_allclose(circles["influx"], .1, atol=5e-13, rtol=0)
    np.testing.assert_allclose(circles["raw_influx"], 0, atol=5e-13, rtol=0)
    for v in summary:
        h = v["h"]
        np.testing.assert_allclose(circles["r"][circles["h"] == h], [.5, 1, 1.5])
        a = trace[trace["h"] == h]
        np.testing.assert_allclose(a["time"], np.linspace(0, .5, 513))
        assert a["z"][0] < 0 < a["z"][-1]
        expected = np.sqrt(.85**2-.1*a["time"]/np.pi)*np.exp(1j*(a["time"]-.25))
        np.testing.assert_allclose(a["exact_x"]+1j*a["exact_z"], expected, atol=1.e-14, rtol=0)
        np.testing.assert_allclose(abs(a["x"][-1]+1j*a["z"][-1]-expected[-1]), v["rk_error"], atol=1.e-14)
        line = radial[radial["h"] == h]
        assert len(line) == 1001 and np.all(line["ur"] < 0)
        np.testing.assert_allclose(line["ur"][500], v["seam_u"])
    print("Annulus checks passed. Orders", rate, "max flux error", abs(circles["influx"]-.1).max())


if __name__ == "__main__":
    verify(Path(sys.argv[1]))
