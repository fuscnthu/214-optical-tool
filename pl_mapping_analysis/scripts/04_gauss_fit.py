"""Step 4: early simple multi-Gaussian fit of 612-655 nm (plmap/gauss_fit.py).

Rough; used only by the area-ratio panel of fig12. Takes a few minutes.
Cache: gauss_fit.npz
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np

from plmap import io, gauss_fit

if __name__ == "__main__":
    raw, w, clean, sat = io.load_all()
    o = gauss_fit.run(clean, w, sat)
    np.savez(io.cache("gauss_fit.npz"), **o)
    ok = ~np.isnan(o["Aa"])
    for nm in "ab":
        det = o["dBIC_" + nm][ok] > 10
        c = o["c" + nm][ok][det]; s = o["s" + nm][ok][det]
        print(f"component {nm}: dBIC > 10 in {det.sum()} / {ok.sum()} spectra, centre {np.median(c):.2f} nm, "
              f"FWHM {2.355 * np.median(s):.2f} nm")
