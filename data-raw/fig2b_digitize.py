"""Digitize Fig. 2(b) of Minch et al., IEEE JQE 35(5) 1999, p. 773.

The figure is a 300 dpi scan, so curves are traced from the bitmap.
Render the panel first (the paper PDF is not part of the package):

  pdftoppm -f 3 -l 3 -r 300 -x 1300 -y 790 -W 1150 -H 560 -png -singlefile \
      chuang007603251.pdf fig2b

  python3 fig2b_digitize.py fig2b.png fig2b_traced.json [overlay.png]

Axes are calibrated from the plot frame: -2.0..2.0 % strain, 0.5..2.0 eV,
checked against the tick marks (every 0.5 % and 0.5 eV).

Solid lines never touch each other, so each one is a connected component.
Dashes are short separate components, chained into lines when they line up.
Dashes touching a solid line merge into it and are lost from the dashed set.
"""
import json, sys
import numpy as np
from PIL import Image, ImageDraw
from scipy import ndimage as ndi

img = Image.open(sys.argv[1]).convert("L")
a = np.array(img) < 128

def longest_run(v):
    best = cur = 0
    for b in v:
        cur = cur + 1 if b else 0
        best = max(best, cur)
    return best

colrun = np.array([longest_run(a[:, j]) for j in range(a.shape[1])])
rowrun = np.array([longest_run(a[i, :]) for i in range(a.shape[0])])
vc = np.where(colrun > 0.5 * colrun.max())[0]
hr = np.where(rowrun > 0.5 * rowrun.max())[0]
L, R = vc.min(), vc.max()
T, B = (hr[hr < a.shape[0] / 2].mean(), hr[hr > a.shape[0] / 2].mean())

# Tick marks inside the bottom frame must be evenly spaced, 8 intervals of 0.5 %
ticks = np.where(a[int(B) - 12:int(B) - 2, L:R + 1].sum(0) >= 8)[0] + L
ticks = [int(round(g.mean())) for g in np.split(ticks, np.where(np.diff(ticks) > 2)[0] + 1)]
assert len(ticks) == 9 and np.ptp(np.diff(ticks)) <= 2, ticks

strain_pct = lambda c: -2 + 4 * (c - L) / (R - L)
eg = lambda r: 2.0 - 1.5 * (r - T) / (B - T)

# Keep away from the frame, it carries minor ticks
m = np.zeros_like(a)
m[int(T) + 12:int(B) - 11, L + 13:R - 12] = True
lab, n = ndi.label(a & m, structure=np.ones((3, 3)))

def runs(col):
    idx = np.where(col)[0]
    if not len(idx):
        return []
    return [(g.mean(), len(g)) for g in np.split(idx, np.where(np.diff(idx) > 1)[0] + 1)]

solid, dashes = [], []
for k, sl in enumerate(ndi.find_objects(lab), 1):
    w = sl[1].stop - sl[1].start
    h = sl[0].stop - sl[0].start
    if w >= 100 or (w >= 40 and h >= 12):
        pts = []
        for c in range(sl[1].start, sl[1].stop):
            rs = [(r, n) for r, n in runs(lab[:, c] == k) if n <= 5]
            if len(rs) == 1:          # skip columns where a dash crosses
                pts.append((c, rs[0][0]))
        pts = np.array(pts)
        med = ndi.median_filter(pts[:, 1], size=15, mode="nearest")
        solid.append(pts[np.abs(pts[:, 1] - med) <= 1.5])
    elif 8 <= w < 100 and h < 12:
        pts = []
        for c in range(sl[1].start, sl[1].stop):
            rs = runs(lab[:, c] == k)
            if len(rs) == 1 and rs[0][1] <= 5:
                pts.append((c, rs[0][0]))
        if len(pts) >= 6:
            dashes.append(np.array(pts))

dashes.sort(key=lambda p: p[0, 0])
chains = []
for p in dashes:
    best = None
    for ch in chains:
        gap = p[0, 0] - ch[-1][-1, 0]
        if gap < 0 or gap > 60:
            continue
        allp = np.vstack(ch)
        fit = np.polyfit(allp[-60:, 0], allp[-60:, 1], 1)
        err = abs(np.polyval(fit, p[0, 0]) - p[0, 1])
        if err <= 3 and (best is None or err < best[0]):
            best = (err, ch)
    if best:
        best[1].append(p)
    else:
        chains.append([p])
dashed = [np.vstack(ch) for ch in chains if np.ptp(np.vstack(ch)[:, 0]) >= 60]

solid.sort(key=lambda p: p[:, 1].mean())
dashed.sort(key=lambda p: p[:, 1].mean())
out = {"solid": [[[round(strain_pct(c), 4), round(eg(r), 4)] for c, r in p] for p in solid],
       "dashed": [[[round(strain_pct(c), 4), round(eg(r), 4)] for c, r in p] for p in dashed]}
json.dump(out, open(sys.argv[2], "w"))
print(f"frame cols {L}-{R} rows {T:.1f}-{B:.1f}; {len(solid)} solid, {len(dashed)} dashed lines")

if len(sys.argv) > 3:
    rgb = img.convert("RGB")
    d = ImageDraw.Draw(rgb)
    for lines, col in ((solid, (220, 0, 0)), (dashed, (0, 90, 255))):
        for p in lines:
            for c, r in p:
                d.rectangle((c - 0.5, r - 1, c + 0.5, r + 1), fill=col)
    rgb.save(sys.argv[3])
