"""Phase-1 check: are the S1 half-order lines real, or baseline/leakage?
Digitises the two SwRI narrowband charts directly from the PDF markers and
compares every half-order line with (a) the test-cell background chart
converted to a 1.47 Hz bin, (b) the local inter-line floor, and tests the
fraction's sensitivity to baseline subtraction and to the k range.
Run: python3 scratch/half_order_floor.py
"""
import json, pathlib
import numpy as np
import pymupdf

PDF = pathlib.Path(__file__).with_name('refs') / 'swri_inline6_roughness_hbk.pdf'
# chart calibration: xlim/ylim points and dB range (from tick positions)
CHARTS = {
    '100': dict(page=8, x0=103.2, x1=661.8, y_lo=434.2, y_hi=140.0, db_lo=50, db_hi=110,
                fmax=300.0, rpm=749.3, f0=6.244),
    '75':  dict(page=14, x0=457.4, x1=930.7, y_lo=392.5, y_hi=138.1, db_lo=60, db_hi=105,
                fmax=120.0, rpm=683.7, f0=5.697),
}
# S1 slide 6 test-cell background, 1/1-octave dB (research/spectral_sources.md)
BG_OCT = {16: 67.6, 63: 76.1, 125: 73.9, 250: 72.2, 500: 72.4, 1000: 69.4, 2000: 67.1, 4000: 62.5}
DF_BIN = 1.454

def extract(c):
    doc = pymupdf.open(PDF); ds = doc[c['page']].get_drawings(); pts = {}
    for d in ds:
        r = d['rect']
        if d['type'] in ('f', 'fs') and 4 <= r.width <= 6 and 4 <= r.height <= 6 \
           and c['x0']-3 < r.x0 and r.x1 < c['x1']+5 and c['y_hi']-5 < r.y0 and r.y1 < c['y_lo']+5:
            pts[round((r.x0+r.x1)/2, 1)] = (r.y0+r.y1)/2
    xs = sorted(pts)
    f = np.array([(x-c['x0'])/(c['x1']-c['x0'])*c['fmax'] for x in xs])
    db = np.array([c['db_lo']+(c['y_lo']-pts[x])/((c['y_lo']-c['y_hi'])/(c['db_hi']-c['db_lo'])) for x in xs])
    return f, db

def order_energy(f, db, f0, kmax, floor_db=None):
    P = 10**(db/10)
    if floor_db is not None:
        P = np.maximum(P - 10**(floor_db/10), 0)
    vals = []
    for k in range(1, kmax+1):
        fc = k*f0; m = np.abs(f-fc) <= 0.42*f0
        vals.append(10*np.log10(P[m].sum()) if m.any() and P[m].sum() > 0 else -200.0)
    return np.array(vals)

def frac(lev):
    k = np.arange(1, len(lev)+1)
    m = k % 3 != 0
    return float(np.sum(10**(lev[m]/10)) / np.sum(10**(lev/10)))

def peaks_and_floor(f, db, f0, kmax):
    # local max in +-1 bin around each k*f0, and local valley between k and k+1
    pk = []; prom = []
    for k in range(1, kmax+1):
        m = np.abs(f-k*f0) <= f0/4
        if not m.any(): break
        i = np.where(m)[0][np.argmax(db[m])]
        pk.append(float(db[i]))
        # floor: minimum of 3 bins around the midpoint to the next order
        fm = (k+0.5)*f0; mm = np.abs(f-fm) <= 0.75*f0/2
        fl = float(db[mm].min()) if mm.any() else float(db.min())
        prom.append(float(db[i]-fl))
    return np.array(pk), np.array(prom)

out = {}
for tag, c in CHARTS.items():
    f, db = extract(c)
    f0 = c['f0']; kmax = 24 if tag == '100' else 20
    # background per 1.47 Hz bin at nearest 1/1-octave band
    bg_bin = {}
    for fb in (16, 63, 125, 250, 500, 1000, 2000, 4000):
        bw = fb * 2**0.5 - fb / 2**0.5
        bg_bin[fb] = BG_OCT[fb] - 10*np.log10(bw/DF_BIN)
    def bg_for(fc):
        # conservative: use the band at or below fc (63 Hz for fc < 125)
        fb = 63 if fc < 125 else 125 if fc < 250 else 250 if fc < 500 else 500 if fc < 1000 else 1000 if fc < 2000 else 2000 if fc < 4000 else 4000
        return bg_bin[fb]
    bg_line = np.array([bg_for(k*f0) for k in range(1, kmax+1)])
    lev = order_energy(f, db, f0, kmax)
    peak, prom = peaks_and_floor(f, db, f0, kmax)
    med_floor = float(np.median([db[np.abs(f-(k+0.5)*f0) <= 0.7].min()
                                 for k in range(1, kmax) if (np.abs(f-(k+0.5)*f0) <= 0.7).any()]))
    lev_sub = order_energy(f, db, f0, kmax, floor_db=med_floor)
    res = dict(n=len(f), df=float(np.median(np.diff(f))), floor_median=med_floor,
               bg_bin=bg_bin, frac=frac(lev), frac_sub=frac(lev_sub),
               frac_k20=frac(lev[:min(20, len(lev))]),
               min_prominence=float(prom.min()), median_prominence=float(np.median(prom)),
               min_line_minus_bg=float((lev - bg_line).min()),
               peak_minus_bg=float((peak - bg_line).min()),
               n_lines_above_bg=float(np.sum(peak > bg_line+10)),
               min_line_margin_at=int(np.argmin(peak - bg_line))+1,
               lev=lev.tolist(), peak=peak.tolist(), prom=prom.tolist())
    out[tag] = res
    print(f"=== {tag}% load  {c['rpm']} rpm  f0={f0} Hz")
    print(f"  bins={len(f)}  df={res['df']:.3f} Hz  range={f.min():.1f}-{f.max():.1f} Hz")
    print(f"  inter-line floor (median valley): {med_floor:.1f} dB / 1.47 Hz bin")
    print(f"  test-cell background converted to 1.47 Hz bin: "
          + ', '.join(f'{k} Hz {v:.1f}' for k, v in bg_bin.items()))
    print(f"  line peak minus test-cell background: min {res['peak_minus_bg']:+.1f} dB, "
          f"{int(res['n_lines_above_bg'])}/{len(peak)} lines > bg+10 dB")
    print(f"  line prominence over adjacent valley: min {res['min_prominence']:.1f}, "
          f"median {res['median_prominence']:.1f} dB")
    print(f"  half-order energy fraction: raw {100*res['frac']:.1f} %, "
          f"floor-subtracted {100*res['frac_sub']:.1f} %, k<=20 {100*res['frac_k20']:.1f} %")
    print('  k: level  peak  prominence')
    for k, (l, p, pr) in enumerate(zip(lev, peak, prom), 1):
        print(f"   {k:2d} {l:6.1f} {p:6.1f} {pr:+6.1f}")
pathlib.Path('research/swri_half_order_floor.json').write_text(json.dumps(out, indent=1))
