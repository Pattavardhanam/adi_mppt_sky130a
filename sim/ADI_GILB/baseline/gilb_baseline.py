#!/usr/bin/env python3
"""
Throwaway Gilbert-cell baseline bench (not cicsim). Ideal tails, RD loads.
Put in sim/ADI_GILB/baseline/ and run:  python3 gilb_baseline.py [--corner tt] [--temp 27] [--dry]

Topology (Razavi (d)): lower pair M5/M6 (X port, gates xp/xn) with two 40 uA
ideal tails and an optional Rs between the sources; quad M1-M4 (Y port) with RD
loads to VDD. Differential output Vo = v(op)-v(on).

Metrics per variant (all from DC sweeps):
  FS output and equivalent dI = Vo/RD at (xfs, yfs)
  gain slope s = d ln G / d ln V, G = Vo/(x*y), measured between 0.5 FS and FS
  and between 0.2 FS and FS (negative = compression), for both ports
  headroom: tail node, lower-pair Vds, output node vs quad requirement
Spec: |s| <= 0.1 (goal), 0.2 (hard limit).

Env: PDK_ROOT (default /foss/pdks), PDK (default sky130A) or SKY130_LIB=full path
to sky130.lib.spice. Models are the ngspice ones; check the path on your machine.
"""
import argparse
import os
import pathlib
import subprocess
import sys

import numpy as np

PDK_ROOT = os.environ.get("PDK_ROOT", "/foss/pdks")
PDK = os.environ.get("PDK", "sky130A")
LIB = os.environ.get(
    "SKY130_LIB", f"{PDK_ROOT}/{PDK}/libs.tech/ngspice/sky130.lib.spice"
)

# xcm/ycm: input common modes [V]; wl/ll lower pair, wq/lq quad [um];
# rd: load [ohm]; rs: resistor between lower-pair sources [ohm] (0.001 = none)
# xfs/yfs: full-scale differential inputs [V]
VARIANTS = {
    "A1_naive": dict(xcm=0.9, ycm=1.1, wl=12, ll=1, wq=3, lq=0.5, rd=7500,
                     rs=0.001, xfs=0.25, yfs=0.25),
    "A2_widequad": dict(xcm=0.9, ycm=1.4, wl=12, ll=1, wq=8, lq=4, rd=7500,
                        rs=0.001, xfs=0.25, yfs=0.20),
    "A3_degen": dict(xcm=0.9, ycm=1.4, wl=12, ll=1, wq=8, lq=4, rd=7500,
                     rs=7500, xfs=0.25, yfs=0.20),
    # A3 fails the tail headroom (tail node 0.075 V): try a wider lower pair
    # (lower Vgs -> higher tail node) or a higher X common mode
    "A4_degen_w24": dict(xcm=0.9, ycm=1.4, wl=24, ll=1, wq=8, lq=4, rd=7500,
                         rs=7500, xfs=0.25, yfs=0.20),
    "A5_degen_cm1v0": dict(xcm=1.0, ycm=1.5, wl=12, ll=1, wq=8, lq=4, rd=7500,
                           rs=7500, xfs=0.25, yfs=0.20),
    "A6_degen_y015": dict(xcm=0.9, ycm=1.4, wl=12, ll=1, wq=8, lq=4, rd=7500,
                          rs=7500, xfs=0.25, yfs=0.15),
    # Regular-Vt devices do not close the 1.8 V stack (A3-A6). The quad Vgs
    # (~0.85 V) is the biggest term in ycm >= Vdsat_tail + Vov_low + Vgs_quad,
    # so try an LVT quad, which lowers the needed Y CM by about the Vt delta.
    # These are a scan, not predictions: look at tail node, lower-pair Vds
    # and the out node margin together.
    "A7_lvtq_cm12": dict(xcm=0.9, ycm=1.2, wl=12, ll=1, wq=8, lq=4, rd=7500,
                         rs=7500, xfs=0.25, yfs=0.20, mq="lvt", vtq=0.25),
    "A8_lvtq_x10_y13": dict(xcm=1.0, ycm=1.3, wl=12, ll=1, wq=8, lq=4,
                            rd=7500, rs=7500, xfs=0.25, yfs=0.20, mq="lvt",
                            vtq=0.25),
    "A9_lvtboth": dict(xcm=0.8, ycm=1.2, wl=12, ll=1, wq=8, lq=4, rd=7500,
                       rs=7500, xfs=0.25, yfs=0.20, mq="lvt", ml="lvt",
                       vtq=0.25),
}

NMOS = {"svt": "sky130_fd_pr__nfet_01v8", "lvt": "sky130_fd_pr__nfet_01v8_lvt"}

XS = [0.0 if abs(x) < 1e-9 else round(float(x), 3)
      for x in np.arange(-0.25, 0.2501, 0.025)]
YS = np.round(np.arange(-0.25, 0.2501, 0.005), 3)

TEMPLATE = """* Gilbert baseline - @NAME@
.lib @LIB@ @CORNER@
.temp @TEMP@
.param xcm=@XCM@ ycm=@YCM@ rd=@RD@ rs=@RS@
vdd vdd 0 1.8
vxd xd 0 dc 0
vyd yd 0 dc 0
bxp xp 0 v='xcm+v(xd)/2'
bxn xn 0 v='xcm-v(xd)/2'
byp yp 0 v='ycm+v(yd)/2'
byn yn 0 v='ycm-v(yd)/2'
xm5 na xp sa 0 @ML@ w=@WL@ l=@LL@ nf=1
xm6 nb xn sb 0 @ML@ w=@WL@ l=@LL@ nf=1
rsd sa sb 'rs'
i1 sa 0 dc 40u
i2 sb 0 dc 40u
xm1 op yp na 0 @MQ@ w=@WQ@ l=@LQ@ nf=1
xm2 on yn na 0 @MQ@ w=@WQ@ l=@LQ@ nf=1
xm3 op yn nb 0 @MQ@ w=@WQ@ l=@LQ@ nf=1
xm4 on yp nb 0 @MQ@ w=@WQ@ l=@LQ@ nf=1
rdp vdd op 'rd'
rdn vdd on 'rd'
.control
set wr_singlescale
set wr_vecnames
foreach xv @XLIST@
  alter vxd dc = $xv
  dc vyd -0.25 0.25 0.005
  let vod = v(op)-v(on)
  wrdata @OUT@/x_$xv vod v(sa) v(sb) v(na) v(nb) v(op) v(on)
end
.endc
.end
"""


def render(name, p, corner, temp, outdir):
    rep = {
        "@NAME@": name, "@LIB@": LIB, "@CORNER@": corner, "@TEMP@": str(temp),
        "@XCM@": str(p["xcm"]), "@YCM@": str(p["ycm"]), "@RD@": str(p["rd"]),
        "@RS@": str(p["rs"]), "@WL@": str(p["wl"]), "@LL@": str(p["ll"]),
        "@WQ@": str(p["wq"]), "@LQ@": str(p["lq"]),
        "@ML@": NMOS[p.get("ml", "svt")], "@MQ@": NMOS[p.get("mq", "svt")],
        "@XLIST@": " ".join(f"{x:g}" for x in XS), "@OUT@": str(outdir),
    }
    s = TEMPLATE
    for k, v in rep.items():
        s = s.replace(k, v)
    return s


def load(outdir):
    cols = {k: [] for k in ("vod", "sa", "sb", "na", "nb", "op", "on")}
    for x in XS:
        a = np.loadtxt(outdir / f"x_{x:g}", skiprows=1)
        if a.shape[1] == 14:  # scale repeated per vector
            a = a[:, [0, 1, 3, 5, 7, 9, 11, 13]]
        assert a.shape[0] == len(YS), (a.shape, len(YS))
        for i, k in enumerate(cols):
            cols[k].append(a[:, i + 1])
    return {k: np.array(v) for k, v in cols.items()}  # [ix, iy]


def bil(Z, x, y):
    X = np.array(XS)
    i = int(np.clip(np.searchsorted(X, x) - 1, 0, len(X) - 2))
    t = (x - X[i]) / (X[i + 1] - X[i])
    z0 = np.interp(y, YS, Z[i])
    z1 = np.interp(y, YS, Z[i + 1])
    return z0 * (1 - t) + z1 * t


def metrics(d, p):
    xfs, yfs = p["xfs"], p["yfs"]
    vo = d["vod"]
    G = lambda x, y: abs(bil(vo, x, y)) / (x * y)
    s = lambda a, b, r: float(np.log(G(*a) / G(*b)) / np.log(r))
    m = {
        "Vo_mV": 1e3 * bil(vo, xfs, yfs),
        "dI_uA": 1e6 * bil(vo, xfs, yfs) / p["rd"],
        "sy_half": s((xfs, yfs), (xfs, yfs / 2), 2),
        "sy_full": s((xfs, yfs), (xfs, 0.2 * yfs), 5),
        "sx_half": s((xfs, yfs), (xfs / 2, yfs), 2),
        "sx_full": s((xfs, yfs), (0.2 * xfs, yfs), 5),
        # G(x,y) is not separable: the slope in one port depends on where the
        # other port sits, so sample it at several positions of the other port
        "sy_at": {f: s((f * xfs, yfs), (f * xfs, yfs / 2), 2)
                  for f in (0.25, 0.5, 1.0)},
        "sx_at": {f: s((xfs, f * yfs), (xfs / 2, f * yfs), 2)
                  for f in (0.25, 0.5, 1.0)},
    }
    X = np.array(XS)
    ix = (X >= 0) & (X <= xfs + 1e-9)
    iy = (YS >= 0) & (YS <= yfs + 1e-9)
    reg = lambda k: d[k][np.ix_(ix, iy)]
    m["tail_min"] = float(min(reg("sa").min(), reg("sb").min()))
    m["vds_low_min"] = float(min((reg("na") - reg("sa")).min(),
                                 (reg("nb") - reg("sb")).min()))
    m["out_min"] = float(min(reg("op").min(), reg("on").min()))
    # assumed quad Vt incl. body effect: 0.45 V regular, 0.25 V LVT (check it!)
    m["out_need"] = p["ycm"] + yfs / 2 - p.get("vtq", 0.45)
    return m


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--corner", default="tt")
    ap.add_argument("--temp", type=float, default=27)
    ap.add_argument("--dry", action="store_true", help="write netlists only")
    ap.add_argument("--only", default=None, help="run one variant")
    a = ap.parse_args()

    base = pathlib.Path("gilb_baseline_out")
    rows = []
    for name, p in VARIANTS.items():
        if a.only and a.only != name:
            continue
        out = base / f"{name}_{a.corner}_{a.temp:g}"
        out.mkdir(parents=True, exist_ok=True)
        net = out / f"{name}.spi"
        net.write_text(render(name, p, a.corner, a.temp, out))
        if a.dry:
            print("wrote", net)
            continue
        r = subprocess.run(["ngspice", "-b", "-o", str(out / "ngspice.log"),
                            str(net)], capture_output=True, text=True)
        if r.returncode != 0:
            print(f"{name}: ngspice failed, see {out}/ngspice.log")
            continue
        try:
            rows.append((name, p, metrics(load(out), p)))
        except Exception as e:  # missing/shape-mismatched output
            print(f"{name}: could not parse output ({e}); see {out}")
            log = out / "ngspice.log"
            if log.exists():
                print("  --- tail of ngspice.log ---")
                print("  " + "\n  ".join(log.read_text().splitlines()[-8:]))
    if a.dry:
        return
    print(f"\ncorner={a.corner} temp={a.temp:g}C  (slope: negative = compression;"
          " spec |s|<=0.1 goal, 0.2 hard)")
    for name, p, m in rows:
        print(f"\n{name}  xfs={p['xfs']} yfs={p['yfs']} RD={p['rd']} Rs={p['rs']}"
              f" quad={p['wq']}/{p['lq']} ycm={p['ycm']}")
        print(f"  FS: Vo={m['Vo_mV']:.1f} mV  dI={m['dI_uA']:.2f} uA")
        print(f"  Y slope: 0.5-1FS {m['sy_half']:+.3f}  0.2-1FS {m['sy_full']:+.3f}")
        print(f"  X slope: 0.5-1FS {m['sx_half']:+.3f}  0.2-1FS {m['sx_full']:+.3f}")
        print("  Y slope 0.5-1FS at x=0.25/0.5/1.0 xfs: "
              + " ".join(f"{m['sy_at'][f]:+.3f}" for f in (0.25, 0.5, 1.0)))
        print("  X slope 0.5-1FS at y=0.25/0.5/1.0 yfs: "
              + " ".join(f"{m['sx_at'][f]:+.3f}" for f in (0.25, 0.5, 1.0)))
        print(f"  tail node min {m['tail_min']:.3f} V (need >= ~0.2)")
        print(f"  lower-pair Vds min {m['vds_low_min']:.3f} V (need > Vov ~0.2)")
        print(f"  out node min {m['out_min']:.3f} V vs quad need >= {m['out_need']:.3f} V")


if __name__ == "__main__":
    sys.exit(main())
