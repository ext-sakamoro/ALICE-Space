#!/usr/bin/env python3
"""Generate tests/golden/plane_rect.csv: Japan Plane Rectangular coordinates
(zones 1..19, EPSG:6669..6687 on the GRS80 geographic CRS EPSG:6668) computed
by PROJ through pyproj, an implementation that shares no code with
src/plane_rect.rs (PROJ's own extended transverse Mercator).

Each row: zone, latitude and longitude in degrees (the exact decimal written),
then PROJ's northing x and easting y in metres, printed with 17 significant
digits. Points: a 9 x 9 grid of +-2 degrees of latitude and +-2.5 degrees of
longitude around each zone origin, plus the origin itself.

Usage:
    python3 scripts/gen_plane_rect_golden.py           # write
    python3 scripts/gen_plane_rect_golden.py --check   # compare
"""

import pathlib
import sys

from pyproj import Transformer

OUT = pathlib.Path(__file__).resolve().parent.parent / "tests" / "golden" / "plane_rect.csv"

ORIGINS = [
    (33, 0, 129, 30), (33, 0, 131, 0), (36, 0, 132, 10), (33, 0, 133, 30),
    (36, 0, 134, 20), (36, 0, 136, 0), (36, 0, 137, 10), (36, 0, 138, 30),
    (36, 0, 139, 50), (40, 0, 140, 50), (44, 0, 140, 15), (44, 0, 142, 15),
    (44, 0, 144, 15), (26, 0, 142, 0), (26, 0, 127, 30), (26, 0, 124, 0),
    (26, 0, 131, 0), (20, 0, 136, 0), (26, 0, 154, 0),
]


def rows():
    out = ["zone,lat_deg,lon_deg,x_m,y_m"]
    for zone, (ld, lm, od, om) in enumerate(ORIGINS, start=1):
        tr = Transformer.from_crs("EPSG:6668", f"EPSG:{6668 + zone}")
        lat0 = ld + lm / 60.0
        lon0 = od + om / 60.0
        pts = [(lat0, lon0)]
        for i in range(9):
            for j in range(9):
                pts.append((lat0 - 2.0 + 0.5 * i, lon0 - 2.5 + 0.625 * j))
        for lat, lon in pts:
            # EPSG axis order: (lat, lon) in, (northing x, easting y) out
            x, y = tr.transform(lat, lon)
            out.append(f"{zone},{lat!r},{lon!r},{x:.17g},{y:.17g}")
    return "\n".join(out) + "\n"


def main():
    text = rows()
    if "--check" in sys.argv:
        if OUT.read_text(encoding="utf-8") != text:
            print("plane_rect.csv differs from PROJ", file=sys.stderr)
            return 1
        print(f"plane_rect.csv matches ({text.count(chr(10)) - 1} rows)")
        return 0
    OUT.write_text(text, encoding="utf-8")
    print(f"wrote {OUT} ({text.count(chr(10)) - 1} rows)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
