"""Generate an SVG diagram of each supplied center-basis witness."""
from fractions import Fraction as F
import json
from math import atan2, degrees
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent


def draw(n):
    w = json.loads((HERE / f"n{n}.yaml").read_text(encoding="ascii"))["witness"]
    L = F(w["side"])
    side = f"{float(L):.12f}"
    scale = 1320 / float(L)
    ink = "#122f44"
    colors = ("#268c92", "#ffa464", "#e0eaf0")
    labels = ("10° or more", "0.5° to under 10°", "Under 0.5°")
    counts = [0, 0, 0]
    svg = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="1440" height="1556" viewBox="0 0 1440 1556">',
        f'<title>{n} unit squares in a square of side {side}</title>',
        '<rect width="1440" height="1556" fill="white"/>',
        f'<g font-family="DM Sans, Arial, sans-serif" fill="{ink}">',
        f'<text x="58" y="82" font-size="54" font-weight="700">{n} unit squares</text>',
        f'<text x="1380" y="80" text-anchor="end" font-size="36">Side {side}</text>',
        f'<g transform="translate(60 1446) scale({scale} {-scale})" stroke="{ink}" stroke-width="{1.32/scale}" stroke-linejoin="round">'
    ]
    for sq in w["squares"]:
        x, y = map(F, sq["center"])
        a, b = map(F, sq["basis"])
        angle = abs(degrees(atan2(float(b), float(a))))
        group = 0 if angle >= 10 else 1 if angle >= 0.5 else 2
        counts[group] += 1
        verts = [(x+(i*a-j*b)/2, y+(i*b+j*a)/2)
                 for i, j in ((-1,-1), (1,-1), (1,1), (-1,1))]
        points = " ".join(f"{float(u):.11f},{float(v):.11f}" for u, v in verts)
        svg.append(f'<polygon id="tile{sq["id"]}" points="{points}" fill="{colors[group]}"/>')
    svg.extend([
        '</g>',
        f'<rect x="60" y="126" width="1320" height="1320" fill="none" stroke="{ink}" stroke-width="3"/>',
        '<text x="60" y="1513" font-size="26" font-weight="700">Absolute tilt</text>'
    ])
    for x, color, label, count in zip((305,690,1120), colors, labels, counts):
        svg.append(f'<rect x="{x}" y="1490" width="25" height="25" fill="{color}" stroke="{ink}"/>')
        svg.append(f'<text x="{x+40}" y="1513" font-size="25">{label} ({count})</text>')
    svg.append("</g></svg>")
    (HERE / f"n{n}.svg").write_text("\n".join(svg)+"\n", encoding="utf-8")


if __name__ == "__main__":
    for count in (sys.argv[1:] or [731, 678]):
        draw(int(count))
