"""Read three intersections from the published vector PDF (PyMuPDF)."""
import argparse
import hashlib
import json
from pathlib import Path

import fitz

PDF_SHA256 = "5765590c9b8dc808870b48201bc21c6d6cc6a4cc7b1b3f378cec860805b5d846"


def cross(a, b):
    return a.x * b.y - a.y * b.x


def intersections(lhs, rhs):
    for line, p, q in lhs:
        if line != "l":
            raise ValueError("unexpected path segment")
        for other_line, a, b in rhs:
            if other_line != "l":
                raise ValueError("unexpected path segment")
            d, e = q-p, b-a
            det = cross(d, e)
            if abs(det) < 1e-12:
                continue
            t, u = cross(a-p, e)/det, cross(a-p, d)/det
            if 0 <= t <= 1 and 0 <= u <= 1:
                yield fitz.Point(p.x+t*d.x, p.y+t*d.y)


def read_points(pdf):
    if hashlib.sha256(pdf.read_bytes()).hexdigest() != PDF_SHA256:
        raise ValueError("expected benchmark1.pdf in arXiv:2311.06341v2 source")
    with fitz.open(pdf) as doc:
        paths = doc[0].get_drawings()
    # On this fixed page, strokes 938/966 are the 560/700 GeV ticks and
    # 967/971 the 50/250 MeV ticks. Stroke 926 is the labelled 0.2 contour.
    x0, x1 = [paths[i]["rect"].x0 for i in (938, 966)]
    y0, y1 = [paths[i]["rect"].y0 for i in (967, 971)]
    result = []
    for fraction, index in [(0.01, 4), (0.05, 3), (0.10, 2)]:
        point, = intersections(paths[index]["items"], paths[926]["items"])
        result.append(dict(r_min=fraction, delta_neff=0.2, ratio_vev=7,
                           m_N1_GeV_graph=560 + 140*(point.x-x0)/(x1-x0),
                           T_AR_MeV_graph=50 + 200*(point.y-y0)/(y1-y0),
                           xy_pdf_pt=[point.x, point.y]))
    return dict(source="arXiv:2311.06341v2/benchmark1.pdf", sha256=PDF_SHA256,
                method="left panel, centreline intersections, linear tick calibration",
                panel=dict(m_phi_A_GeV=850, m_phi_B_GeV=550, lambda_prime=1.5),
                points=result)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pdf", type=Path)
    print(json.dumps(read_points(parser.parse_args().pdf), indent=2))
