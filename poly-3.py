"""One SpiRob-style finger, tip at x=0, base at +X. All dimensions in mm.
Install: python -m pip install cadquery ezdxf
Run:     python spirob_scalloped.py
The STEP is the finished CAD geometry. DXF is the axial section BEFORE
trimming flats, scalloping and drilling, for editing/revolving around X in Fusion.
See Wang et al., doi:10.1016/j.device.2024.100646, Figs. 5 and 6.
The flats, core, and bore dimensions below are adjustable design choices.
AI-Generated Script
Credit: https://fab.cba.mit.edu/classes/863.25/people/JyoPari/posts/final_spirobs.html for the original script
SpiRobs team
"""
import math
import cmath
from pathlib import Path
import cadquery as cq
import ezdxf

# Original spiral. With target_length set, a cancels during normalization.
a, b = 0.8, 0.15
num_segments = 20
d_theta = math.pi / 6
target_length = 250.0  # None for original size (reduce bore/core sizes too)
epsilon = 0.01         # axial spacing between untrimmed segment origins
core_radius = 0.85     # continuous cylindrical elastic backbone
hole_diameter = 1.2    # finished CAD bore, including clearance for tendon
offset_ratio = 0.50    # tendon radius / rib radius at each rib midpoint
flat_ratio = 0.58      # center to each flat / rib radius; 1 gives round ribs
# Circular relief at each flat midpoint, as fractions of local rib radius.
# Use zero depth for the baseline. For round ribs also set flat_ratio=1.
cut_radius_ratio = 0.46
cut_depth_ratio = 0.22
min_web = 0.40         # radial design check, not a printer tolerance guarantee
clock_deg = 0          # looking along X, Group 1 points toward +Y at zero
out_dir = Path("parts")


def get_segment(i):
    """Same polar construction and rigid transform as the original script.
    Complex coordinates store x + iy. Return the upper half only for revolution.
    """
    def spiral(theta):
        return a * cmath.exp(complex(b, 1) * theta)

    t = i * d_theta
    p1, p2 = spiral(t), spiral(t + d_theta)
    factor = (1 + math.exp(2 * math.pi * b)) / 2
    p3, p4 = factor * p1, factor * p2
    length = abs(p4 - p3)
    rotate = length / (p4 - p3)
    u, v = (p1 - p3) * rotate, (p2 - p3) * rotate
    if not (0 < u.real < v.real < length and u.imag > 0
            and math.isclose(u.imag, v.imag, abs_tol=1e-9)):
        raise ValueError("Spiral creates an overhanging or invalid profile. Adjust b or d_theta.")
    return length, u.real, v.real, u.imag


def layout():
    if not (a > 0 and b > 0 and 0 < d_theta < math.pi and num_segments >= 2
            and epsilon >= 0 and 0.5 <= flat_ratio <= 1 and 0 < offset_ratio < 1
            and min(core_radius, hole_diameter, min_web) > 0):
        raise ValueError("Check spiral, segment count, spacing and manufacturing parameters.")
    raw = [get_segment(i) for i in range(num_segments)]
    gaps = epsilon * (num_segments - 1)
    scale = 1 if target_length is None else (target_length-gaps)/sum(s[0] for s in raw)
    if scale <= 0:
        raise ValueError("Length must exceed total gap length.")
    x, ribs = 0., []
    for segment in raw:
        length, left, right, radius = (v * scale for v in segment)
        ribs.append((x, x+left, x+right, x+length, radius))
        x += length + epsilon
    return ribs


def build():
    ribs = layout()
    if not 0 <= cut_depth_ratio <= cut_radius_ratio or cut_depth_ratio >= flat_ratio:
        raise ValueError("Use 0 <= depth <= cutter radius and depth < flat offset.")
    half_width = math.sqrt(cut_depth_ratio*(2*cut_radius_ratio-cut_depth_ratio))
    if cut_depth_ratio and half_width >= math.sqrt(1-flat_ratio**2):
        raise ValueError("Cutout exceeds the available flat width.")
    total = ribs[-1][3]
    # A single straight drill path per tendon. At zero gap every rib midpoint
    # lies on the same tapered guide line. With gaps use first/last midpoints.
    def station(rib):
        return (rib[0]+rib[3])/2, offset_ratio*rib[4]
    x0, r0 = station(ribs[0])
    x1, r1 = station(ribs[-1])
    slope = (r1-r0)/(x1-x0)
    def guide(x):
        return r0 + slope*(x-x0)
    h = hole_diameter/2
    footprint = h * math.hypot(1, slope)
    angles = [math.radians(clock_deg + 120*j) for j in range(3)]
    directions = [(math.cos(t), math.sin(t)) for t in angles]
    outline = [(0., 0.), (0., core_radius)]
    pieces = []
    for i, (start, left, right, end, radius) in enumerate(ribs, 1):
        lo, hi = guide(start), guide(end)
        # Conservative clearance over the full pitch. Excludes intended
        # openings on the two sloping faces of every rib.
        clearances = {
            "core": lo - footprint - core_radius,
            "round outside": radius - hi - footprint,
            "flat": flat_ratio*radius - hi/2 - footprint,
            "neighbor bore": math.sqrt(3)*lo - 2*footprint,
        }
        for name, space in clearances.items():
            if space < min_web:
                raise ValueError(f"Rib {i}, {name} clearance {space:.3f} mm. "
                                 "Increase size or adjust bore, offset or core.")
        # Clip the original slopes at the backbone for a connected DXF profile.
        u = start + (left-start)*core_radius/radius
        v = end - (end-right)*core_radius/radius
        outline.extend([(u,core_radius),(left,radius),(right,radius),(v,core_radius)])
        half = [(start,0.),(left,radius),(right,radius),(end,0.)]
        rib = cq.Workplane("XY").polyline(half).close().revolve(360,(0,0),(1,0)).val()
        if flat_ratio < 1:
            # Intersect with a triangular prism. Remaining circular arcs
            # round the three corners, each aligned with a bore.
            corners = [(2*flat_ratio*radius*c,2*flat_ratio*radius*s) for c,s in directions]
            prism = (cq.Workplane("YZ",origin=(start-1,0,0)).polyline(corners)
                     .close().extrude(end-start+2).val())
            rib = rib.intersect(prism)
        if cut_depth_ratio:
            # The flat opposite each tendon has outward normal (-c,-s).
            # Offset the cutter outside the flat for a shallow circular arc.
            tool_r = cut_radius_ratio * radius
            center = (flat_ratio-cut_depth_ratio)*radius + tool_r
            # Nearest adjacent guide is 60 degrees from this cutter.
            # Minimize center distance along its full radial range.
            near = min(hi,max(lo,center/2))
            bore_web = math.hypot(near-center/2, math.sqrt(3)*center/2) - tool_r - footprint
            core_web = center - tool_r - core_radius
            if min(bore_web,core_web) < min_web:
                raise ValueError(f"Rib {i}: cutout leaves {bore_web:.3f} mm to bore, "
                                 f"{core_web:.3f} mm to core. Reduce cut_depth_ratio.")
            cutters = [cq.Solid.makeCylinder(tool_r,end-start+2,
                       (start-1,-center*c,-center*s),(1,0,0)) for c,s in directions]
            rib = rib.cut(*cutters).clean()
        pieces.append(rib)
    outline.extend([(total,core_radius),(total,0.)])
    core = cq.Solid.makeCylinder(core_radius,total,(0,0,0),(1,0,0))
    body = core.fuse(*pieces)
    drills = []
    for c,s in directions:
        axis = cq.Vector(1,slope*c,slope*s)
        drills.append(cq.Solid.makeCylinder(h,(total+2)*axis.Length,
                      (-1,guide(-1)*c,guide(-1)*s),axis.normalized()))
    body = body.cut(*drills).clean()
    if len(body.Solids()) != 1 or not body.isValid():
        raise RuntimeError("Expected one connected, valid solid.")
    out_dir.mkdir(parents=True,exist_ok=True)
    cq.exporters.export(body,str(out_dir/"spirob_scalloped.step"))
    doc = ezdxf.new("R2010",units=ezdxf.units.MM)
    doc.modelspace().add_lwpolyline(outline,close=True)
    doc.saveas(out_dir/"scalloped_blank.dxf")
    print(f"{len(ribs)} ribs, length {total:.2f} mm, tip/base envelope diameters "
          f"{2*ribs[0][4]:.2f}/{2*ribs[-1][4]:.2f} mm. Files in {out_dir.resolve()}")
    print(f"Tendon centers at tip/base planes: {guide(0):.3f}/{guide(total):.3f} mm from X.")
    return body


if __name__ == "__main__":
    build()
