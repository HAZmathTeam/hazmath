r"""
\file examples/xd_1d_models/get_brain_network.py

Writes the input files of run_meshing.py for the network of blood vessels in

    F. Goirand, T. Le Borgne, S. Lorthois, Network-driven anomalous transport
    is a fundamental component of brain microvascular dysfunction,
    Nature Communications 12 (2021), 7295, doi:10.1038/s41467-021-27534-8

Data (CC0): Harvard Dataverse, doi:10.7910/DVN/QJDUUA, file All_files.zip.
The zip has 1.2 GB, almost all of it trajectories which are not needed here.
Only the part with the network file (12 MB) is downloaded, and no zip is kept.
A local copy is used instead if it is given with --zip, or if it is in
input/brain_data/All_files.zip. The network file is one of:

    figure (default)  the vessels with flow: 13894 segments
    raw               all vessels: 14193 segments, after removing the 500
                      artificial ones which the authors added for the
                      periodic boundary conditions

Lengths and radii are in micrometers. The numbers which are called radii in the
published file are the diameters: with them as diameters the capillaries have the
4.8 +- 0.9 micrometers given in the paper. Here they are divided by 2.

The file flow.npz, for run_brain_solver.py, has the published pressure (Pa) at the
vertices, the flow rate (m^3/s), the effective viscosity (Pa s) and the length (m)
of every vessel, and the flags of the ends of the network. The viscosity is computed from
Poiseuille's law, mu = pi r^4 (p_0 - p_1)/(8 length flow).
 With --spacing h, points on a vessel
closer than h to the previous kept point are skipped; the two ends of every
vessel are always kept.

Usage (from examples/xd_1d_models):
    python3 get_brain_network.py [--version figure|raw] [--spacing h] \
        [--zip All_files.zip] [-o input/1d_nets_3d_brain] [--mesh output/brain]
With --mesh the 3D mesh is also made, by run_meshing.py (needs
main_meshing_xd_1d.so, built by: make SRCFILE=main_meshing_xd_1d).

Created 20261222 (ltz with the help of Claude (Anthropic))
"""
import argparse
import io
import json
import pathlib
import re
import subprocess
import sys
import urllib.error
import urllib.request
import zipfile

import numpy as np

# sections of the network file which are used, see Readme_Network.txt in the zip
VERTICES, SEGMENTS, NPOINTS, POINTS, POINT_RADIUS, ARTIFICIAL, RADIUS = 1, 2, 3, 4, 5, 7, 9
LENGTH, FLOW, PRESSURE = 10, 11, 13
WANTED = (VERTICES, SEGMENTS, NPOINTS, POINTS, POINT_RADIUS, ARTIFICIAL, RADIUS, LENGTH, FLOW, PRESSURE)

SERVER = "https://dataverse.harvard.edu"
DOI = "doi:10.7910/DVN/QJDUUA"
# the server refuses the default name of urllib
AGENT = {"User-Agent": "get_brain_network.py"}
# checksums of the network files, to notice if the published data changes
CRC = {"figure": 0x1046e09f, "raw": 0x85157c09}


class RemoteFile(io.RawIOBase):
    """A file on a web server; only the requested parts are downloaded."""

    def __init__(self, url, size):
        self.url, self.size, self.pos, self.downloaded = url, size, 0, 0

    def readable(self):
        return True

    def seekable(self):
        return True

    def tell(self):
        return self.pos

    def seek(self, offset, whence=io.SEEK_SET):
        self.pos = offset + {io.SEEK_SET: 0, io.SEEK_CUR: self.pos, io.SEEK_END: self.size}[whence]
        return self.pos

    def readinto(self, buf):
        n = min(len(buf), self.size - self.pos)
        if n <= 0:
            return 0
        request = urllib.request.Request(
            self.url, headers={**AGENT, "Range": f"bytes={self.pos}-{self.pos + n - 1}"})
        with urllib.request.urlopen(request, timeout=60) as f:
            if f.status != 206:
                raise OSError("the server does not send parts of a file; download the zip and use --zip")
            data = f.read()
        if len(data) != n:
            raise OSError("incomplete download")
        buf[:n] = data
        self.pos += n
        self.downloaded += n
        return n


def open_published(server):
    """The published All_files.zip, as a RemoteFile."""
    url = f"{server}/api/datasets/:persistentId/versions/:latest/files?persistentId={DOI}"
    with urllib.request.urlopen(urllib.request.Request(url, headers=AGENT), timeout=60) as f:
        files = [x["dataFile"] for x in json.load(f)["data"]]
    for x in files:
        if x["filename"] == "All_files.zip":
            return RemoteFile(f"{server}/api/access/datafile/{x['id']}", x["filesize"])
    raise OSError(f"no All_files.zip in {DOI}")


def read_sections(zip_file, version, wanted):
    """The sections @k, k in wanted, of the network file as arrays."""
    name = f"All_files/Network1_{version.capitalize()}_Data.txt"
    lines, k = {}, None
    with zipfile.ZipFile(zip_file) as z, z.open(name) as f:
        if z.getinfo(name).CRC != CRC[version]:
            raise ValueError(f"{name} is not the file this script was written for")
        for line in io.TextIOWrapper(f, errors="replace"):
            if line.startswith("@"):
                k = int(re.match(r"@(\d+)", line).group(1))
                if k in wanted:
                    lines[k] = []
            elif k in lines and line.strip():
                lines[k].append(line)
    return {k: np.loadtxt(v) for k, v in lines.items()}


def thin(points, first, count, h):
    """Flags of the points to keep: the ends, and spacing at least h."""
    keep = np.ones(len(points), dtype=bool)
    if h <= 0:
        return keep
    for i, c in zip(first, count):
        last = points[i]
        for j in range(i + 1, i + c - 1):
            if np.linalg.norm(points[j] - last) < h:
                keep[j] = False
            else:
                last = points[j]
    return keep


def network(d, spacing=0.):
    """The network from the sections d of the published file: a dictionary."""
    x, points, point_radius, radius = d[VERTICES], d[POINTS], d[POINT_RADIUS]/2, d[RADIUS]/2  # diameters in the file
    seg, count = d[SEGMENTS].astype(int), d[NPOINTS].astype(int)

    # remove the artificial segments, and their points
    real = d[ARTIFICIAL] == 0
    on_real = np.repeat(real, count)
    length, flow, pressure = d[LENGTH][real], d[FLOW][real], d[PRESSURE]
    seg, count, radius = seg[real], count[real], radius[real]
    points, point_radius = points[on_real], point_radius[on_real]

    # skip points which are too close
    first = np.cumsum(count) - count
    keep = thin(points, first, count, spacing)
    count = np.add.reduceat(keep.astype(int), first)
    points, point_radius = points[keep], point_radius[keep]

    # keep the vertices which are on a segment, and renumber
    used = np.unique(seg)
    seg = np.searchsorted(used, seg)
    x, pressure = x[used], pressure[used]

    # effective viscosity; the median where the pressure drop is almost zero
    drop = pressure[seg[:, 0]] - pressure[seg[:, 1]]
    good = (np.abs(drop) > 1e-3) & (drop*flow > 0)
    viscosity = np.full(len(seg), np.nan)
    viscosity[good] = np.pi*(1e-6*radius[good])**4*drop[good]/(8*length[good]*flow[good])
    viscosity[~good] = np.median(viscosity[good])
    ends = np.bincount(seg.ravel(), minlength=len(x)) == 1

    # checks: every vessel starts and ends at its vertices, radii are positive
    first = np.cumsum(count) - count
    if count.min() < 2 or count.sum() != len(points):
        raise ValueError("wrong number of points on a segment")
    if max(np.abs(points[first] - x[seg[:, 0]]).max(),
           np.abs(points[first + count - 1] - x[seg[:, 1]]).max()) > 1e-3:
        raise ValueError("the ends of a segment are not its vertices")
    if radius.min() <= 0 or point_radius.min() <= 0:
        raise ValueError("the radii must be positive")
    # as in the input files of run_meshing.py, so that both give the same mesh
    x, points, point_radius, radius = (np.round(v, 6) for v in (x, points, point_radius, radius))
    return dict(vertices=x, vessels=seg, points=count, coordinates=points, point_radius=point_radius,
                radius=radius, pressure=pressure, flow=flow, viscosity=viscosity, length=length, ends=ends)


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("Usage")[0],
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--zip", help="local copy of All_files.zip (default: input/brain_data/All_files.zip if it exists, else download)")
    parser.add_argument("--server", default=SERVER, help=argparse.SUPPRESS)  # for tests
    parser.add_argument("--version", choices=("figure", "raw"), default="figure")
    parser.add_argument("--spacing", type=float, default=0., help="minimal distance of points on a vessel")
    parser.add_argument("-o", "--output_dir", default="input/1d_nets_3d_brain")
    parser.add_argument("--mesh", metavar="DIR", help="also make the 3D mesh, in this directory")
    op = parser.parse_args()

    local = pathlib.Path(__file__).resolve().parent/"input"/"brain_data"/"All_files.zip"
    if not op.zip and op.server == SERVER and local.exists():
        op.zip = local
    if op.zip:
        print(f"using {op.zip}")
        d = read_sections(op.zip, op.version, WANTED)
    else:
        try:
            remote = open_published(op.server)
            with io.BufferedReader(remote, buffer_size=2**22) as f:
                d = read_sections(f, op.version, WANTED)
                print(f"downloaded {remote.downloaded/1e6:.0f} MB from {op.server}")
        except (urllib.error.URLError, TimeoutError) as e:
            sys.exit(f"cannot download from {op.server}: {e}\n"
                     f"try again later, or get All_files.zip from https://doi.org/{DOI[4:]} and use --zip")
    net = network(d, op.spacing)
    x, seg, count, points = (net[k] for k in ("vertices", "vessels", "points", "coordinates"))
    point_radius, radius = net["point_radius"], net["radius"]

    out = pathlib.Path(op.output_dir)
    out.mkdir(parents=True, exist_ok=True)
    (out/".gitignore").write_text("*\n")  # large generated files
    np.savetxt(out/"001_coordinates_of_vertices", x, fmt="%.6f")
    np.savetxt(out/"002_segments_definition", seg, fmt="%d")
    np.savetxt(out/"003_number_of_points_by_segment", count, fmt="%d")
    np.savetxt(out/"004_coordinates_of_all_inner_points_:including_vertices:", points, fmt="%.6f")
    np.savetxt(out/"005_point_thickness", point_radius, fmt="%.6f")
    np.savetxt(out/"009_thickness", radius, fmt="%.6f")
    np.savez(out/"flow.npz", **{k: net[k] for k in ("pressure", "flow", "viscosity", "length", "ends", "points")})
    print(f"{out}: {len(x)} vertices, {len(seg)} vessels, {len(points)} points, "
          f"radius {radius.min():.2f} to {radius.max():.2f}", flush=True)

    if op.mesh:
        mesh = pathlib.Path(op.mesh).resolve()
        mesh.mkdir(parents=True, exist_ok=True)
        here = pathlib.Path(__file__).resolve().parent
        subprocess.run([sys.executable, "run_meshing.py", "-d", "3", "-i", str(out.resolve()),
                        "-o", str(mesh)], cwd=here, check=True)


if __name__ == "__main__":
    main()
