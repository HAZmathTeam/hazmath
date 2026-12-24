r"""
\file examples/xd_1d_models/movie_brain_mesh.py

Movie of the refinement of the tissue mesh around the network of blood vessels: for
every 3rd level the mesh in one half of the box, and the network in the other half. A
tetrahedron is refined if it has more than 1 point of the network. The network is taken
from the dataset and the meshes are made by haznicsx, as in run_brain_solver.py.

    python3 movie_brain_mesh.py --zip All_files.zip [-o output/brain_movie] [--jobs 1]

writes <out>/frame_<level>.png, <out>/brain_mesh.gif (every 3rd level and the last one) and
<out>/brain_mesh.png (the last level, larger). Needs pyvista and Pillow. The last meshes
have 25 million tetrahedra: about 12 GB of memory for a job.

Created 20261223 (ltz with the help of Claude (Anthropic))
"""
import argparse
import multiprocessing
import pathlib

import haznicsx
import numpy as np
from PIL import Image

from get_brain_network import WANTED, network, read_sections
from run_brain_solver import network_mesh

HERE = pathlib.Path(__file__).resolve().parent


def draw(x, tets, y, segs, radius, png, size, text):
    import pyvista as pv
    pv.OFF_SCREEN = True
    net = pv.UnstructuredGrid({pv.CellType.LINE: segs.astype(np.int64)}, y)
    net.cell_data["diameter"] = 2*radius
    c, diag = (x.min(0) + x.max(0))/2, np.linalg.norm(np.ptp(x, axis=0))
    tissue = pv.UnstructuredGrid({pv.CellType.TETRA: tets.astype(np.int64)}, x).clip(normal="x", origin=c)
    vessels = net.clip(normal="x", origin=c, invert=False)
    # the axes on the screen
    r = np.array([56., -7, -25])
    r /= np.linalg.norm(r)
    u = np.array([-4., 52, -25])
    u -= (u @ r)*r
    u /= np.linalg.norm(u)
    s = size[1]/1000
    p = pv.Plotter(window_size=size, off_screen=True)
    p.set_background("white")
    p.add_mesh(tissue.extract_surface(), color=(0.93, 0.91, 0.87), show_edges=True, edge_color="#1c2f6b",
               line_width=max(0.8*s, 0.5), ambient=0.35)
    p.add_mesh(vessels, scalars="diameter", cmap="coolwarm", clim=[3, 49], log_scale=True, line_width=1.6*s,
               scalar_bar_args=dict(title="diameter (micrometers)", color="black", vertical=False, fmt="%.0f",
                                    n_labels=5, position_x=0.62, position_y=0.04, height=0.07, width=0.34,
                                    title_font_size=int(22*s), label_font_size=int(20*s)))
    if text:
        p.add_text(text, position="upper_left", color="black", font_size=int(15*s))
    p.camera_position = [c + 1.6*diag*np.cross(r, u), c, u]
    p.camera.clipping_range = (0.1*diag, 10*diag)
    p.screenshot(png)
    p.close()


def level(job):
    """Makes the mesh with j levels and its picture; returns the number of tetrahedra."""
    j, zipname, spacing, max_points, out, last = job
    y, segs, radius = network_mesh(network(read_sections(zipname, "figure", WANTED), spacing))
    x, tets = haznicsx.mesh_around_points(y, max_points, max_levels=j)
    nv, ns = len(x), len(tets)
    draw(x, tets, y, segs, radius, out/f"frame_{j:02d}.png", (1200, 800), f"level {j}: {ns:,} tetrahedra")
    if last:
        draw(x, tets, y, segs, radius, out/"brain_mesh.png", (2000, 1333), "")
    print(f"level {j}: {nv} vertices, {ns} tetrahedra", flush=True)
    return ns


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--zip", default=HERE/"input/brain_data/All_files.zip",
                        help="All_files.zip of the dataset, see get_brain_network.py (default: %(default)s)")
    parser.add_argument("--spacing", type=float, default=0., help="minimal distance of points on a vessel (micrometers)")
    parser.add_argument("--max-points", type=int, default=1,
                        help="largest number of points of the network in a tetrahedron (default: %(default)s)")
    parser.add_argument("-o", "--output_dir", default="output/brain_movie")
    parser.add_argument("--levels", type=int, default=35, help="the last refinement level")
    parser.add_argument("--every", type=int, default=3,
                        help="show every 3rd (default) level, and the last one")
    parser.add_argument("--first", type=int, default=0, help="the first level to compute; the other frames must exist")
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--gif", action="store_true", help="only make the movie from the frames in the output directory")
    op = parser.parse_args()
    out = pathlib.Path(op.output_dir).resolve()
    out.mkdir(parents=True, exist_ok=True)
    (out/".gitignore").write_text("*\n")  # generated files
    levels = sorted({*range(0, op.levels + 1, op.every), op.levels})
    if not op.gif:
        jobs = [(j, op.zip, op.spacing, op.max_points, out, j == op.levels)
                for j in reversed(levels) if j >= op.first]
        with multiprocessing.get_context("spawn").Pool(op.jobs, maxtasksperchild=1) as pool:
            pool.map(level, jobs, chunksize=1)
    frames = [Image.open(out/f"frame_{j:02d}.png").convert("RGB").resize((900, 600), Image.LANCZOS)
              for j in levels]
    # one palette for all frames; the color bar is repeated so that all its colors are in it
    w, h = frames[-1].size
    colors = frames[-1].crop((int(0.62*w), int(0.92*h), int(0.96*w), int(0.96*h))).resize((w, h//2), Image.NEAREST)
    sample = Image.new("RGB", (w, h + h//2))
    sample.paste(frames[-1], (0, 0))
    sample.paste(colors, (0, h))
    palette = sample.quantize(256)
    frames = [f.quantize(palette=palette, dither=Image.Dither.NONE) for f in frames]
    frames[0].save(out/"brain_mesh.gif", save_all=True, append_images=frames[1:], loop=0, optimize=True,
                   duration=[700]*(len(levels) - 1) + [4000])
    print(f"{out}/brain_mesh.gif: {(out/'brain_mesh.gif').stat().st_size/1e6:.1f} MB")
