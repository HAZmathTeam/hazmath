r"""
\file examples/eafe_conv_diff/make_figures.py

Computes and draws the pictures of
https://hazmathteam.github.io/hazmath/convection_diffusion/,

    kxz_coarsening.gif  graphs and matchings, level by level, for the rotating flow
    kxz_ordering.png    ordering of the smoother for a constant and a rotating flow
    kxz_histories.gif   convergence histories of GMRES for five problems

and compares them, byte by byte, with the files of the web page in
../../docs/convection_diffusion.

    python3 -m pip install -r requirements.txt
    python3 make_figures.py [--out figures] [--only coarsening ordering histories]
                            [--max-cube-level 7] [--draw-only]

The files are the same only with the versions in requirements.txt: other versions of
matplotlib and Pillow draw the same picture with other bytes. The histories
include the rotating flow on the unit cube with 2^8 intervals on every side (16,974,593
vertices), which needs about 16 GB of memory; --max-cube-level 7 leaves it out, and
then kxz_histories.gif is different from the one on the web page. The histories are also
stored in text files, hist_PROBLEM_LEVEL.txt; --draw-only draws them again.

The problems and the solver are in run_conv_diff.py.

Created 20261130, 20261224 (ltz with the help of Claude (Anthropic))
"""

import argparse
import io
import pathlib
import time

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import scipy.sparse as sp
from PIL import Image

import hazmath_py
from run_conv_diff import PROBLEMS, gmres_history, multigrid, rotating, system

HERE = pathlib.Path(__file__).resolve().parent
WEB_PAGE = HERE.parent.parent / "docs" / "convection_diffusion"

BLUE, ORANGE, GREY, LIGHT, TEXT = "#257de0", "#f47230", "#c8c8c8", "#e3e3e3", "#191919"
# histories: one style for every grid, the finest first
COLOR = [BLUE, ORANGE, "#00b894", "#f2a600", "#ee7fac"]
DASH = ["-", (0, (6, 2)), (0, (1, 1.5)), (0, (6, 2, 1, 2)), (0, (3, 1.5))]
MARKER = ["o", "s", "^", "D", "v"]
HISTORIES = {"A": range(6, 11), "D": range(6, 11), "4.1": range(6, 11), "4.4": range(6, 11),
             "cube": range(4, 9)}


def save_gif(figures, file):
    """An animation; the figures are closed."""
    frames = []
    for fig in figures:
        png = io.BytesIO()
        fig.savefig(png)
        plt.close(fig)
        frames.append(Image.open(png).convert("P", palette=Image.Palette.ADAPTIVE))
    frame_time = 1500 if len(frames) < 20 else 300  # milliseconds
    frames[0].save(file, save_all=True, append_images=frames[1:], loop=0,
                   duration=[frame_time] * (len(frames) - 1) + [3500])


# ---- coarsening and ordering, on a 16 x 16 grid


def small_problem(beta):
    """The vertices, and the matrix with the identity for the boundary vertices."""
    x, cells, codes = hazmath_py.cube_mesh(2, 4)
    A = hazmath_py.eafe(x, cells, 1.0, beta)
    inside = sp.diags((codes == 0).astype(float))
    A = (inside @ A @ inside + sp.diags((codes != 0).astype(float))).tocsr()
    A.eliminate_zeros()
    A.sort_indices()
    return x, A


def edges(A):
    """The edges i < j of the graph of A."""
    G = sp.triu(abs(A) + abs(A.T), k=1).tocsr()
    G.eliminate_zeros()
    G.sort_indices()
    G = G.tocoo()
    return np.stack([G.row, G.col], axis=1)


def draw_graph(x, E, title, thick=None):
    fig, ax = plt.subplots(figsize=(4.8, 5.0), dpi=110)
    color, width = (BLUE, 1.2) if thick is None else (LIGHT, 1.0)
    for i, j in E:
        ax.plot(x[[i, j], 0], x[[i, j], 1], color=color, lw=width, zorder=1)
    if thick is not None:
        for i, j in E[thick]:
            ax.plot(x[[i, j], 0], x[[i, j], 1], color=BLUE, lw=3.0,
                    solid_capstyle="round", zorder=2)
    isolated = np.bincount(E.ravel(), minlength=len(x)) == 0
    ax.scatter(*x[isolated].T, s=5, c=GREY, zorder=3)
    ax.scatter(*x[~isolated].T, s=(16 if len(x) > 100 else 30), c=TEXT, zorder=4)
    ax.set_xlim(-0.03, 1.03)
    ax.set_ylim(-0.03, 1.03)
    frame(ax)
    ax.set_title(title, fontsize=11, color=TEXT)
    fig.tight_layout()
    return fig


def frame(ax):
    ax.set_aspect("equal")
    ax.set_xticks([])
    ax.set_yticks([])
    for s in ax.spines.values():
        s.set_color(GREY)


def coarsening_figures():
    """The graph and the matching on every level, down to one vertex."""
    x, A = small_problem(rotating)
    y = x  # centers of the aggregates of the vertices x
    fine = np.arange(len(x))  # vertex of this level for every x, -1 on the boundary
    k = 0
    while True:
        E = edges(A)
        aggregate = hazmath_py.kxz_aggregates(A)
        number = aggregate.max() + 1
        if number == 0:
            yield draw_graph(y, E, f"level {k}: graph of $A_{k}$ ({len(y)} vertex)")
            return
        inside = np.count_nonzero(aggregate >= 0)
        yield draw_graph(y, E, f"level {k}: graph of $A_{k}$ ({inside} vertices)")
        yield draw_graph(y, E, f"level {k}: matching ({number} aggregates)",
                         thick=aggregate[E[:, 0]] == aggregate[E[:, 1]])
        i = np.flatnonzero(aggregate >= 0)
        P = sp.csr_matrix((np.ones(len(i)), (i, aggregate[i])), shape=(len(y), number))
        A = (P.T @ A @ P).tocsr()
        A.sort_indices()
        fine = np.where(fine >= 0, aggregate[fine], -1)
        y = np.array([x[fine == c].mean(axis=0) for c in range(number)])
        k += 1


def draw_ordering(ax, beta, title):
    x, A = small_problem(beta)
    component = hazmath_py.kxz_components(A)
    sizes = np.bincount(component)
    ax.scatter(*x.T, s=6, c=GREY, zorder=1)
    ax.scatter(*x[sizes[component] > 1].T, s=20, c=ORANGE, zorder=2)
    # one-way arcs: row i depends on x_j more than row j on x_i, so j is before i
    nu = A.maximum(-A) - A  # 2 max(-a_ij, 0)
    for i, j in np.argwhere(nu.toarray() > nu.T.toarray() * (1 + 1e-10)):
        ax.annotate("", xy=x[i], xytext=x[j], zorder=3,
                    arrowprops={"arrowstyle": "-|>", "color": BLUE, "lw": 0.8,
                                "mutation_scale": 7})
    frame(ax)
    ax.set_title(f"{title}: {len(sizes)} components, largest {sizes.max()}",
                 fontsize=10.5, color=TEXT)


def ordering_figure():
    fig, axes = plt.subplots(1, 2, figsize=(9.6, 5.0), dpi=110)
    constant = [-1e3 * np.cos(np.pi / 6), -1e3 * np.sin(np.pi / 6)]
    draw_ordering(axes[0], constant, "constant flow")
    draw_ordering(axes[1], rotating, "rotating flow")
    fig.tight_layout()
    return fig


# ---- convergence histories


def compute_histories(out, max_cube_level):
    for name, levels in HISTORIES.items():
        _, dim, alpha, beta, f = PROBLEMS[name]
        for level in levels:
            file = out / f"hist_{name}_{level}.txt"
            file.unlink(missing_ok=True)  # not to draw an old one
            if name == "cube" and level > max_cube_level:
                continue
            start = time.time()
            A, b = system(dim, level, alpha, beta, f)
            history = gmres_history(A, b, multigrid(A))
            file.write_text("".join(f"{k} {r:.6e}\n" for k, r in enumerate(history)))
            print(f"problem {name}, level {level}: {len(history) - 1} iterations, "
                  f"{time.time() - start:.0f} s", flush=True)


def history_figures(out):
    """One figure for every iteration."""
    data = {}
    for name, levels in HISTORIES.items():
        files = {level: out / f"hist_{name}_{level}.txt" for level in levels}
        data[name] = [(level, np.loadtxt(file, ndmin=2)) for level, file in files.items()
                      if file.exists()]
        if not data[name]:
            raise SystemExit(f"There are no histories for problem {name} in {out}")
    last = {name: int(max(h[-1, 0] for _, h in H)) for name, H in data.items()}
    for k in range(max(last.values()) + 1):
        fig, axes = plt.subplots(3, 2, figsize=(9.6, 10.2), dpi=100)
        for ax, (name, H) in zip(axes.flat, data.items()):
            title, dim = PROBLEMS[name][:2]
            for i, (level, h) in enumerate(H):
                s = len(H) - 1 - i
                label = f"level {level}" if dim == 3 else f"J = {level}"
                h = h[h[:, 0] <= k]
                ax.semilogy(h[:, 0], h[:, 1], color=COLOR[s], ls=DASH[s], marker=MARKER[s],
                            lw=2, ms=5, mec="white", mew=0.8,
                            label=f"{label} (N = {(2**level + 1) ** dim:,})")
            ax.set_xlim(-0.5, last[name] + 0.5)
            ax.set_ylim(1e-9, 2)
            ax.axhline(1e-8, color=GREY, lw=1, ls="--")
            ax.set_xlabel("GMRES iteration", fontsize=9, color="#666666")
            ax.set_ylabel(r"$\|r_k\|/\|b\|$", fontsize=9, color="#666666")
            ax.tick_params(labelsize=8, colors="#666666")
            ax.grid(True, which="major", color="#eeeeee", lw=0.8)
            for spine in ax.spines.values():
                spine.set_color(GREY)
            ax.set_title("rotating flow, unit cube" if name == "cube" else title,
                         fontsize=11, color=TEXT)
            ax.legend(fontsize=7.5, frameon=False, loc="upper right")
        key = axes.flat[5]
        key.axis("off")
        key.text(0.02, 0.62, "GMRES preconditioned with one\n"
                 "KXZ W-cycle, from u = 0 to $10^{-8}$.\n"
                 "One line per grid (color, dash and\nmarker as in the legends);\n"
                 "$h = 2^{-J}$ in 2D.", fontsize=10, color=TEXT, va="center",
                 transform=key.transAxes)
        key.text(0.02, 0.22, f"iteration {k}", fontsize=10, color="#666666",
                 transform=key.transAxes)
        fig.tight_layout()
        yield fig


def main():
    names = ["coarsening", "ordering", "histories"]
    parser = argparse.ArgumentParser(description="The pictures of the web page")
    parser.add_argument("--out", type=pathlib.Path, default=pathlib.Path("figures"),
                        help="folder for the pictures; default: figures")
    parser.add_argument("--only", nargs="+", choices=names, default=names)
    parser.add_argument("--max-cube-level", type=int, choices=range(4, 9), default=8,
                        help="finest level for the unit cube; 8 needs about 16 GB")
    parser.add_argument("--draw-only", action="store_true",
                        help="draw the histories that are stored in the folder")
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)

    files = []
    if "coarsening" in args.only:
        files.append(args.out / "kxz_coarsening.gif")
        save_gif(coarsening_figures(), files[-1])
    if "ordering" in args.only:
        files.append(args.out / "kxz_ordering.png")
        fig = ordering_figure()
        fig.savefig(files[-1])
        plt.close(fig)
    if "histories" in args.only:
        if not args.draw_only:
            compute_histories(args.out, args.max_cube_level)
        files.append(args.out / "kxz_histories.gif")
        save_gif(history_figures(args.out), files[-1])
    for file in files:
        public = WEB_PAGE / file.name
        same = public.exists() and public.read_bytes() == file.read_bytes()
        print(f"{file}: {'the same as' if same else 'DIFFERENT from'} the one on the web page")


if __name__ == "__main__":
    main()
