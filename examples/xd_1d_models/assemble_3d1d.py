r"""
\file examples/xd_1d_models/assemble_3d1d.py

Assembles the model of blood flow in doc/coupled_3d_1d.tex: Poiseuille flow in the
vessels, Darcy flow in the tissue, and flow through the walls of the vessels. With
P1 elements for the pressure u in the tissue and p in the vessels,

    (kappa grad u, grad v) + (pi r^4/(8 mu) p', q')
                     + (2 pi r Lp (Pi u - p), Pi v - q) = 0

where Pi u is the average of u over the circle of radius r around the vessel. At
the ends of the network p is the published pressure. There is no flow through the
boundary of the box, or, with dirichlet=True, u is given there: at every vertex on the
boundary it is the pressure at the closest end of the network. In the matrix all
lengths are divided by l = 1 mm, the pressures are (p - pmin)/(pmax - pmin), and the equations are divided
by kappa l.

The constants, in SI units:
    KAPPA  hydraulic conductivity of brain tissue, 2e-8 cm^2/(mmHg s): computed by
           Holter et al., PNAS 114 (2017), 9894, as given by Ray, Iliff, Heys,
           Fluids Barriers CNS 16 (2019), 6
    LP     hydraulic conductivity of the wall, 2e-9 cm/(cmH2O s): measured in
           brain vessels of the frog by Fraser, Dallas, Davies, J. Physiol. 423
           (1990), 343
The viscosity mu is constant on every vessel, see get_brain_network.py. The
resistance of a vessel is computed with its published length, because on a coarse
mesh of the network a curved vessel is shorter.

    python3 assemble_3d1d.py [-i output/brain] [-n input/1d_nets_3d_brain] [--gamma c] [-o DIR]

writes the blocks A, Bt, B, C and b0, b1 for LP*c in DIR, for run_solver.py -i DIR.

Created 20261222 (ltz with the help of Claude (Anthropic))
"""
import argparse
import pathlib

import numpy as np
import scipy.sparse as sp
from scipy.spatial import cKDTree


KAPPA = 2e-8*1e-4/133.322  # m^2/(Pa s)
LP = 2e-9*1e-2/98.0665     # m/(Pa s)


def read_vtu(name, arrays):
    """The arrays of a .vtu file made by HAZmath (text format), by their names."""
    text, out = pathlib.Path(name).read_bytes(), []
    for a in arrays:
        i = text.index(b"<Points>" if a == "Points" else f'Name="{a}"'.encode())
        i = text.index(b"<DataArray", i) if a == "Points" else i
        i = text.index(b">", i) + 1
        kind = np.int64 if a == "connectivity" else float
        out.append(np.fromstring(text[i:text.index(b"<", i)], dtype=kind, sep=" "))
    return out


def read_meshes(d):
    """Points, cells of the 3D mesh, points, cells, radii of the network (all divided
    by l = 1 mm), and l in meters."""
    d = pathlib.Path(d)
    x, tets = read_vtu(d/"3d_grid3.vtu", ("Points", "connectivity"))
    y, segs, r = read_vtu(d/"1d_grid3.vtu", ("Points", "connectivity", "thickness"))
    x, tets, y, segs = x.reshape(-1, 3), tets.reshape(-1, 4), y.reshape(-1, 3), segs.reshape(-1, 2)
    return scaled(x, tets, y, segs, r)


def scaled(x, tets, y, segs, r):
    """See read_meshes; the lengths of the input are in micrometers."""
    lo, size = x.min(0), 1000.
    return (x - lo)/size, tets, (y - lo)/size, segs, r/size, 1e-6*size


def gradients(x, tets):
    """Gradients of the barycentric coordinates 1, 2, 3, and the volumes."""
    e = x[tets[:, 1:]] - x[tets[:, :1]]           # rows: edges from vertex 0
    return np.linalg.inv(e).transpose(0, 2, 1), np.abs(np.linalg.det(e))/6


def locate(z, x, tets, grad, eps=1e-10):
    """A tetrahedron containing each point z, and the barycentric coordinates.

    Candidates are the tetrahedra with the nearest barycenters."""
    tree = cKDTree(x[tets].mean(1))
    cell, bary = np.full(len(z), -1), np.empty((len(z), 4))
    todo = np.arange(len(z))
    for k in (8, 32, 128, 512):
        k = min(k, len(tets))
        left = []
        for part in np.array_split(todo, len(todo)*k//4000000 + 1):
            c = tree.query(z[part], k=k, workers=-1)[1].reshape(len(part), k)
            b = np.einsum("nkij,nkj->nki", grad[c], z[part][:, None] - x[tets[c, 0]])
            b = np.concatenate((1 - b.sum(2, keepdims=True), b), axis=2)
            best = b.min(2).argmax(1)
            n = np.arange(len(part))
            ok = b[n, best].min(1) > -eps
            cell[part[ok]], bary[part[ok]] = c[n, best][ok], b[n, best][ok]
            left.append(part[~ok])
        todo = np.concatenate(left)
        if not len(todo):
            return cell, bary
    raise ValueError(f"{len(todo)} points are in no tetrahedron")


class Problem:
    """The parts of the matrix which do not depend on gamma."""

    def __init__(self, mesh, net, ncircle=8, dirichlet=False):
        """mesh: the directory with the mesh, or what read_meshes returns; net: the directory
        with flow.npz, or a dictionary with its arrays."""
        x, tets, y, segs, r, size = mesh if isinstance(mesh, tuple) else read_meshes(mesh)
        nx, ny, ns = len(x), len(y), len(segs)
        grad, vol = gradients(x, tets)
        self.x, self.y, self.segs, self.r, self.size = x, y, segs, r, size
        self.gamma = LP*size/KAPPA    # the measured value

        # the segments of the mesh are in the order of the vessels
        self.data = flow = net if isinstance(net, dict) else np.load(pathlib.Path(net)/"flow.npz")
        self.vessel = np.repeat(np.arange(len(flow["points"])), flow["points"] - 1)
        if len(self.vessel) != ns:
            raise ValueError("the mesh is not for this network")

        # tissue: stiffness matrix
        g = np.concatenate((-grad.sum(1, keepdims=True), grad), axis=1)
        loc = np.einsum("nik,njk,n->nij", g, g, vol)
        i, j = np.repeat(tets, 4, axis=1).ravel(), np.tile(tets, 4).ravel()
        self.K = sp.coo_matrix((loc.ravel(), (i, j)), (nx, nx)).tocsr()

        # vessels: stiffness matrix with the conductance pi r^4/(8 mu); the lengths of the
        # segments are scaled so that their sum on every vessel is the published length
        t = y[segs[:, 1]] - y[segs[:, 0]]
        h = np.linalg.norm(t, axis=1)
        if h.min() <= 0:
            raise ValueError("a segment of the network has length zero")
        t /= h[:, None]
        mu = flow["viscosity"][self.vessel]
        if "length" not in flow:
            raise ValueError("no lengths of the vessels: run get_brain_network.py again")
        scale = flow["length"]/(size*np.bincount(self.vessel, h))
        self.conductance = np.pi*r**4/(8*mu*h*scale[self.vessel])*size**3   # m^3/(Pa s)
        i, j = np.repeat(segs, 2, axis=1).ravel(), np.tile(segs, 2).ravel()
        self.L = sp.coo_matrix((np.outer(self.conductance/(KAPPA*size), [1, -1, -1, 1]).ravel(),
                                (i, j)), (ny, ny)).tocsr()

        # averages over the circles
        a = np.eye(3)[np.abs(t).argmin(1)]
        n1 = np.cross(t, a)
        n1 /= np.linalg.norm(n1, axis=1)[:, None]
        n2 = np.cross(t, n1)
        th = 2*np.pi*np.arange(ncircle)/ncircle
        circle = r[:, None, None]*(np.cos(th)[None, :, None]*n1[:, None]
                                   + np.sin(th)[None, :, None]*n2[:, None])

        def averages(centers):
            """Rows: the average over the circle of every segment, moved to centers."""
            cell, bary = locate((centers[:, None] + circle).reshape(-1, 3), x, tets, grad)
            return sp.coo_matrix((bary.ravel()/ncircle,
                                  (np.repeat(np.arange(ns), 4*ncircle), tets[cell].ravel())), (ns, nx)).tocsr()

        # the average at a vertex of the network: the mean over its segments, with
        # weights 2 pi r h; W is the mass matrix with the weight 2 pi r
        w = 2*np.pi*r*h
        ends = [sp.coo_matrix((w, (segs[:, k], np.arange(ns))), (ny, ns)).tocsr() for k in (0, 1)]
        T = ends[0] @ averages(y[segs[:, 0]]) + ends[1] @ averages(y[segs[:, 1]])
        self.T = (sp.diags(1/np.bincount(segs.ravel(), np.repeat(w, 2), ny)) @ T).tocsr()
        self.W = sp.coo_matrix((np.outer(w/6, [2, 1, 1, 2]).ravel(), (i, j)), (ny, ny)).tocsr()

        # given pressures at the ends of the network; the vertices of the network come first
        end = np.flatnonzero(flow["ends"])
        self.pmin, self.pmax = flow["pressure"][end].min(), flow["pressure"][end].max()
        self.end, self.pend = end, (flow["pressure"][end] - self.pmin)/(self.pmax - self.pmin)
        self.free = np.setdiff1d(np.arange(ny), end)

        # the unknowns of u: all vertices, or the ones which are not on the boundary of the box
        inside = np.ones(nx, dtype=bool)
        if dirichlet:
            tol = 1e-10*(x.max(0) - x.min(0))
            inside = np.all((x > x.min(0) + tol) & (x < x.max(0) - tol), axis=1)
        self.ufree = np.flatnonzero(inside)
        self.n0, self.n1 = len(self.ufree), len(self.free)
        # the given values of u: the pressure at the closest end of the network
        self.ugiven = np.zeros(nx)
        if dirichlet:
            closest = cKDTree(y[end]).query(x[~inside])[1]
            self.ugiven[~inside] = self.pend[closest]

    def exchange(self, gamma):
        """The mass matrix W with the weight 2 pi r, times gamma."""
        return gamma*self.W

    def system(self, gamma):
        """The blocks A, Bt, B, C and the right sides b0, b1 for the free unknowns."""
        W = self.exchange(gamma)
        Bt, C = -(self.T.T @ W).tocsc(), (self.L + W).tocsc()
        A = (self.K + self.T.T @ W @ self.T).tocsr()
        b0 = -Bt[:, self.end] @ self.pend - A @ self.ugiven
        b1 = -C[:, self.end][self.free] @ self.pend - (Bt.T @ self.ugiven)[self.free]
        A, Bt, b0 = A[self.ufree][:, self.ufree], Bt[:, self.free].tocsr()[self.ufree], b0[self.ufree]
        return A, Bt, Bt.T.tocsr(), C[:, self.free].tocsr()[self.free], b0, b1

    def matrix(self, gamma):
        A, Bt, B, C, b0, b1 = self.system(gamma)
        M = sp.bmat([[A, Bt], [B, C]], format="csr")
        M.sort_indices()
        return M, np.concatenate((b0, b1))

    def split(self, z):
        """u at the vertices of the 3D mesh and p at the vertices of the 1D mesh."""
        p = np.empty(len(self.y))
        p[self.free], p[self.end] = z[self.n0:], self.pend
        u = self.ugiven.copy()
        u[self.ufree] = z[:self.n0]
        return u, p

    def check(self, z, gamma):
        """Flow rates (m^3/s) and pressures of the solution, compared with the published ones."""
        u, p = self.split(z)
        dp = self.pmax - self.pmin
        flow = self.conductance*(p[self.segs[:, 0]] - p[self.segs[:, 1]])*dp
        first = np.unique(self.vessel, return_index=True)[1]
        given = self.data["flow"]
        out = (self.exchange(gamma) @ (p - self.T @ u))*KAPPA*self.size*dp    # through the walls
        net = np.bincount(self.segs[:, 0], flow, len(p)) - np.bincount(self.segs[:, 1], flow, len(p))
        net = (net + out)[self.end]    # what enters the network at its ends
        return dict(inflow=net[net > 0].sum(), outflow=-net[net < 0].sum(),
                    filtration=out[out > 0].sum(), absorption=-out[out < 0].sum(),
                    pressure_error=np.abs(p[:len(self.data["pressure"])]*dp + self.pmin
                                          - self.data["pressure"]).max(),
                    flow_error=np.linalg.norm(flow[first] - given)/np.linalg.norm(given))

    def coupled_dofs(self):
        """The unknowns of u which are coupled to the network."""
        coupled = np.zeros(len(self.x), dtype=bool)
        coupled[self.T.indices[self.T.data != 0]] = True
        return np.flatnonzero(coupled[self.ufree])

    def block_centers(self):
        """Fewer unknowns of p: a maximal set with distances at least 3 in the network.

        The Schwarz blocks at distance 2 around them contain all unknowns of p."""
        G = self.L[self.free][:, self.free]
        G.data[:] = 1
        G = (G @ G).tocsr()
        state = np.zeros(self.n1, dtype=np.int8)
        for i in range(self.n1):
            if state[i] == 0:
                state[G.indices[G.indptr[i]:G.indptr[i + 1]]] = 2
                state[i] = 1
        return self.n0 + np.flatnonzero(state == 1)


def write_blocks(problem, gamma, out):
    out = pathlib.Path(out)
    out.mkdir(parents=True, exist_ok=True)
    (out/".gitignore").write_text("*\n")  # large generated files
    *blocks, b0, b1 = problem.system(gamma)
    for name, M in zip(("A", "Bt", "B", "C"), blocks):
        M = M.tocoo()
        np.save(out/f"{name}.npy", np.column_stack((M.row, M.col, M.data)).astype("<f8"))
    np.save(out/"b0.npy", b0)
    np.save(out/"b1.npy", b1)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("-i", "--mesh_dir", default="output/brain")
    parser.add_argument("-n", "--net_dir", default="input/1d_nets_3d_brain")
    parser.add_argument("-o", "--output_dir", default="input/1d_matrices_3d_brain")
    parser.add_argument("--gamma", type=float, help="default: the measured value, LP l/KAPPA")
    op = parser.parse_args()
    pb = Problem(op.mesh_dir, op.net_dir)
    write_blocks(pb, pb.gamma if op.gamma is None else op.gamma, op.output_dir)
    print(f"{op.output_dir}: {pb.n0} unknowns of u, {pb.n1} unknowns of p")
