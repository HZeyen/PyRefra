# -*- coding: utf-8 -*-
"""
Smooth ray paths for the display of the tomography results.

pyGIMLi traces rays with the shortest-path (Dijkstra) method on the nodes of
the inversion mesh. In a model made of cells with constant velocity, the rays
are straight inside every cell and bend at the cell edges: with the rather
large cells of the inversion they look jagged. Adding more secondary nodes on
the cell edges does not change this.

Here the rays are traced again, for display only, in a smooth version of the
final model: the mesh is refined (every triangle cut into four, repeatedly)
and the slowness is interpolated linearly between the centres of the
inversion cells. The rays then bend continuously, as in a velocity field
with gradients. The travel times, the coverage and the Jacobian of the
inversion are not changed.

Contains the following functions:
    smooth_ray_paths
    smooth_path
"""

import numpy as np

# Cells of the fine mesh are refined until their mean area is below this
# value [m2] (at most MAX_REFINE times)
FINE_CELL_AREA = 1.
MAX_REFINE = 3
# Number of points of the running mean that removes the small zigzag of the
# shortest path on the fine mesh
SMOOTH_POINTS = 5


def smooth_path(path, n=SMOOTH_POINTS):
    """
    Running mean over n points along a ray path; the end points (shot and
    receiver) are kept.
    """
    path = np.asarray(path, dtype=float)
    if len(path) <= 2 or n < 2:
        return path
    k = min(n, len(path)-1)
    if k % 2 == 0:
        k -= 1
    if k < 3:
        return path
    h = k//2
# Point reflection at both ends: a straight path stays straight, and the
# points near the shot and the receiver are not pulled towards them
    head = 2.*path[0]-path[h:0:-1]
    tail = 2.*path[-1]-path[-2:-h-2:-1]
    padded = np.concatenate([head, path, tail])
    kernel = np.ones(k)/k
    out = np.column_stack([np.convolve(padded[:, j], kernel, mode="valid")
                           for j in range(path.shape[1])])
    out[0] = path[0]
    out[-1] = path[-1]
    return out


def smooth_ray_paths(mesh, velocity, data, cell_area=FINE_CELL_AREA,
                     sec_nodes=3):
    """
    Ray paths in the linearly interpolated (smooth) velocity model.

    Parameters
    ----------
    mesh : pygimli Mesh
        Parameter mesh of the inversion (mgr.paraDomain)
    velocity : array
        Velocity of every cell of mesh [m/s]
    data : pygimli DataContainer
        Travel time data (shots, receivers) of the inversion
    cell_area : float
        Target mean cell area of the fine mesh [m2]
    sec_nodes : int
        Secondary nodes per cell edge of the fine mesh

    Returns
    -------
    list of (n, 2) numpy arrays: x and z of every ray, in the order of data
    """
    import pygimli as pg
    from pygimli.physics.traveltime import TravelTimeManager
    from scipy.interpolate import LinearNDInterpolator, NearestNDInterpolator

    fine = pg.Mesh(mesh)
    for _ in range(MAX_REFINE):
        areas = np.asarray([c.size() for c in fine.cells()])
        if len(areas) == 0 or areas.mean() <= cell_area:
            break
        fine = fine.createH2()
    centres = np.asarray(mesh.cellCenters())[:, :2]
    slowness = 1./np.asarray(velocity, dtype=float)
    fine_centres = np.asarray(fine.cellCenters())[:, :2]
    s_fine = LinearNDInterpolator(centres, slowness)(fine_centres)
    outside = ~np.isfinite(s_fine)
    if outside.any():
        s_fine[outside] = NearestNDInterpolator(centres, slowness)(
            fine_centres[outside])
    mgr = TravelTimeManager(verbose=False)
    mgr.fop.setData(data)
    mgr.applyMesh(fine, secNodes=sec_nodes, ignoreRegionManager=True)
    paths = mgr.getRayPaths(model=1./s_fine)
    return [smooth_path(p) for p in paths]
