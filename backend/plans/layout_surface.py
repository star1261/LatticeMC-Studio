"""Bounded display mesh in CT-relative mm. Never part of the ROI or transport geometry."""
from __future__ import annotations

import numpy as np


def crossings(mask):
    """Number of foreground/background faces including all six outside faces."""
    total = 0
    for axis in range(3):
        m = np.moveaxis(mask, axis, 0)
        total += np.count_nonzero(m[1:] != m[:-1]) + np.count_nonzero(m[0]) + np.count_nonzero(m[-1])
    return int(total)


def preview(mask, centers, pitch, *, budget):
    """Coarsen display samples only. Preserve both ends on nonuniform axes."""
    m = np.asarray(mask, dtype=bool)
    axes = [np.asarray(c, dtype="f8") for c in centers]
    faces = crossings(m)
    while faces > budget:
        shrink = max(.32, min(.86, (.85*budget/faces)**.5))
        indices = [np.rint(np.linspace(0, n-1, min(n, max(2, int(n*shrink))))).astype(np.intp)
                   for n in m.shape]
        if all(len(a) == n for a, n in zip(indices, m.shape)):
            return None
        axes = [c[a] for c, a in zip(axes, indices)]
        m = m[np.ix_(*indices)]
        faces = crossings(m)
    if not faces:
        return None
    return surface(m, axes, pitch)


def surface(mask, centers, pitch):
    """Surface nets with one shared vertex per boundary cube.

    Every edge across which the binary state changes generates one oriented
    quad. The mean of edge crossings is formed in physical coordinates.
    No assumption of isotropy or evenly spaced display samples.
    """
    grid = np.pad(mask, 1, constant_values=False)
    shape = np.array(grid.shape)-1
    offsets = np.array([shape[1]*shape[2], shape[2], 1])
    axes = [np.r_[c[0]-step, c, c[-1]+step] for c, step in zip(centers, pitch)]
    faces, samples = [], []
    for a in range(3):
        start, end = [slice(None)]*3, [slice(None)]*3
        start[a], end[a] = slice(None, -1), slice(1, None)
        left, right = grid[tuple(start)], grid[tuple(end)]
        p = np.nonzero(left != right)
        if not len(p[0]):
            continue
        flat = sum(x*s for x, s in zip(p, offsets))
        b, c = offsets[(a+1) % 3], offsets[(a+2) % 3]
        face = np.column_stack([flat, flat-b, flat-b-c, flat-c])
        reverse = ~left[p]
        face[reverse] = face[reverse][:, [0, 3, 2, 1]]
        faces.append(face)
        edge = np.column_stack([axis[x] for axis, x in zip(axes, p)])
        edge[:, a] = (edge[:, a]+axes[a][p[a]+1])*.5
        samples.append(edge)

    ids, inverse = np.unique(np.vstack(faces).ravel(), return_inverse=True)
    quad = inverse.reshape(-1, 4)
    edge = np.vstack(samples)
    weight = np.bincount(inverse)
    nodes = np.column_stack([np.bincount(inverse, np.repeat(x, 4))/weight for x in edge.T])
    # Averaging crossings shrinks all sides of a one-sample sheet. Keep
    # its outer caps on the corresponding CT boundaries in every direction.
    if min(mask.shape) == 1:
        for a, axis in enumerate(centers):
            side = (ids//offsets[a]) % shape[a]
            nodes[side == 0, a] = axis[0]-.5*pitch[a]
            nodes[side == len(axis), a] = axis[-1]+.5*pitch[a]
    diagonals = nodes[quad[:, 2]]-nodes[quad[:, 0]]
    cross = np.cross(diagonals, nodes[quad[:, 3]]-nodes[quad[:, 1]])
    normal = np.column_stack([np.bincount(inverse, np.repeat(x, 4)) for x in cross.T])
    normal /= np.maximum(1.e-14, np.linalg.norm(normal, axis=1))[:, None]
    return nodes, normal, quad
