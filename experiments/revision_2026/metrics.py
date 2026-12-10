# Modification history:
# 2026-11-23 Qingmeng Wen <wen1@cardiff.ac.uk>: Optionally return fitted ellipse orientation for faithful vector illustrations without changing default score outputs.
# 2026-11-21 Qingmeng Wen <wen1@cardiff.ac.uk>: Add reviewer-driven controlled validation, reproducible figures, and performance evaluation.
"""Explicit legacy ports and proposed revisions; distances use one shared coordinate frame."""
import numpy as np
from scipy.spatial import Delaunay, ConvexHull, cKDTree
from scipy.spatial.distance import pdist, squareform
from scipy.sparse.csgraph import minimum_spanning_tree, connected_components
from scipy.sparse import coo_matrix
from scipy.linalg import eig
import gudhi
import gudhi.hera


def h0_diagram(points):
    """Finite H0 bars = Euclidean MST edge lengths, plus no essential bar."""
    points = np.unique(np.asarray(points, float), axis=0)
    if len(points) < 2:
        return np.empty((0, 2))
    # scipy's dense MST rounds distances <1e-8 to zero; use sparse input to avoid it.
    matrix = squareform(pdist(points))
    tree = minimum_spanning_tree(coo_matrix(matrix))
    deaths = np.sort(tree.data)
    return np.c_[np.zeros(len(deaths)), deaths]


def diagram_distances(a, b, threshold=0.):
    a = np.asarray(a, float).reshape(-1, 2)
    b = np.asarray(b, float).reshape(-1, 2)
    a = a[np.isfinite(a).all(axis=1) & ((a[:, 1]-a[:, 0]) >= threshold)]
    b = b[np.isfinite(b).all(axis=1) & ((b[:, 1]-b[:, 0]) >= threshold)]
    if len(a)+len(b) == 0:
        return 0., 0.
    db = gudhi.bottleneck_distance(a, b, e=0.)
    w1 = gudhi.hera.wasserstein_distance(a, b, order=1., internal_p=np.inf, delta=1e-6)
    # Explicit symmetric cardinality convention. Report raw W1 separately when needed.
    return float(db), float(w1/max(len(a), len(b), 1))


def original_filter_threshold(surface):
    return float(np.quantile(cKDTree(surface).query(surface, k=2)[0][:, 1], .99))


def legacy_enclosure(surface, queries):
    """Port of planar Delaunay + boundary completion + 3D chord-triangle areas.

    The MATLAB freeBoundary ordering is replaced by an ordered planar convex hull.
    This is a documented geometric port, not a claim of bitwise MATLAB equivalence.
    """
    out = np.full(len(queries), np.nan)
    for i, q in enumerate(queries):
        v = q - surface
        norms = np.linalg.norm(v, axis=1)
        valid = norms > 1e-12
        v, norms = v[valid]/norms[valid, None], norms[valid]
        x, y, z = v.T
        radial = np.hypot(x, y)
        alpha = np.arctan2(z, radial)
        plane = np.c_[np.arctan2(y, x)*radial, alpha]
        try:
            tris = Delaunay(plane).simplices
            hull = ConvexHull(plane).vertices
        except Exception:
            continue
        # Reproduce the original latitude-driven boundary completion, using a cycle.
        hull = np.roll(hull, -int(np.argmin(alpha[hull])))
        left, right, a, b = len(hull)-1, 2 % len(hull), 0, 1
        closing = []
        for _ in range(len(hull)-2):
            if alpha[hull[left]] > alpha[hull[right]]:
                c = right
                right = (right+1) % len(hull)
            else:
                c = left
                left = (left-1) % len(hull)
            closing.append([hull[a], hull[b], hull[c]])
            a, b = b, c
        if closing:
            tris = np.vstack([tris, closing])
        v1, v2, v3 = v[tris[:, 0]], v[tris[:, 1]], v[tris[:, 2]]
        cross = np.cross(v2-v1, v3-v1)
        areas = np.linalg.norm(cross, axis=1)/2
        signed_distance = np.divide(.5*np.einsum('ij,ij->i', v1, cross), areas,
                                    out=np.zeros_like(areas), where=areas>1e-14)
        avg_distance = norms[tris].mean(axis=1)
        areas[(signed_distance < .8) & (avg_distance**2*areas < 1e-4)] = 0
        out[i] = areas.sum()/(4*np.pi)
    return out


def fit_ellipse(points,return_rotation=False):
    """Halir-Flusser fit with conditioning checks, normalized at sample centroid."""
    points = np.asarray(points, float)
    if len(points) < 6:
        return None
    center = points.mean(axis=0)
    scale = np.linalg.norm(points-center, axis=1).mean()
    if scale < 1e-10:
        return None
    xy = (points-center)/scale
    x, y = xy.T
    d1 = np.c_[x*x, x*y, y*y]
    d2 = np.c_[x, y, np.ones(len(x))]
    s1, s2, s3 = d1.T@d1, d1.T@d2, d2.T@d2
    if np.linalg.cond(s3) > 1e10:
        return None
    transform = -np.linalg.solve(s3, s2.T)
    m = s1+s2@transform
    m = np.vstack([m[2]/2, -m[1], m[0]/2])
    _, vec = eig(m)
    good = np.flatnonzero((np.abs(vec.imag).max(axis=0) < 1e-8)
                         & (4*vec[0].real*vec[2].real-vec[1].real**2 > 0))
    if not len(good):
        return None
    abc = vec[:, good[0]].real
    coef = np.r_[abc, transform@abc]
    a, b, c, d, e, f = coef
    quad = np.array([[a, b/2], [b/2, c]])
    if np.linalg.cond(quad) > 1e8:
        return None
    fitted = -.5*np.linalg.solve(quad, [d, e])
    level = -(f + np.dot([d, e], fitted) + fitted@quad@fitted)
    if return_rotation:
        eigenvalues,rotation=np.linalg.eigh(quad)
    else:
        eigenvalues=np.linalg.eigvalsh(quad)
    axes2 = level/eigenvalues
    if np.any(axes2 <= 0) or not np.isfinite(axes2).all():
        return None
    result=(fitted*scale+center, np.sqrt(axes2)*scale)
    return (*result,rotation) if return_rotation else result


def cross_section_centeredness(surface, queries, tangents, slab_width,
                               minimum_samples=8, max_gap_degrees=150.):
    """Eq.(10) with explicit support/fit validity, without boundedness gating.

    Reports geometric centredness conditional on support. This is the proposed
    checked curve variant, not correspondence-dependent point-set Eq.(9).
    """
    values = np.full(len(queries), np.nan)
    reasons = []
    for i, (q, t) in enumerate(zip(queries, tangents)):
        if not np.isfinite(t).all() or np.linalg.norm(t) < 1e-10:
            reasons.append('invalid_tangent'); continue
        t = t/np.linalg.norm(t)
        axis = np.eye(3)[np.argmin(np.abs(t))]
        u = np.cross(t, axis); u /= np.linalg.norm(u)
        w = np.cross(t, u)
        chosen = surface[np.abs((surface-q)@t) < slab_width/2]
        if len(chosen) < minimum_samples:
            reasons.append('insufficient_samples'); continue
        projected = np.c_[chosen@u, chosen@w]
        anchor = np.array([q@u, q@w])
        # Same local-distance-chain rule as edge_point_centeredness.m.
        order = np.argsort(np.linalg.norm(projected-anchor, axis=1))
        distances = np.linalg.norm(projected[order]-anchor, axis=1)
        breaks = np.flatnonzero(distances[1:] >= 1.5*distances[:-1])
        if len(breaks):
            projected = projected[order[:breaks[0]+1]]
        if len(projected) < minimum_samples:
            reasons.append('insufficient_local_samples'); continue
        fit = fit_ellipse(projected)
        if fit is None:
            reasons.append('degenerate_fit'); continue
        center, axes = fit
        angles = np.sort(np.arctan2((projected-center)[:, 1], (projected-center)[:, 0]))
        gap = np.diff(np.r_[angles, angles[0]+2*np.pi]).max()
        if gap > np.deg2rad(max_gap_degrees):
            reasons.append('incomplete_angular_support'); continue
        values[i] = max(0., 1.-np.linalg.norm(anchor-center)/axes.mean())
        reasons.append('valid')
    return values, reasons


def graph_chains(vertices, edges):
    """Maximal degree-two chains, including closed cycles and disconnected graphs."""
    neighbors = [[] for _ in vertices]
    for a, b in np.asarray(edges, int).reshape(-1, 2):
        if a != b:
            neighbors[a].append(b); neighbors[b].append(a)
    seen, chains = set(), []
    starts = [i for i, n in enumerate(neighbors) if len(n) != 2]
    for start in starts + list(range(len(vertices))):
        for nxt in neighbors[start]:
            key = tuple(sorted((start, nxt)))
            if key in seen: continue
            chain = [start, nxt]; seen.add(key)
            while len(neighbors[chain[-1]]) == 2:
                choices = [n for n in neighbors[chain[-1]] if n != chain[-2]]
                target = choices[0]
                key = tuple(sorted((chain[-1], target)))
                if key in seen: break
                seen.add(key); chain.append(target)
                if target == start: break
            chains.append(np.asarray(vertices)[chain])
    return chains


def resample_chain(chain, step):
    length = np.r_[0., np.cumsum(np.linalg.norm(np.diff(chain, axis=0), axis=1))]
    keep = np.r_[True, np.diff(length)>1e-12]
    chain, length = chain[keep], length[keep]
    if len(chain) < 2: return chain
    locations = np.linspace(0, length[-1], max(2, int(np.ceil(length[-1]/step))+1))
    return np.column_stack([np.interp(locations, length, chain[:, j]) for j in range(3)])


def sample_graph(vertices, edges, count=48):
    edges = np.asarray(edges, int).reshape(-1, 2)
    if not len(edges): return np.empty((0, 3)), np.empty((0, 3))
    vectors = vertices[edges[:, 1]]-vertices[edges[:, 0]]
    lengths = np.linalg.norm(vectors, axis=1)
    keep = lengths > 1e-10
    edges, vectors, lengths = edges[keep], vectors[keep], lengths[keep]
    if not len(edges): return np.empty((0, 3)), np.empty((0, 3))
    cumulative = np.r_[0., np.cumsum(lengths)]
    locations = (np.arange(count)+.5)/count*cumulative[-1]
    index = np.minimum(np.searchsorted(cumulative, locations, side='right')-1, len(edges)-1)
    u = (locations-cumulative[index])/lengths[index]
    return vertices[edges[index, 0]]+u[:, None]*vectors[index], vectors[index]/lengths[index, None]


def smoothness(vertices, edges, step=.15):
    """Legacy Eq.(14)/(16) and revised directed turns at fixed arclength scale."""
    edges = np.asarray(edges, int).reshape(-1, 2)
    neighbors = [[] for _ in vertices]
    weights = np.zeros(len(vertices))
    for a, b in edges:
        length = np.linalg.norm(vertices[a]-vertices[b])
        weights[a] += length/2; weights[b] += length/2
        neighbors[a].append(b); neighbors[b].append(a)
    local = []
    for i, ns in enumerate(neighbors):
        if len(ns) != 2: continue
        a, b = vertices[ns]-vertices[i]
        denom = np.linalg.norm(a)*np.linalg.norm(b)
        if denom <= 1e-12: continue
        theta = np.arccos(np.clip(a@b/denom, -1, 1))
        local.append((i, abs(2*theta/np.pi-1)))
    legacy = 1.-sum(weights[i]*(1-s) for i, s in local)/max(weights.sum(), 1e-12) if len(edges) else np.nan
    all_scores, all_weights = [], []
    for chain in graph_chains(vertices, edges):
        p = resample_chain(chain, step)
        closed = np.linalg.norm(p[0]-p[-1]) < 1e-10 if len(p)>2 else False
        if closed:
            p = p[:-1]
            before, after = p-np.roll(p, 1, axis=0), np.roll(p, -1, axis=0)-p
        elif len(p)>=3:
            before, after = p[1:-1]-p[:-2], p[2:]-p[1:-1]
        else: continue
        denom = np.linalg.norm(before, axis=1)*np.linalg.norm(after, axis=1)
        good = denom > 1e-12
        angle = np.arccos(np.clip(np.einsum('ij,ij->i', before[good], after[good])/denom[good], -1, 1))
        all_scores.extend(1-angle/np.pi)
        all_weights.extend((np.linalg.norm(before[good], axis=1)+np.linalg.norm(after[good], axis=1))/2)
    revised = float(np.average(all_scores, weights=all_weights)) if all_scores else np.nan
    return float(legacy), revised


def components(vertices, edges):
    e = np.asarray(edges, int).reshape(-1, 2)
    graph = coo_matrix((np.ones(len(e)), (e[:, 0], e[:, 1])), shape=(len(vertices), len(vertices)))
    return int(connected_components(graph, directed=False)[0]) if len(vertices) else 0


def summarize_local(values, threshold=.75):
    valid = np.isfinite(values)
    return dict(mean=float(np.mean(values[valid])) if valid.any() else np.nan,
                fraction=float(np.mean(values[valid] >= threshold)) if valid.any() else np.nan,
                valid_fraction=float(valid.mean()) if len(valid) else 0.)
