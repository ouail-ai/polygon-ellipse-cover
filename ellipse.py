import numpy as np
import matplotlib.pyplot as plt
import random
from shapely.geometry import Polygon, Point, LineString
from matplotlib.patches import Ellipse
from shapely import unary_union
from shapely.ops import split
from shapely.affinity import scale, rotate, translate

def minimum_enclosing_ellipse(polygon, tol=1e-5):
    """
    Compute the minimum volume enclosing ellipse (MVEE)
    that covers a Shapely polygon.

    Parameters
    ----------
    polygon : shapely.geometry.Polygon
        The input polygon.
    tol : float
        Convergence tolerance for Khachiyan's algorithm.

    Returns
    -------
    ellipse : shapely.geometry.Polygon
        A Shapely polygon approximating the covering ellipse.
    center : tuple
        (cx, cy) coordinates of ellipse center.
    radii : tuple
        (a, b) semi-axes lengths.
    angle : float
        Rotation angle in degrees.
    """

    coords = np.array(polygon.exterior.coords)
    N, d = coords.shape
    Q = np.column_stack((coords, np.ones(N)))
    u = np.ones(N) / N

    # --- Khachiyan algorithm ---
    while True:
        X = Q.T @ np.diag(u) @ Q
        M = np.diag(Q @ np.linalg.inv(X) @ Q.T)
        j = np.argmax(M)
        step_size = (M[j] - d - 1) / ((d + 1) * (M[j] - 1))
        new_u = (1 - step_size) * u
        new_u[j] += step_size
        if np.linalg.norm(new_u - u) < tol:
            break
        u = new_u

    # --- Get ellipse parameters ---
    center = u @ coords
    A = np.linalg.inv(coords.T @ np.diag(u) @ coords - np.outer(center, center)) / d

    # Eigen-decomposition
    U, s, _ = np.linalg.svd(A)
    radii = 1.0 / np.sqrt(s)
    angle = np.degrees(np.arctan2(U[1, 0], U[0, 0]))

    # --- Build ellipse shapely geometry ---
    circle = Point(0, 0).buffer(1, resolution=256)  # unit circle
    ellipse = scale(circle, radii[0], radii[1])
    ellipse = rotate(ellipse, angle, origin=(0, 0))
    ellipse = translate(ellipse, center[0], center[1])

    return ellipse, tuple(center), tuple(radii), angle




def is_convex(polygon):
    # Verify whether a polygon (of type Shapely) is convex
    return polygon.convex_hull.equals(polygon)


def concave_vertices(polygon):
    # Find concave vertices of a polygon (of type Shapely)
    coords = np.array(polygon.exterior.coords[:-1])
    concave = []
    ccw = polygon.exterior.is_ccw  # True if counterclockwise
    for i in range(len(coords)):
        p1 = coords[i - 1]
        p2 = coords[i]
        p3 = coords[(i + 1) % len(coords)]
        cross = np.cross(p2 - p1, p3 - p2)
        # Concave depends on orientation
        if (ccw and cross < 0) or (not ccw and cross > 0):
            concave.append(i)
    return concave


def bisector_line_inside(polygon, coords, i, length=1000):
    # Compute bisector line at vertex i pointing inside the polygon
    p_prev = coords[i - 1]
    p_curr = coords[i]
    p_next = coords[(i + 1) % len(coords)]

    v1 = (p_prev - p_curr)
    v2 = (p_next - p_curr)
    v1 /= np.linalg.norm(v1)
    v2 /= np.linalg.norm(v2)
    bis = v1 + v2
    bis /= np.linalg.norm(bis)

    # Check if p_curr + bis*small_step is inside the polygon
    test_point = Point(p_curr + bis * 1)
    if not polygon.contains(test_point):
        bis = -bis  # flip direction to point inside
    p_far = p_curr + bis * length
    return LineString([p_curr, p_far])


def convex_decomposition(polygon,depth=0,max_depth=10):
    """Decompose polygon into convex sub-polygons."""
    if depth==max_depth:
        return [polygon]
    if is_convex(polygon):
        return [polygon]
    
    coords = np.array(polygon.exterior.coords[:-1])
    concave_idx = concave_vertices(polygon)
    i = concave_idx[0]
    line = bisector_line_inside(polygon,coords, i)

    splitted = split(polygon, line)
    parts = []

    # Filter only Polygons from GeometryCollection
    for geom in splitted.geoms:
        if isinstance(geom, Polygon):
            parts.extend(convex_decomposition(geom,depth=depth+1))
    return parts

def plot_polygons(polygons, base_poly=None):
    """
    input:
        polygons: list of shapely Polygons to plot
        base_poly: optional shapely Polygon to plot as base
    Plots the given polygons using matplotlib.
    """
    fig, ax = plt.subplots()
    if base_poly:
        ax.plot(*base_poly.exterior.xy, color="black", linewidth=2)
    for p in polygons:
        color = (random.random(), random.random(), random.random(), 0.5)
        x, y = p.exterior.xy
        ax.fill(x, y, color=color, edgecolor="black", linewidth=1)
    ax.set_aspect("equal")
    plt.show()