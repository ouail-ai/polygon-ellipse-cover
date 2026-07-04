# Covering a Polygon with Ellipses

A small geometry project: **cover an arbitrary (possibly non-convex) polygon with a set of ellipses**.

The idea is a divide-and-conquer / greedy strategy:

1. **Decompose** the polygon into convex sub-polygons — one concavity is removed at a time, and this is *guaranteed to terminate* (proof below).
2. **Cover each convex piece** with its **Minimum-Volume Enclosing Ellipse (MVEE)**, computed with Khachiyan's algorithm.
3. The **union of those ellipses covers the original polygon** (every point of the polygon lies in some convex piece, which lies in its enclosing ellipse).

![decomposition and ellipse cover](assets/image_demo.png)

*Left: a non-convex polygon. Middle: Splitting the polygon into 9 convex pieces. Right: each piece covered by its minimum-volume enclosing ellipse.*

## Install

```bash
pip install -r requirements.txt   # numpy, matplotlib, shapely
```


## Use as a library

```python
from shapely.geometry import Polygon
from ellipse import convex_decomposition, minimum_enclosing_ellipse

poly = Polygon([(1, 0), (2, 0), (2, 1), (3, 1), (3, 2), (2, 2),
                (2, 3), (1, 3), (1, 2), (0, 2), (0, 1), (1, 1)])

for part in convex_decomposition(poly):
    ellipse, center, radii, angle = minimum_enclosing_ellipse(part)
    # ellipse: shapely Polygon | center: (cx, cy) | radii: (a, b) | angle: degrees
    print(center, radii, angle)
```

## How it works

### 1. Convex decomposition (bisector method)

A vertex is **concave** when its interior angle is strictly greater than 180°; a polygon is convex iff it has zero concave vertices. The algorithm repeatedly:

- picks a sub-polygon that still has a concave vertex (interior angle `α > 180°`);
- draws the **angle bisector** there, pointing into the interior, and extends it until it hits an opposite edge or another vertex;
- **splits** the sub-polygon along that bisector.

**Why it terminates (strict decrease in concavities).** The bisector halves the offending angle into two parts of `α/2 < 180°`, so *that* vertex is no longer concave. It remains to check no new concavity is introduced:

- **Bisector meets an edge:** two new interior angles are created, both `< 180°` — no new concavity.
- **Bisector meets a vertex:** it divides the region into two sub-angles. If both were concave their sum would exceed 360°, which is impossible; if exactly one is concave, that vertex was *already* concave, so the total count doesn't rise.

Each iteration therefore **strictly reduces the total number of concave vertices**, so after finitely many steps every sub-polygon is convex.

### 2. Minimum-Volume Enclosing Ellipse (Khachiyan)

For each convex piece, `minimum_enclosing_ellipse` runs **Khachiyan's algorithm** to find the smallest-area ellipse containing all vertices. It iterates on a weight distribution over the points until the Löwner–John optimality gap drops below `tol`, then reads off the center, semi-axes `(a, b)`, and rotation angle from the resulting positive-definite matrix.

## Files

| File | What |
|---|---|
| `ellipse.py` | Library: `minimum_enclosing_ellipse`, `convex_decomposition`, `concave_vertices`, `is_convex`, `bisector_line_inside`, `plot_polygons`. |
| `demo.py` | End-to-end demo on a cross polygon; renders `assets/cover_demo.png`. |

## Notes & limitations

- The cover is **not minimal** in the number of ellipses — it's one MVEE per convex piece, so the count follows the decomposition, not an optimal packing.
- Decomposition splits at the *first* concave vertex each step; different vertex-selection heuristics yield different (still valid) partitions.
- `convex_decomposition` has a `max_depth` guard (default 10) for robustness on degenerate inputs.

## License

MIT — see [LICENSE](LICENSE).
