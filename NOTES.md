# Notes on the reference implementations

Observations made while porting `manpo-georeflib` 0.1.7 (JS) to Swift, and while comparing it
with `python-manpo-georef`. The Swift port reproduces the JS behaviour bit for bit, including
the items below, except where `README.md › Known differences` says otherwise. Nothing here was
changed in the JS or Python repositories.

## Status (manpo-georeflib 0.2.0)

JS items 1–5 below were fixed in `manpo-georeflib` 0.2.0
(ManpoProject/js-manpo-georef-lib PR #1, commit `8d0b9de`, published to npm as 0.2.0). The Swift port follows
0.2.0 and stays bit-identical, including the new error messages.

* `nearestTriangleInTIN` returns the triangle index.
* Empty triangulations throw `NoTrianglesError`.
  * TIN and triangle-contains methods throw it before transforming anything, even for an empty batch.
  * The TIN-with-TPS-fallback methods check per point, so an empty batch returns `[]`.
* Rank-deficient TPS and polynomial systems throw `SingularMatrixError`. The rank check compares each
  pivot against max(rows, cols)·ε·max|pivot|.
  * For TPS the check runs on a centred, uniformly scaled copy of the points. The solve still uses
    the original system, so valid TPS results did not change.
* Polynomials are fitted in centred and scaled coordinates by Householder QR. The coefficients carry
  `center` and `scale`.
* The dependency versions are pinned exactly.

Still open:

* **The TPS solve itself still uses mathjs, with its absolute 1e-15 zero test.** A valid configuration
  can therefore pass the new rank check and then fail in the solve. Example: five points spread over
  1e-9 units around (5e5, 4e6). JS and Swift both throw `SingularMatrixError` ("Linear system cannot
  be solved since matrix is singular"). This doesn't matter at map scales, but solving the
  normalised system, as the rank check already does, would remove it.
* **Triangles whose target points are exactly collinear still fail with mathjs's `inv` error.** The
  `Error: Cannot calculate inverse, determinant is zero` comes from `affineParamsOfTriangle`, not a
  typed error. Fixture `near-collinear-lonlat` has an inverse TIN containing such a triangle.
* **Python port:** the triangle search was aligned with JS on branch `claude/js-parity-triangle-search`
  of python-manpo-georef. Porting the 0.2.0 fixes is in progress.

The original findings follow, as reported against 0.1.7.

## JavaScript (`manpo-georeflib` 0.1.7)

1. **`GeometryLib.nearestTriangleInTIN` always throws.**
   * It iterates the `[index, triangle]` pairs from `trianglesIncludeVertexIndexInTIN` but passes
     each pair to `trianglePointsInTIN`, which expects a triangle.
   * `triangleCentroid` then reads `points[2][0]` of a two-element array: `TypeError: Cannot read
     properties of undefined (reading '0')`. The fixture records this (`geometry.nearestTriangleInTINThrows`).
   * The fix is to use `t[1]` and return `dists[0][0][0]`, or simply delegate to
     `nearestTriangleIndex(p, trianglesInTIN(tin), pointsInTIN(tin), crs)`, which is what Swift does.

2. **Empty triangulations crash instead of reporting an error.** With fewer than three
   control points, or with all of them collinear or coincident:
   * Delaunator returns no triangles.
   * `georefTriangleForPoint` then dereferences `distArr[0]` of an empty array, and every TIN
     method throws `TypeError`.
   * The same happens for the triangle-contains methods when every candidate triangle contains
     another control point. A duplicated control point is enough (fixture `duplicate-point`).
   * As a consequence, the `handle_exception` branches in `georefAffineWithTIN` and
     `georefInverseAffineWithTIN` (`params === undefined`) cannot be reached.
   * Suggestion: throw `InsufficientControlPointsError(3, n, 'TIN')` or a dedicated error. Swift throws
     `GeorefError.noTriangles`.

3. **mathjs's tolerant zero test can hide singular systems.**
   * `lup`, `lsolve` and `usolve` compare with `equalScalar`/`larger`, which use `relTol = 1e-12`
     and `absTol = 1e-15`. A right-hand side or pivot with |x| ≤ 1e-15 is treated as exactly
     zero, and a zero right-hand side lets `lsolve`/`usolve` "choose 0" for a singular row
     instead of throwing.
   * Example (fixture `collinear`): TPS on the collinear points (0,0), (1,1), (2,2), (3,3) does not
     throw `SingularMatrixError`. It silently returns coefficients mapping (x, y) → (10x, 10x),
     ignoring y. The polynomial fits could degenerate the same way.
   * The absolute 1e-15 threshold also makes the behaviour scale-dependent: it applies to
     values in squared degrees, metres or pixels alike.
   * Suggestion: check the rank or condition number explicitly before trusting a TPS or polynomial fit.

4. **Polynomial fits on raw longitude/latitude are badly conditioned.**
   * The normal equations `AᵀA` are built from monomials of uncentred coordinates. With lon ≈ 140,
     a second-order fit has entries spanning about 10⁸ and a condition number near the limit of
     double precision; third order is worse.
   * JS (mathjs LU without scaling) and Python (LAPACK `lu_factor`) then disagree. For the
     Tokyo fixture the forward 2nd-order results differ by up to ~100% relative.
   * The inverse direction, whose inputs are pixel coordinates, agrees to ~1e-13.
   * Centring and scaling the source coordinates (and solving by QR, or least squares on the
     design matrix) would make the result well defined. Swift reproduces the JS numbers exactly
     but inherits the problem.

5. **Dependency versions.**
   * `package.json` uses caret ranges. A fresh `npm install manpo-georeflib` today gets
     delaunator 5.1.0, mathjs 15.3.0 (whose `lup` now uses `isZero` instead of `equalScalar`) and
     geographiclib-geodesic 2.2.0 (which changed one branch of `Inverse` for long meridional
     geodesics).
   * The repository lockfile pins 5.0.1 / 15.2.0 / 2.1.1. The Swift fixtures follow the lockfile.
     Regenerating them with the newest versions produced identical output for every fixture case.
   * Pinning exact versions in `package.json` would make the numbers reproducible for npm users too.

6. **Minor.**
   * `GeometryLib.nearestPoint(p, [])` throws a `TypeError`; only `null`/`undefined` returns `[-1, null]`.
   * `ProjectionLib.wgs84ToUTM(lon, lat, 0)` treats zone 0 as "compute the zone" (`zone || ...`).
   * Delaunator's hull walk degenerates if a point lies exactly on the seed circumcenter (NaN hash
     key). This is an upstream Delaunator edge case, not specific to this library.

## Python (`python-manpo-georef`) compared with JS

I ran the Python library on the same fixture datasets. TPS and inverse polynomials agree with
JS to ~1e-10 relative or better, and the TIN agrees exactly for interior points. The differences:

* **Candidate search limited to 15 centroids, in planar degrees.**
  * `georef_triangle_for_point` with a `cKDTree` only tests the 15 nearest centroids for
    containment, using Euclidean distance in degrees. JS tests every triangle and ranks
    geodesically in geographic CRS.
  * Outside the hull, Python can therefore pick a different "nearest" triangle for extrapolation:
    1–6 points per geographic dataset differ, by up to ~3 relative.
  * In large or folded meshes, Python can report a point as outside the TIN when the containing
    triangle is not among the 15 nearest centroids. The TPS fallback is then used where JS keeps
    the affine result: 1–2 inverse-fallback points per dataset.
  * The Swift port uses a grid index whose candidate set is provably complete, so it matches JS exactly.
* **Triangulation.** Python uses scipy/Qhull, JS uses Delaunator. They can choose different
  diagonals for exactly or nearly co-circular quadrilaterals. In these fixtures the
  triangulations happened to agree; for example, `four-points-geo-geo` produces the same two
  triangles. The differences seen there (~1e-5 relative, points outside the hull) come from the
  planar-versus-geodesic nearest-centroid choice described above.
* **Linear algebra.** LAPACK partial pivoting versus mathjs's tolerant pivoting gives ulp-level
  differences, except for the ill-conditioned forward polynomials (item 4 above).
