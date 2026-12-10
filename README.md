# swift-manpo-georef

A Swift port of the Manpo georeferencing library
([`manpo-georeflib`](https://github.com/ManpoProject/js-manpo-georef-lib), JavaScript, v0.2.0 —
commit `8d0b9de`).
It maps between illustrated or hand-drawn map images (pixel coordinates) and geographic
coordinates, using paired control points:

* **Affine TIN**: a Delaunay triangulation of the control points, with one affine transform per
  triangle. The inverse TIN reuses the forward triangle topology, so round trips are exact.
* **Affine TIN with TPS fallback** (recommended): TIN inside the convex hull, thin plate spline
  outside it. It also reports `orientationOutlier`, which flags correspondences that were
  probably entered the wrong way round.
* **Thin plate spline (TPS)** and **polynomial** (orders 1–3) transforms.
* **Helpers**: WGS84 ⇄ UTM, geodesic distances, point-to-polyline linear referencing, and
  similar geometry functions.

**The results are bit-identical to the JavaScript library.** Every transform, coefficient,
triangulation and helper in the golden fixtures matches to 0 ULP; see [Parity](#parity-with-the-javascript-library).

* Swift 5.9+ tools, iOS 17 / macOS 14, and Linux.
* The core uses Foundation only and has no dependencies.
* The Objective-C facade (`MGRGeoreferencer`) is compiled wherever the Objective-C runtime exists.

## Installation

```swift
// Package.swift
dependencies: [
    .package(url: "https://github.com/manpoproject/swift-manpo-georef.git", branch: "main"),
],
targets: [
    .target(name: "MyApp", dependencies: [.product(name: "ManpoGeoref", package: "swift-manpo-georef")]),
]
```

In Xcode, use *File ▸ Add Package Dependencies…* with the repository URL and add the
`ManpoGeoref` library to the app target. Objective-C code imports it with `@import ManpoGeoref;`.

## Usage (Swift)

```swift
import ManpoGeoref

// ctrlPts1[i] ↔ ctrlPts2[i]. Geographic points are (x: longitude, y: latitude).
let geo: [Point2D] = [Point2D(140.07, 39.67), Point2D(140.13, 39.71), Point2D(140.19, 39.68), Point2D(140.10, 39.75)]
let px:  [Point2D] = [Point2D(120, 860),      Point2D(430, 610),      Point2D(760, 800),      Point2D(300, 400)]

let g = try PointGeoreferencer(ctrlPts1: geo, ctrlPts2: px)   // crs1 = .geographic, crs2 = .simple
try g.precompute()                                            // optional: build the TINs now

// GPS fix → map pixel
var extra = TransformExtra()
let pixel = try g.georefAffineWithTINFallbackTPS(Point2D(140.12, 39.70), extra: &extra)
if extra.orientationOutlier == true { /* a control point near here is probably mismatched */ }

// map pixel → longitude/latitude
let lonLat = try g.georefInverseAffineWithTINFallbackTPS(Point2D(500, 700))

// batches (e.g. a whole trajectory); extras are parallel to the input
var extras = [TransformExtra]()
let track = try g.georefAffineWithTINFallbackTPS(trajectory, extra: &extras)

// other methods
let a = try g.georefAffineWithTIN(p)                      // TIN, extrapolating the nearest triangle
let t = try g.georefTPS(p)
let q = try g.georefPolynomial(p, order: .second)

// export fitted coefficients (Codable) and reuse them later without refitting
let saved = try JSONEncoder().encode(g.params)
let g2 = try PointGeoreferencer(ctrlPts1: geo, ctrlPts2: px,
                                params: try JSONDecoder().decode(GeorefParams.self, from: saved))
```

Errors are thrown as follows:

* `InsufficientControlPointsError`: too few points for TPS or for the polynomial order.
* `SingularMatrixError`: the control points are rank-deficient for TPS or the polynomial
  (e.g. all collinear), or the solver failed.
* `NoTrianglesError`: a TIN or triangle-contains method has no triangle to use (fewer than three
  non-collinear control points, or for triangle-contains a duplicated point).
* `GeorefError.controlPointCountMismatch`: the two control-point arrays differ in length.

`PointGeoreferencer` is thread-safe: lazy initialisation is serialised, and transforms are read-only.

## Usage (Objective-C)

```objc
@import ManpoGeoref;

NSArray<NSValue *> *geo = @[[NSValue valueWithCGPoint:CGPointMake(140.07, 39.67)], /* ... */];
NSArray<NSValue *> *px  = @[[NSValue valueWithCGPoint:CGPointMake(120, 860)],      /* ... */];

NSError *error = nil;
MGRGeoreferencer *g = [[MGRGeoreferencer alloc] initWithControlPoints1:geo controlPoints2:px
                                                                 crs1:MGRCrsGeographic crs2:MGRCrsSimple
                                                                error:&error];
[g precomputeAndReturnError:&error];

// one point (e.g. a GPS fix once per second)
CGPoint pixel;
MGRTransformExtra *extra = [MGRTransformExtra new];
if ([g transformPoint:CGPointMake(lon, lat) method:MGRTransformMethodAffineTINFallbackTPS
              inverse:NO result:&pixel extra:extra error:&error]) {
    BOOL suspicious = extra.orientationOutlier.boolValue;
}

// many points without boxing: interleaved x,y doubles (output may alias input)
[g transformCoordinates:xy output:xyOut count:n method:MGRTransformMethodAffineTINFallbackTPS
                inverse:NO insideFlags:NULL error:&error];

// NSValue arrays, with per-point extras
NSMutableArray<MGRTransformExtra *> *extras = [NSMutableArray array];
NSArray<NSValue *> *out = [g transformPoints:points method:MGRTransformMethodAffineTIN
                                     inverse:YES extras:extras error:&error];
```

`MGRTransformMethod` has the following cases: `AffineTINFallbackTPS`, `AffineTIN`, `TPS`,
`Polynomial1`, `Polynomial2`, `Polynomial3` and `AffineTriangleContains`. Errors use the domain
`MGRGeoreferencer.errorDomain` (`ManpoGeorefErrorDomain`), with codes from `MGRErrorCode`. The
underlying Swift object is available as `georeferencer`.

## JavaScript ↔ Swift API mapping

| JavaScript (`manpo-georeflib`) | Swift (`ManpoGeoref`) |
|---|---|
| `new PointGeoreferencer(ctrlPts1, ctrlPts2, crs1, crs2, params)` | `try PointGeoreferencer(ctrlPts1:ctrlPts2:crs1:crs2:params:)` |
| `[lon, lat]` / `[x, y]` arrays | `Point2D(x:y:)` (encodes as `[x, y]` JSON); `Point2D([Double])`, `.array` |
| `Crs.Geographic`, `Crs.Simple` | `Crs.geographic`, `Crs.simple` |
| `g.precompute()` | `try g.precompute()` |
| `g.georefAffineWithTIN(pt, extra, handle_exception)` (`handle_exception` deprecated, no effect) | `try g.georefAffineWithTIN(p)` / `(p, extra: &e)` / `([p])` / `([p], extra: &es)` |
| `g.georefInverseAffineWithTIN(...)` | `try g.georefInverseAffineWithTIN(...)` (same overloads) |
| `g.georefAffineWithTINFallbackTPS(...)` | `try g.georefAffineWithTINFallbackTPS(...)` |
| `g.georefInverseAffineWithTINFallbackTPS(...)` | `try g.georefInverseAffineWithTINFallbackTPS(...)` |
| `g.georefAffineWithTriangleContains(...)` | `try g.georefAffineWithTriangleContains(...)` → `Point2D?` (`nil` when `tinOnly`) |
| `g.georefInverseAffineWithTriangleContains(...)` | `try g.georefInverseAffineWithTriangleContains(...)` |
| `g.georefTPS(c)`, `g.georefInverseTPS(c)` | `try g.georefTPS(p)`, `try g.georefInverseTPS(p)` (+ batch) |
| `g.georefPolynomial(c, order)`, `g.georefInversePolynomial(c, order)` | `try g.georefPolynomial(p, order: .first/.second/.third)`, `georefInversePolynomial` |
| `extra` object (`inside`, `flippedTriangle`, `orientationOutlier`, `usedFallbackTPS`) | `TransformExtra` (same fields, `Bool?`; `nil` = key absent in JS) |
| batch `extra.inside` etc. (object of arrays) | `[TransformExtra]` (array of structs) |
| `g.params`, `params.forward.tps`, `params.inverse.poly[2]` (`{x, y, center, scale}`), `params.tinOnly` | `g.params` (`GeorefParams`, `Codable`), `.forward.tps`, `.inverse.poly[2]` (`TransformCoefficients` with `center`/`scale`), `.tinOnly` |
| `g.georefTIN1Triangles`, `tin1AffineParams`, `tin2AffineParams` | `try g.tinTriangles()`, `tinForwardAffineParams()`, `tinInverseAffineParams()` |
| `g.georefTIN1FlippedIndices`, `georefTIN1OrientationOutliers`, `georefTIN1` | `try g.tinFlippedIndices()`, `tinOrientationOutliers()`, `tin()` |
| `g.georefTriangles1` / `georefTriangles2` | `try g.forwardContainsTriangles()` / `inverseContainsTriangles()` |
| `g.params.forward.tps` after fitting | `try g.tpsCoefficients(inverse: false)`, `polynomialCoefficients(order:inverse:)` |
| `InsufficientControlPointsError` (`required`, `actual`, `message`) | `InsufficientControlPointsError` (`required`, `actual`, `method`, `message`) |
| `SingularMatrixError` (`method`, `cause`) | `SingularMatrixError` (`method`, `cause`, `message`) |
| `NoTrianglesError` (`method`, `actual`) | `NoTrianglesError` (`method`, `actual`, `message`) |
| constructor `Error` (length mismatch), mathjs `Error` (`inv` of a degenerate triangle) | `GeorefError.controlPointCountMismatch`, `GeorefError.math` |
| `householderLeastSquares(A, rhs)` | `householderLeastSquares(_:_:)` |
| `ProjectionLib.wgs84ToUTM(lon, lat, zone)` → `{x, y, zone, isNorthernHemisphere}` | `ProjectionLib.wgs84ToUTM(lon:lat:zone:)` → `UTMCoordinate` |
| `ProjectionLib.utmToWGS84(x, y, zone, north)` → `[lon, lat]` | `ProjectionLib.utmToWGS84(x:y:zone:isNorthernHemisphere:)` → `Point2D` |
| `ProjectionLib.getUTMZone`, constants `a f b e e0 k0` | same names |
| `degsToRads`, `radsToDegs` | same names (free functions) |
| `GeometryLib.*` (all static helpers) | `GeometryLib.*`, same names; array-tuples become named tuples, `null` becomes `nil` |
| `new Delaunator(coords)` | `Delaunator(coords:)` / `Delaunator(points:)` (`triangles`, `halfedges`, `hull`) |
| `GeographicLib.Geodesic.WGS84.Inverse/Direct` | `Geodesic.wgs84.inverse(lat1:lon1:lat2:lon2:)` / `.direct(lat1:lon1:azi1:s12:)` |
| `Math.sin`, `Math.log`, … (V8) | `JSMath.sin`, `JSMath.log`, … (bit-exact V8/fdlibm port) |

## Parity with the JavaScript library

**Tolerance: bit-identical.** Every comparison in the golden tests requires the same IEEE 754
bit pattern. +0 and −0 count as different; any NaN matches any NaN. Integer outputs
(triangles, halfedges, hull, flipped/outlier sets, chosen triangles, `extra` flags) and error
types and messages must also be equal. A looser tolerance would hide porting bugs: the Swift
code repeats every floating-point operation of the reference in the same order. That includes
the parts outside the library itself:

* **Libm:** V8 does not use the platform libm. Its `Math.sin/cos/tan/asin/acos/atan/atan2/atanh/log/log1p/cbrt/pow`
  are fdlibm (`v8/src/base/ieee754.cc`), and `Math.hypot` is a Kahan-summed builtin. glibc
  and Apple's libm differ from these in the last bit for 0.05–50% of inputs. `JSMath` is a
  literal Swift port (`Support/FDLibm.swift`), and it was checked against node on more than
  2 million inputs per function with 0 mismatches.
* **Linear algebra:** `Support/MathJS.swift` ports mathjs 15.2's `lup`, `lusolve`, `inv`,
  `multiply` and `dot`. That includes mathjs's *tolerant* comparisons: a pivot or right-hand
  side with |x| ≤ 1e-15 counts as zero. `Support/LeastSquares.swift` ports the JS 0.2.0 Householder
  QR and rank check in their documented operation order, and `JSNumberFormat` reproduces JS's
  number-to-string conversion so error messages that embed numbers are identical.
* **Triangulation:** Delaunator 5.0.1 and robust-predicates 3.0.2 (`orient2d`) are ported line for line.
* **Geodesics:** GeographicLib 2.1.1 `Inverse`/`Direct` is ported, so geodesic centroid distances
  (used in geographic CRS) match.

What the fixtures cover (`Tests/ManpoGeorefTests/Fixtures`):

| Fixture area | Content | Values compared |
|---|---|---|
| 12 datasets | sample data from the JS repo; Tokyo geo→image with warp; **folded** (two correspondences swapped); southern hemisphere with a **mirrored** point; pixel→pixel; regular 5×5 grid (co-circular, edge ties); 3 points; geo→geo; duplicate point; UTM-scale metres over ~1000 km; nearly collinear lon/lat; all-collinear | — |
| queries per dataset (forward and inverse) | control points, random interior points, centroids, shared-edge midpoints, just inside and just outside every hull edge, outside, far outside, random | — |
| 14 methods | TIN, inverse TIN, both fallbacks, TPS ×2, polynomial 1–3 ×2, triangle-contains ×2, with `extra` and errors (type and message) | 38,322 coordinates, 8,413 `extra` objects, 2,441 errors |
| structure | TIN topology, forward/inverse affine matrices, TPS and polynomial coefficients (incl. `center`/`scale`) | 5,619 |
| Delaunator | 13 point sets (uniform, 2000 points, tiny lon/lat spacing, grid, circle, duplicates, collinear, degenerate) | all indices |
| ProjectionLib, GeometryLib | UTM both ways and forced zone, similarity, segment/polyline distances, linear referencing, nearest/farthest, affine inverse, reference triangle search | 2,081 |
| GeographicLib | 2,075 inverse + 1,050 direct cases (city scale, poles, antipodal, meridional, ±180°) | 25,000 |
| `JSMath` | 150 hard vectors per function (inputs where glibc differs) | 1,950 |

The suite also includes ports of the intent of the JS unit tests (`test-georeflib.js`,
`test-tin-fallback-tps.js`, `test-fixes.js` and `test-projection.js`), batch/single
equivalence, concurrency, and `params` export/reuse. Everything passes in debug and in
release (`-O`) builds.

### Regenerating the fixtures

```bash
cd Tools/generate-fixtures
npm ci            # manpo-georeflib 0.2.0 from GitHub at a pinned commit; it pins its own dependencies
                  # exactly: delaunator 5.0.1, mathjs 15.2.0, geographiclib-geodesic 2.1.1, robust-predicates 3.0.2
npm run generate  # writes Tests/ManpoGeorefTests/Fixtures/georef.json and geodesic.json
swift test
```

The generators use a seeded PRNG, so regenerating reproduces the committed files byte for byte
(CI checks this). For a newer JS release, point `manpo-georeflib` in `package.json` at it
(an npm version once published, or a GitHub commit), update the version check at the top of
`generate.mjs`, regenerate, and investigate any diff.

## Performance

Transforms do not compute a distance to every triangle centroid, as the JS code does. A
uniform-grid index over the triangles' bounding boxes (`TriangleLocator`) finds the
containing triangles, and the selection rule of JS `georefTriangleForPoint` is then applied to
those candidates only. That rule picks the nearest centroid with the lowest index on ties, and
prefers unflipped triangles in the inverse direction. This is provably the same choice (see the
comment in `TriangleLocator.swift`), and a test checks it against a literal port of the JS
routine on every fixture query.

The fallback methods also skip the nearest-centroid scan for points outside the hull, where JS
computes and then discards it. With 150 control points, 2,000 TIN+TPS transforms take about
20 ms in a debug build on Linux.

The O(n) scan remains in two places: points outside the hull in the plain `georefAffineWithTIN`
methods (which need the nearest triangle), and TPS evaluation, which is inherently O(n).

## Known differences from the JavaScript library

None in numeric results. The API differs only where JS behaviour cannot be expressed in Swift or
is a crash:

1. **`handle_exception` is not a parameter.** It is deprecated and has no effect in JS 0.2.0.
2. **No `null`/`undefined` input.** JS returns `null` for a `null` point; Swift's types make
   such a call impossible. The single-point and batch forms are separate overloads.
3. **`GeometryLib.nearestPoint` with an empty array returns `nil`**, where JS throws a `TypeError`;
   likewise `nearestTriangleIndex` returns `nil` when the nearest vertex belongs to no triangle.
4. **`ProjectionLib.getUTMZone` of a non-finite longitude returns 0**, where JS returns `NaN`.
5. **Delaunator skips a point that lies exactly on the seed triangle's circumcenter.** JS
   computes a NaN hash key there and its hull walk degenerates. This never occurred in testing.
6. **Polynomial order is an enum (`PolynomialOrder`)**, so invalid orders cannot be passed.

`NOTES.md` lists behaviours of the JS (and Python) implementation that the port reproduces
faithfully but that you may want to change upstream.

## Layout

```
Sources/ManpoGeoref/
  Core/        PointGeoreferencer, GeometryLib, ProjectionLib, TriangleLocator, types, errors
  Delaunator/  Delaunator 5.0.1 + robust-predicates orient2d (ISC / Unlicense notices kept)
  Geodesic/    GeographicLib 2.1.1 Inverse/Direct (MIT, C. F. F. Karney)
  Support/     JSMath + FDLibm (V8's fdlibm, Sun/BSD notices kept), MathJS (mathjs routines)
  ObjC/        MGRGeoreferencer facade (#if canImport(ObjectiveC))
Tests/ManpoGeorefTests/   parity, helper, geodesic, JSMath and behaviour tests + fixtures
Tools/generate-fixtures/  Node scripts that produce the fixtures from the JS reference
Tools/objc-facade-check/  runs the facade's logic on Linux (@objc stripped)
```

## Licenses

This package is ISC, like the JS library. Bundled ports keep their notices:

* Delaunator: ISC, Mapbox.
* robust-predicates: Unlicense, after J. R. Shewchuk.
* GeographicLib: MIT, Charles Karney.
* fdlibm: Sun Microsystems permissive notice; V8 modifications are BSD-3-Clause.
* The mathjs algorithms (Apache-2.0) are re-implemented, not copied.
