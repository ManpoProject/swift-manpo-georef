import Foundation

/// Geometry helpers (JS `GeometryLib`). All functions are static and mirror the JS ones
/// one to one; where JS returns a tuple-like array, Swift returns a named tuple.
///
/// Sorting: wherever JS sorts by distance with `Array.prototype.sort` (stable) and takes the
/// first entries, Swift uses an explicit `(distance, index)` ordering, which selects exactly
/// the same elements.
public enum GeometryLib {
    /// Radius of the earth used by the spherical cross-track formula (JS `GeometryLib.R`).
    public static let R = 6371000.0

    // MARK: - Distances

    /// Geodesic distance in metres between two `[lon, lat]` points on WGS84.
    public static func geoDistance(_ p1: Point2D, _ p2: Point2D) -> Double {
        Geodesic.wgs84.inverse(lat1: p1.y, lon1: p1.x, lat2: p2.y, lon2: p2.x).s12
    }

    /// Euclidean distance (`Math.hypot` semantics).
    @inlinable
    public static func simpleDistance(_ p1: Point2D, _ p2: Point2D) -> Double {
        JSMath.hypot(p1.x - p2.x, p1.y - p2.y)
    }

    public static func distance(_ p1: Point2D, _ p2: Point2D, crs: Crs) -> Double {
        crs == .geographic ? geoDistance(p1, p2) : simpleDistance(p1, p2)
    }

    // MARK: - Triangles

    public static func triangleCentroid(_ points: [Point2D]) -> Point2D {
        triangleCentroid(points[0], points[1], points[2])
    }

    @inlinable
    public static func triangleCentroid(_ p0: Point2D, _ p1: Point2D, _ p2: Point2D) -> Point2D {
        Point2D((p0.x + p1.x + p2.x) / 3, (p0.y + p1.y + p2.y) / 3)
    }

    public static func centroidsOfTriangles(_ triangles: [Triangle], _ pts: [Point2D]) -> [Point2D] {
        triangles.map { triangleCentroid(pts[$0.a], pts[$0.b], pts[$0.c]) }
    }

    /// Distances from `p` to every point of `pts`, sorted ascending (stable): `[(index, distance)]`.
    public static func sortDistance(_ p: Point2D, _ pts: [Point2D], crs: Crs) -> [(index: Int, distance: Double)] {
        let d = pts.enumerated().map { (index: $0.offset, distance: distance(p, $0.element, crs: crs)) }
        return stableSortedByDistance(d)
    }

    static func stableSortedByDistance(_ d: [(index: Int, distance: Double)]) -> [(index: Int, distance: Double)] {
        d.sorted { l, r in l.distance < r.distance || (l.distance == r.distance && l.index < r.index) }
    }

    /// Nearest point of `pts` to `p`. Returns `nil` for an empty array (JS: `[-1, null]` for
    /// `null`/`undefined`, a `TypeError` for `[]`).
    public static func nearestPoint(_ p: Point2D, _ pts: [Point2D], crs: Crs) -> (index: Int, point: Point2D)? {
        guard !pts.isEmpty else { return nil }
        if pts.count == 1 { return (0, pts[0]) }
        var bestIdx = 0
        var bestDist = distance(p, pts[0], crs: crs)
        for i in 1..<pts.count {
            let d = distance(p, pts[i], crs: crs)
            if d < bestDist { bestDist = d; bestIdx = i }
        }
        return (bestIdx, pts[bestIdx])
    }

    /// The two nearest points (JS `nearestTwoPoints`); missing entries are `-1` / `nil` as in JS.
    public static func nearestTwoPoints(_ p: Point2D, _ pts: [Point2D], crs: Crs)
        -> (index1: Int, index2: Int, point1: Point2D?, point2: Point2D?) {
        if pts.isEmpty { return (-1, -1, nil, nil) }
        if pts.count == 1 { return (0, -1, pts[0], nil) }
        let d = sortDistance(p, pts, crs: crs)
        return (d[0].index, d[1].index, pts[d[0].index], pts[d[1].index])
    }

    /// The three nearest points (JS `nearestThreePoints`); missing entries are `-1` / `nil` as in JS.
    public static func nearestThreePoints(_ p: Point2D, _ pts: [Point2D], crs: Crs)
        -> (index1: Int, index2: Int, index3: Int, point1: Point2D?, point2: Point2D?, point3: Point2D?) {
        if pts.isEmpty { return (-1, -1, -1, nil, nil, nil) }
        if pts.count == 1 { return (0, -1, -1, pts[0], nil, nil) }
        let d = sortDistance(p, pts, crs: crs)
        if pts.count == 2 { return (d[0].index, d[1].index, -1, pts[d[0].index], pts[d[1].index], nil) }
        return (d[0].index, d[1].index, d[2].index, pts[d[0].index], pts[d[1].index], pts[d[2].index])
    }

    /// Indices of the two points farthest apart (JS `farthestTwoPoints`); `(-1, -1)` for fewer than two points.
    public static func farthestTwoPoints(_ pts: [Point2D], crs: Crs) -> (index1: Int, index2: Int) {
        let count = pts.count
        var maxVal = -1.0, idx1 = -1, idx2 = -1
        guard count >= 2 else { return (idx1, idx2) }
        for i in 0..<(count - 1) {
            for j in (i + 1)..<count {
                let v: Double
                if crs == .geographic {
                    v = geoDistance(pts[i], pts[j])
                } else {
                    let dx = pts[i].x - pts[j].x, dy = pts[i].y - pts[j].y
                    v = dx * dx + dy * dy
                }
                if v > maxVal { maxVal = v; idx1 = i; idx2 = j }
            }
        }
        return (idx1, idx2)
    }

    // MARK: - TIN helpers

    /// Delaunay triangulation of the points (JS `generateTIN`).
    public static func generateTIN(_ pts: [Point2D]) -> Delaunator {
        Delaunator(coords: pointsToCoords(pts))
    }

    public static func trianglePointsInTIN(_ tri: Triangle, _ tin: Delaunator) -> [Point2D] {
        [pointInCoordsByIndex(tri.a, tin.coords), pointInCoordsByIndex(tri.b, tin.coords), pointInCoordsByIndex(tri.c, tin.coords)]
    }

    public static func coordsToPoints(_ coords: [Double]) -> [Point2D] {
        var pts = [Point2D]()
        pts.reserveCapacity(coords.count / 2)
        var i = 0
        while i < coords.count - 1 {
            pts.append(Point2D(coords[i], coords[i + 1]))
            i += 2
        }
        return pts
    }

    public static func pointsInTIN(_ tin: Delaunator) -> [Point2D] { coordsToPoints(tin.coords) }

    public static func pointsToCoords(_ pts: [Point2D]) -> [Double] {
        var c = [Double]()
        c.reserveCapacity(pts.count * 2)
        for p in pts { c.append(p.x); c.append(p.y) }
        return c
    }

    public static func trianglesInTIN(_ tin: Delaunator) -> [Triangle] {
        let t = tin.triangles
        return (0..<(t.count / 3)).map { Triangle(t[$0 * 3], t[$0 * 3 + 1], t[$0 * 3 + 2]) }
    }

    public static func trianglePoints(_ tri: Triangle, _ pts: [Point2D]) -> [Point2D] {
        [pts[tri.a], pts[tri.b], pts[tri.c]]
    }

    public static func pointInCoordsByIndex(_ idx: Int, _ coords: [Double]) -> Point2D {
        Point2D(coords[idx * 2], coords[idx * 2 + 1])
    }

    /// Triangles of the TIN having vertex `idx`, as `(triangleIndex, triangle)` pairs.
    public static func trianglesIncludeVertexIndexInTIN(_ idx: Int, _ tin: Delaunator) -> [(index: Int, triangle: Triangle)] {
        trianglesIncludeVertexIndex(idx, trianglesInTIN(tin))
    }

    public static func trianglesIncludeVertexIndex(_ idx: Int, _ triangles: [Triangle]) -> [(index: Int, triangle: Triangle)] {
        var res = [(index: Int, triangle: Triangle)]()
        for (i, t) in triangles.enumerated() where t.contains(idx) { res.append((i, t)) }
        return res
    }

    /// Index of the triangle of the TIN whose centroid is nearest to `p`, among the triangles
    /// incident to the vertex nearest to `p` (JS `nearestTriangleInTIN`, fixed in 0.2.0 to delegate
    /// to `nearestTriangleIndex`).
    public static func nearestTriangleInTIN(_ p: Point2D, _ tin: Delaunator, crs: Crs) throws -> Int? {
        try nearestTriangleIndex(p, trianglesInTIN(tin), pointsInTIN(tin), crs: crs)
    }

    /// Index of the triangle whose centroid is nearest to `p`, among the triangles incident to the
    /// vertex nearest to `p` (JS `nearestTriangleIndex`).
    /// - Returns: `nil` if the nearest vertex belongs to no triangle (JS: `TypeError`).
    /// - Throws: `NoTrianglesError` if `triangles` is empty.
    public static func nearestTriangleIndex(_ p: Point2D, _ triangles: [Triangle], _ vertices: [Point2D], crs: Crs) throws -> Int? {
        if triangles.isEmpty { throw NoTrianglesError(method: "nearestTriangleIndex", actual: vertices.count) }
        guard let nearest = nearestPoint(p, vertices, crs: crs) else { return nil }
        let tri = trianglesIncludeVertexIndex(nearest.index, triangles)
        var best: (order: Int, triIndex: Int, distance: Double)? = nil
        for (order, t) in tri.enumerated() {
            let c = triangleCentroid(vertices[t.triangle.a], vertices[t.triangle.b], vertices[t.triangle.c])
            let d = distance(p, c, crs: crs)
            if best == nil || d < best!.distance { best = (order, t.index, d) }
        }
        return best?.triIndex
    }

    // MARK: - Point ↔ segment / polyline

    /// Distance from `p` to the geodesic segment `p1`–`p2` (spherical cross-track approximation,
    /// JS `geoDistancePointToSegmentArc`). Returns the distance and the nearest point on the segment.
    public static func geoDistancePointToSegmentArc(_ p: Point2D, _ p1: Point2D, _ p2: Point2D) -> (distance: Double, point: Point2D) {
        let g = Geodesic.wgs84
        let inv12 = g.inverse(lat1: p1.y, lon1: p1.x, lat2: p2.y, lon2: p2.x)
        let bear12 = inv12.azi1
        let inv13 = g.inverse(lat1: p1.y, lon1: p1.x, lat2: p.y, lon2: p.x)
        let bear13 = inv13.azi1
        let dis13 = inv13.s12
        var diff = Swift.abs(bear13 - bear12)
        if diff > 180 {
            diff = 360 - diff
        }
        if diff > 90 {
            return (dis13, p1)
        } else {
            let dxt = JSMath.asin(JSMath.sin(dis13 / R) * JSMath.sin(degsToRads(bear13 - bear12))) * R
            let dis12 = inv12.s12
            let dis14 = JSMath.acos(JSMath.cos(dis13 / R) / JSMath.cos(dxt / R)) * R
            if dis14 > dis12 {
                let dis23 = g.inverse(lat1: p2.y, lon1: p2.x, lat2: p.y, lon2: p.x).s12
                return (dis23, p2)
            } else {
                let direct12 = g.direct(lat1: p1.y, lon1: p1.x, azi1: bear12, s12: dis14)
                return (Swift.abs(dxt), Point2D(direct12.lon2, direct12.lat2))
            }
        }
    }

    public static func simpleDistancePointToSegment(_ p: Point2D, _ p1: Point2D, _ p2: Point2D) -> (distance: Double, point: Point2D) {
        let nearest = nearestPointOnSegment(p, p1, p2)
        return (simpleDistance(p, nearest), nearest)
    }

    public static func nearestPointOnSegment(_ p: Point2D, _ p1: Point2D, _ p2: Point2D) -> Point2D {
        let px = p2.x - p1.x
        let py = p2.y - p1.y
        let som = px * px + py * py
        if som == 0 { return p1 } // degenerate segment
        let u = ((p.x - p1.x) * px + (p.y - p1.y) * py) / som
        if u >= 1 { return p2 }
        if u <= 0 { return p1 }
        return Point2D(p1.x + px * u, p1.y + py * u)
    }

    /// Distance from a point to a polyline: `(distance, nearestPoint, segmentIndex)`.
    /// - Throws: `GeorefError.illegalArgument("Not a legal line")` for fewer than two vertices.
    public static func distancePointToLinestring(_ p: Point2D, _ l: [Point2D], crs: Crs) throws
        -> (distance: Double, point: Point2D, segmentIndex: Int) {
        guard l.count >= 2 else { throw GeorefError.illegalArgument("Not a legal line") }
        var best: (distance: Double, point: Point2D, segmentIndex: Int)? = nil
        for i in 0..<(l.count - 1) {
            let r = crs == .geographic ? geoDistancePointToSegmentArc(p, l[i], l[i + 1])
                : simpleDistancePointToSegment(p, l[i], l[i + 1])
            if best == nil || r.distance < best!.distance { best = (r.distance, r.point, i) }
        }
        return best!
    }

    public static func segmentLengthsOfGeoLinestring(_ l: [Point2D]) -> [Double] {
        guard l.count >= 2 else { return [] }
        return (0..<(l.count - 1)).map { geoDistance(l[$0], l[$0 + 1]) }
    }

    public static func segmentLengthsOfSimpleLinestring(_ l: [Point2D]) -> [Double] {
        guard l.count >= 2 else { return [] }
        return (0..<(l.count - 1)).map { simpleDistance(l[$0], l[$0 + 1]) }
    }

    /// lodash `sum`: sequential, starting from the first element; 0 for an empty array.
    static func lodashSum(_ a: ArraySlice<Double>) -> Double {
        guard var r = a.first else { return 0 }
        for v in a.dropFirst() { r = r + v }
        return r
    }

    /// Linear referencing (JS `linearRefPointOnLinestring`): projects `p` onto `polyline1`, and returns
    /// the point at the same length proportion along `polyline2`, plus the distance from `p` to
    /// `polyline1`. Returns `(nil, .infinity)` when that distance exceeds the buffer `bf`.
    public static func linearRefPointOnLinestring(_ p: Point2D, _ polyline1: [Point2D], _ polyline2: [Point2D],
                                                  crs1: Crs, crs2: Crs, bf: Double) throws -> (point: Point2D?, distance: Double) {
        let r = try distancePointToLinestring(p, polyline1, crs: crs1)
        if r.distance > bf { return (nil, .infinity) }
        let prop = propOfPointOnLinestring(r.point, polyline1, segIdx: r.segmentIndex, crs: crs1)
        return (pointOfPropOnLinestring(prop, polyline2, crs: crs2), r.distance)
    }

    public static func propOfPointOnLinestring(_ p: Point2D, _ l: [Point2D], segIdx: Int, crs: Crs) -> Double {
        let segLens = crs == .geographic ? segmentLengthsOfGeoLinestring(l) : segmentLengthsOfSimpleLinestring(l)
        let totalLen = lodashSum(segLens[...])
        let refLen = lodashSum(segLens[0..<segIdx]) + distance(l[segIdx], p, crs: crs)
        return refLen / totalLen
    }

    public static func pointOfPropOnSimpleLinestring(_ prop: Double, _ l: [Point2D]) -> Point2D {
        if prop <= 0 { return l[0] }
        if prop >= 1 { return l[l.count - 1] }
        let segLens = segmentLengthsOfSimpleLinestring(l)
        let sumLen = lodashSum(segLens[...])
        let refLen = sumLen * prop
        var currentLen = 0.0
        for i in 0..<segLens.count {
            currentLen += segLens[i]
            if currentLen > refLen {
                let d = currentLen - refLen
                let r = d / segLens[i]
                let dx = l[i + 1].x - l[i].x
                let dy = l[i + 1].y - l[i].y
                return Point2D(l[i + 1].x - dx * r, l[i + 1].y - dy * r)
            }
        }
        return l[l.count - 1]
    }

    public static func pointOfPropOnGeoLinestring(_ prop: Double, _ l: [Point2D]) -> Point2D {
        if prop <= 0 { return l[0] }
        if prop >= 1 { return l[l.count - 1] }
        let segLens = segmentLengthsOfGeoLinestring(l)
        let sumLen = lodashSum(segLens[...])
        let refLen = sumLen * prop
        var currentLen = 0.0
        for i in 0..<segLens.count {
            currentLen += segLens[i]
            if currentLen > refLen {
                let d = currentLen - refLen
                let r = d / segLens[i]
                let g = Geodesic.wgs84
                let inv = g.inverse(lat1: l[i].y, lon1: l[i].x, lat2: l[i + 1].y, lon2: l[i + 1].x)
                let direct = g.direct(lat1: l[i].y, lon1: l[i].x, azi1: inv.azi1, s12: inv.s12 * r)
                return Point2D(direct.lon2, direct.lat2)
            }
        }
        return l[l.count - 1]
    }

    public static func pointOfPropOnLinestring(_ prop: Double, _ l: [Point2D], crs: Crs) -> Point2D {
        crs == .geographic ? pointOfPropOnGeoLinestring(prop, l) : pointOfPropOnSimpleLinestring(prop, l)
    }

    // MARK: - Affine transforms

    /// Affine parameters of every TIN triangle, from TIN space to `pts` (JS `affineParamsOfTIN`).
    public static func affineParamsOfTIN(_ tin: Delaunator, _ pts: [Point2D]) throws -> [AffineMatrix] {
        try trianglesInTIN(tin).map { tri in
            try affineParamsOfTriangle(trianglePointsInTIN(tri, tin), trianglePoints(tri, pts))
        }
    }

    /// Affine matrix mapping triangle `tri1` onto `tri2`: `aug2 · inv(aug1)` (JS `affineParamsOfTriangle`).
    /// - Throws: `GeorefError.math("Cannot calculate inverse, determinant is zero")` for a degenerate `tri1`.
    public static func affineParamsOfTriangle(_ tri1: [Point2D], _ tri2: [Point2D]) throws -> AffineMatrix {
        let aug1: [[Double]] = [
            [tri1[0].x, tri1[1].x, tri1[2].x],
            [tri1[0].y, tri1[1].y, tri1[2].y],
            [1, 1, 1],
        ]
        let aug2: [[Double]] = [
            [tri2[0].x, tri2[1].x, tri2[2].x],
            [tri2[0].y, tri2[1].y, tri2[2].y],
            [1, 1, 1],
        ]
        let inv1: [[Double]]
        do { inv1 = try MathJS.inv(aug1) } catch let f as MathJS.Failure { throw GeorefError.math(f.message) }
        return AffineMatrix(rows: MathJS.multiply(aug2, inv1))
    }

    public static func affineParamsOfTriangles(_ triangles: [Triangle], _ ctrlPts1: [Point2D], _ ctrlPts2: [Point2D]) throws -> [AffineMatrix] {
        try triangles.map { tri in
            try affineParamsOfTriangle([ctrlPts1[tri.a], ctrlPts1[tri.b], ctrlPts1[tri.c]],
                                       [ctrlPts2[tri.a], ctrlPts2[tri.b], ctrlPts2[tri.c]])
        }
    }

    /// `t · [x, y, 1]` (JS `affineTransformPoint`).
    @inlinable
    public static func affineTransformPoint(_ p: Point2D, _ t: AffineMatrix) -> Point2D {
        let r0 = t.rows[0], r1 = t.rows[1]
        return Point2D(r0[0] * p.x + r0[1] * p.y + r0[2] * 1, r1[0] * p.x + r1[1] * p.y + r1[2] * 1)
    }

    /// `inv(t) · [x, y, 1]` (JS `affineTransformInversePoint`).
    public static func affineTransformInversePoint(_ p: Point2D, _ t: AffineMatrix) throws -> Point2D {
        let tInv: [[Double]]
        do { tInv = try MathJS.inv(t.rows) } catch let f as MathJS.Failure { throw GeorefError.math(f.message) }
        return affineTransformPoint(p, AffineMatrix(rows: tInv))
    }

    /// Point corresponding to `p` under the similarity transform mapping segment `seg1` onto `seg2`
    /// (JS `getSimilarPoint`).
    public static func getSimilarPoint(_ p: Point2D, _ seg1: (Point2D, Point2D), _ seg2: (Point2D, Point2D)) throws -> Point2D {
        let v1 = [seg1.1.x - seg1.0.x, seg1.1.y - seg1.0.y]
        let v2 = [p.x - seg1.0.x, p.y - seg1.0.y]
        let norm1 = mathjsNorm2(v1), norm2 = mathjsNorm2(v2)
        if Swift.abs(norm1) < 1e-10 {
            throw GeorefError.illegalArgument("The two geo-ref points are the same")
        }
        if Swift.abs(norm2) < 1e-10 {
            return seg2.0
        }
        let dot = MathJS.dot(v1, v2)
        let cross = v1[0] * v2[1] - v1[1] * v2[0]
        let norm1sq = norm1 * norm1
        let sCos = dot / norm1sq
        let sSin = cross / norm1sq
        let w = [seg2.1.x - seg2.0.x, seg2.1.y - seg2.0.y]
        return Point2D(seg2.0.x + w[0] * sCos - w[1] * sSin,
                       seg2.0.y + w[0] * sSin + w[1] * sCos)
    }

    /// mathjs `norm(v)` (p = 2) for a dense vector: `pow(Σ pow(|vi|, 2), 1/2)`, skipping zeros.
    static func mathjsNorm2(_ v: [Double]) -> Double {
        var n = 0.0
        for value in v where value != 0 {
            n = JSMath.pow(Swift.abs(value), 2) + n
        }
        return JSMath.pow(n, 1.0 / 2)
    }

    // MARK: - Triangle sets

    /// All non-degenerate triangles of control points that contain no other control point
    /// (JS `generateTrianglesFromGeorefPoints`, O(n⁴)).
    public static func generateTrianglesFromGeorefPoints(_ ctrlPts1: [Point2D], _ ctrlPts2: [Point2D]) -> [Triangle] {
        var res = [Triangle]()
        let count = ctrlPts1.count
        let epsilon = 1e-10
        guard count >= 3 else { return res }
        for a in 0..<(count - 2) {
            for b in (a + 1)..<(count - 1) {
                for c in (b + 1)..<count {
                    let (x0, y0) = (ctrlPts1[a].x, ctrlPts1[a].y)
                    let (x1, y1) = (ctrlPts1[b].x, ctrlPts1[b].y)
                    let (x2, y2) = (ctrlPts1[c].x, ctrlPts1[c].y)
                    let (u0, v0) = (ctrlPts2[a].x, ctrlPts2[a].y)
                    let (u1, v1) = (ctrlPts2[b].x, ctrlPts2[b].y)
                    let (u2, v2) = (ctrlPts2[c].x, ctrlPts2[c].y)

                    if Swift.abs((y1 - y0) * (x2 - x0) - (y2 - y0) * (x1 - x0)) < epsilon { continue }
                    if Swift.abs((v1 - v0) * (u2 - u0) - (v2 - v0) * (u1 - u0)) < epsilon { continue }

                    var inside = false
                    for i in 0..<count {
                        if i == a || i == b || i == c { continue }
                        if isPointInTriangle(Point2D(x0, y0), Point2D(x1, y1), Point2D(x2, y2), ctrlPts1[i]) {
                            inside = true
                            break
                        }
                    }
                    if inside { continue }
                    res.append(Triangle(a, b, c))
                }
            }
        }
        return res
    }

    /// Barycentric point-in-triangle test, boundary inclusive (JS `isPointInTriangle`).
    @inlinable
    public static func isPointInTriangle(_ p0: Point2D, _ p1: Point2D, _ p2: Point2D, _ p: Point2D) -> Bool {
        let dX = p.x - p2.x
        let dY = p.y - p2.y
        let dX21 = p2.x - p1.x
        let dY12 = p1.y - p2.y
        let D = dY12 * (p0.x - p2.x) + dX21 * (p0.y - p2.y)
        let s = dY12 * dX + dX21 * dY
        let t = (p2.y - p0.y) * dX + (p0.x - p2.x) * dY
        if D < 0 { return s <= 0 && t <= 0 && s + t >= D }
        return s >= 0 && t >= 0 && s + t <= D
    }

    /// Alias of `isPointInTriangle` (JS `isTriangleContainsPoint`).
    @inlinable
    public static func isTriangleContainsPoint(_ a: Point2D, _ b: Point2D, _ c: Point2D, _ p: Point2D) -> Bool {
        isPointInTriangle(a, b, c, p)
    }

    /// First triangle (in list order) containing `p`, or `nil` (JS `triangleIndexContainsPoint`).
    public static func triangleIndexContainsPoint(_ triangles: [Triangle], _ vertices: [Point2D], _ p: Point2D) -> Int? {
        for (i, tri) in triangles.enumerated()
        where isTriangleContainsPoint(vertices[tri.a], vertices[tri.b], vertices[tri.c], p) {
            return i
        }
        return nil
    }

    /// The triangle to use for transforming `p` and whether `p` is inside it
    /// (JS `georefTriangleForPoint`): the containing triangle whose centroid is nearest
    /// (preferring triangles not in `flippedIndices`), else the triangle with the nearest centroid.
    ///
    /// This is the reference O(n) implementation; `PointGeoreferencer` uses an equivalent
    /// grid-indexed version (`TriangleLocator`).
    /// - Throws: `NoTrianglesError` when `triangles` is empty.
    public static func georefTriangleForPoint(_ triangles: [Triangle], _ points: [Point2D], _ centroids: [Point2D],
                                              _ p: Point2D, crs: Crs, flippedIndices: Set<Int>? = nil) throws -> (index: Int, inside: Bool) {
        if triangles.isEmpty { throw NoTrianglesError(method: "georefTriangleForPoint", actual: points.count) }
        let distArr = centroids.enumerated().map { (index: $0.offset, distance: distance(p, $0.element, crs: crs)) }
        func contains(_ i: Int) -> Bool {
            let tri = triangles[i]
            return isTriangleContainsPoint(points[tri.a], points[tri.b], points[tri.c], p)
        }
        func isFlipped(_ i: Int) -> Bool { flippedIndices?.contains(i) ?? false }

        var nearestEntry = distArr[0]
        for e in distArr.dropFirst() where e.distance < nearestEntry.distance { nearestEntry = e }

        var flippedFallback: Int? = nil
        if contains(nearestEntry.index) {
            if !isFlipped(nearestEntry.index) { return (nearestEntry.index, true) }
            flippedFallback = nearestEntry.index
        }
        let sorted = stableSortedByDistance(distArr)
        for e in sorted {
            let idx = e.index
            if idx == nearestEntry.index { continue }
            if !contains(idx) { continue }
            if !isFlipped(idx) { return (idx, true) }
            if flippedFallback == nil { flippedFallback = idx }
        }
        if let f = flippedFallback { return (f, true) }
        return (sorted[0].index, false)
    }

    // MARK: - Orientation

    /// Triangles whose signed area changes sign between `vertices1` and `vertices2`
    /// (JS `flippedTriangleIndices`).
    public static func flippedTriangleIndices(_ triangles: [Triangle], _ vertices1: [Point2D], _ vertices2: [Point2D]) -> Set<Int> {
        var flipped = Set<Int>()
        for (i, tri) in triangles.enumerated() {
            let a1 = vertices1[tri.a], b1 = vertices1[tri.b], c1 = vertices1[tri.c]
            let a2 = vertices2[tri.a], b2 = vertices2[tri.b], c2 = vertices2[tri.c]
            let sign1 = (b1.x - a1.x) * (c1.y - a1.y) - (c1.x - a1.x) * (b1.y - a1.y)
            let sign2 = (b2.x - a2.x) * (c2.y - a2.y) - (c2.x - a2.x) * (b2.y - a2.y)
            if (sign1 > 0) != (sign2 > 0) { flipped.insert(i) }
        }
        return flipped
    }

    /// Triangles whose orientation disagrees with the majority (JS `orientationOutlierIndices`).
    /// A tie counts as "majority not flipped".
    public static func orientationOutlierIndices(_ flippedIndices: Set<Int>?, triangleCount: Int) -> Set<Int> {
        var outliers = Set<Int>()
        guard let flipped = flippedIndices, triangleCount > 0 else { return outliers }
        let majorityIsFlipped = flipped.count * 2 > triangleCount
        for i in 0..<triangleCount where flipped.contains(i) != majorityIsFlipped {
            outliers.insert(i)
        }
        return outliers
    }
}
