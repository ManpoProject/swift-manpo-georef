import Foundation

/// Per-point diagnostics returned by the affine transforms (the JS `extra` object).
///
/// A field is `nil` exactly where the JS object would not have that key after the call.
public struct TransformExtra: Hashable, Sendable, Codable {
    /// `true` if the point is inside a triangle of the TIN (or triangle set), `false` if it was extrapolated.
    public var inside: Bool?
    /// `true` if the triangle used flips orientation between the two CRS (signed area changes sign).
    public var flippedTriangle: Bool?
    /// `true` if the triangle used disagrees with the TIN's majority orientation — usually the
    /// fingerprint of a correspondence entered the wrong way round.
    public var orientationOutlier: Bool?
    /// `true` if TPS produced the result (TIN-with-TPS-fallback methods only).
    public var usedFallbackTPS: Bool?

    public init(inside: Bool? = nil, flippedTriangle: Bool? = nil, orientationOutlier: Bool? = nil, usedFallbackTPS: Bool? = nil) {
        self.inside = inside
        self.flippedTriangle = flippedTriangle
        self.orientationOutlier = orientationOutlier
        self.usedFallbackTPS = usedFallbackTPS
    }
}

/// Fitted coefficients of a TPS or polynomial transform (JS `{ x: [...], y: [...] }`).
public struct TransformCoefficients: Hashable, Sendable, Codable {
    public var x: [Double]
    public var y: [Double]
    public init(x: [Double], y: [Double]) { self.x = x; self.y = y }
}

/// Precomputed / cached parameters (JS `params`). Pass a previously exported value to the
/// initializer to skip refitting TPS or polynomial coefficients.
public struct GeorefParams: Hashable, Sendable, Codable {
    public struct Direction: Hashable, Sendable, Codable {
        /// Polynomial coefficients keyed by order (1, 2, 3).
        public var poly: [Int: TransformCoefficients] = [:]
        public var tps: TransformCoefficients? = nil
        public init(poly: [Int: TransformCoefficients] = [:], tps: TransformCoefficients? = nil) {
            self.poly = poly
            self.tps = tps
        }
    }

    public var forward = Direction()
    public var inverse = Direction()
    /// JS `params.tinOnly`: `true` disables the triangle-contains methods (they return `nil`);
    /// `false` additionally makes `precompute()` build the triangle-contains sets.
    public var tinOnly: Bool? = nil

    public init(forward: Direction = Direction(), inverse: Direction = Direction(), tinOnly: Bool? = nil) {
        self.forward = forward
        self.inverse = inverse
        self.tinOnly = tinOnly
    }
}

/// Georeferences points between two coordinate systems from paired control points
/// (JS `PointGeoreferencer`).
///
/// `ctrlPts1[i]` (in `crs1`, by default geographic `[lon, lat]`) corresponds to `ctrlPts2[i]`
/// (in `crs2`, by default pixel `[x, y]`). "Forward" methods map CRS1 → CRS2, "inverse"
/// methods CRS2 → CRS1.
///
/// All heavy structures (TIN, affine parameters, TPS and polynomial coefficients) are built
/// lazily on first use, as in JS; call `precompute()` to build the TINs up front. Instances are
/// thread-safe: lazy initialisation is serialised by a lock, and transforms only read.
public final class PointGeoreferencer: @unchecked Sendable {
    public let ctrlPts1: [Point2D]
    public let ctrlPts2: [Point2D]
    public let crs1: Crs
    public let crs2: Crs

    private let lock = NSLock()
    private var _params: GeorefParams

    // Forward TIN (CRS1 → CRS2)
    private var forwardTIN: TINData?
    // Inverse TIN (CRS2 → CRS1), sharing the forward topology
    private var inverseTIN: TINData?
    // Triangle-contains sets
    private var forwardTriangles: TriangleSetData?
    private var inverseTriangles: TriangleSetData?

    struct TINData {
        let delaunator: Delaunator?
        let vertices: [Point2D]
        let triangles: [Triangle]
        let centroids: [Point2D]
        let affineParams: [AffineMatrix]
        let flipped: Set<Int>
        let outliers: Set<Int>
        let locator: TriangleLocator
    }

    struct TriangleSetData {
        let triangles: [Triangle]
        let centroids: [Point2D]
        let affineParams: [AffineMatrix]
        let locator: TriangleLocator
    }

    /// - Parameters:
    ///   - ctrlPts1: control points in CRS1.
    ///   - ctrlPts2: corresponding control points in CRS2 (same count).
    ///   - crs1: CRS of `ctrlPts1` (default `.geographic`).
    ///   - crs2: CRS of `ctrlPts2` (default `.simple`).
    ///   - params: optional precomputed coefficients / `tinOnly` flag.
    /// - Throws: `GeorefError.controlPointCountMismatch` if the arrays differ in length.
    public init(ctrlPts1: [Point2D], ctrlPts2: [Point2D], crs1: Crs = .geographic, crs2: Crs = .simple,
                params: GeorefParams? = nil) throws {
        guard ctrlPts1.count == ctrlPts2.count else {
            throw GeorefError.controlPointCountMismatch(count1: ctrlPts1.count, count2: ctrlPts2.count)
        }
        self.ctrlPts1 = ctrlPts1
        self.ctrlPts2 = ctrlPts2
        self.crs1 = crs1
        self.crs2 = crs2
        self._params = params ?? GeorefParams()
    }

    /// Current parameters, including every coefficient set fitted so far (JS `this.params`).
    public var params: GeorefParams {
        lock.lock(); defer { lock.unlock() }
        return _params
    }

    /// Builds the forward and inverse TINs now (and the triangle-contains sets when
    /// `params.tinOnly == false`), so the first transform call is fast (JS `precompute()`).
    @discardableResult
    public func precompute() throws -> PointGeoreferencer {
        _ = try forwardTINData()
        _ = try inverseTINData()
        if _params.tinOnly == false {
            _ = try forwardTriangleData()
            _ = try inverseTriangleData()
        }
        return self
    }

    // MARK: - Lazy structures

    private func forwardTINData() throws -> TINData {
        lock.lock(); defer { lock.unlock() }
        if let t = forwardTIN { return t }
        let tin = GeometryLib.generateTIN(ctrlPts1)
        let vertices = GeometryLib.pointsInTIN(tin)
        let triangles = GeometryLib.trianglesInTIN(tin)
        let centroids = GeometryLib.centroidsOfTriangles(triangles, vertices)
        let affine = try GeometryLib.affineParamsOfTIN(tin, ctrlPts2)
        let flipped = GeometryLib.flippedTriangleIndices(triangles, vertices, ctrlPts2)
        let outliers = GeometryLib.orientationOutlierIndices(flipped, triangleCount: triangles.count)
        // The forward search never passes the flipped set (triangles cannot overlap in the
        // space they were triangulated in).
        let locator = TriangleLocator(triangles: triangles, vertices: vertices, centroids: centroids, crs: crs1, flipped: nil)
        let data = TINData(delaunator: tin, vertices: vertices, triangles: triangles, centroids: centroids,
                           affineParams: affine, flipped: flipped, outliers: outliers, locator: locator)
        forwardTIN = data
        return data
    }

    /// The inverse TIN reuses the forward triangle connectivity (built on `ctrlPts1`), so a
    /// point mapped forward through triangle A maps back through the same triangle A.
    private func inverseTINData() throws -> TINData {
        let fwd = try forwardTINData()
        lock.lock(); defer { lock.unlock() }
        if let t = inverseTIN { return t }
        let centroids = GeometryLib.centroidsOfTriangles(fwd.triangles, ctrlPts2)
        let affine = try GeometryLib.affineParamsOfTriangles(fwd.triangles, ctrlPts2, ctrlPts1)
        // The inverse search runs over the TIN's image, which can fold: prefer unflipped triangles.
        let locator = TriangleLocator(triangles: fwd.triangles, vertices: ctrlPts2, centroids: centroids, crs: crs2, flipped: fwd.flipped)
        let data = TINData(delaunator: fwd.delaunator, vertices: ctrlPts2, triangles: fwd.triangles, centroids: centroids,
                           affineParams: affine, flipped: fwd.flipped, outliers: fwd.outliers, locator: locator)
        inverseTIN = data
        return data
    }

    private func forwardTriangleData() throws -> TriangleSetData {
        lock.lock(); defer { lock.unlock() }
        if let t = forwardTriangles { return t }
        let tris = GeometryLib.generateTrianglesFromGeorefPoints(ctrlPts1, ctrlPts2)
        let centroids = GeometryLib.centroidsOfTriangles(tris, ctrlPts1)
        let affine = try GeometryLib.affineParamsOfTriangles(tris, ctrlPts1, ctrlPts2)
        let locator = TriangleLocator(triangles: tris, vertices: ctrlPts1, centroids: centroids, crs: crs1, flipped: nil)
        let data = TriangleSetData(triangles: tris, centroids: centroids, affineParams: affine, locator: locator)
        forwardTriangles = data
        return data
    }

    private func inverseTriangleData() throws -> TriangleSetData {
        lock.lock(); defer { lock.unlock() }
        if let t = inverseTriangles { return t }
        let tris = GeometryLib.generateTrianglesFromGeorefPoints(ctrlPts2, ctrlPts1)
        let centroids = GeometryLib.centroidsOfTriangles(tris, ctrlPts2)
        let affine = try GeometryLib.affineParamsOfTriangles(tris, ctrlPts2, ctrlPts1)
        let locator = TriangleLocator(triangles: tris, vertices: ctrlPts2, centroids: centroids, crs: crs2, flipped: nil)
        let data = TriangleSetData(triangles: tris, centroids: centroids, affineParams: affine, locator: locator)
        inverseTriangles = data
        return data
    }

    // MARK: - Introspection (JS georefTIN1Triangles etc.)

    /// Triangles of the forward TIN as vertex-index triples (JS `georefTIN1Triangles`); the
    /// inverse TIN uses the same list.
    public func tinTriangles() throws -> [Triangle] { try forwardTINData().triangles }
    /// Forward affine matrices per triangle (JS `tin1AffineParams`).
    public func tinForwardAffineParams() throws -> [AffineMatrix] { try forwardTINData().affineParams }
    /// Inverse affine matrices per triangle (JS `tin2AffineParams`).
    public func tinInverseAffineParams() throws -> [AffineMatrix] { try inverseTINData().affineParams }
    /// Triangles whose mapping flips orientation (JS `georefTIN1FlippedIndices`).
    public func tinFlippedIndices() throws -> Set<Int> { try forwardTINData().flipped }
    /// Minority-orientation triangles (JS `georefTIN1OrientationOutliers`).
    public func tinOrientationOutliers() throws -> Set<Int> { try forwardTINData().outliers }
    /// The forward Delaunay triangulation (JS `georefTIN1`).
    public func tin() throws -> Delaunator? { try forwardTINData().delaunator }
    /// Triangle-contains set in CRS1 (JS `georefTriangles1`).
    public func forwardContainsTriangles() throws -> [Triangle] { try forwardTriangleData().triangles }
    /// Triangle-contains set in CRS2 (JS `georefTriangles2`).
    public func inverseContainsTriangles() throws -> [Triangle] { try inverseTriangleData().triangles }

    // MARK: - Polynomial

    /// Polynomial transform CRS1 → CRS2 (JS `georefPolynomial(coords, order)`).
    /// - Throws: `InsufficientControlPointsError`, `SingularMatrixError`.
    public func georefPolynomial(_ p: Point2D, order: PolynomialOrder) throws -> Point2D {
        PointGeoreferencer.applyPolynomial(p, order: order, coeffs: try polynomialCoefficients(order: order, inverse: false))
    }

    public func georefPolynomial(_ pts: [Point2D], order: PolynomialOrder) throws -> [Point2D] {
        let c = try polynomialCoefficients(order: order, inverse: false)
        return pts.map { PointGeoreferencer.applyPolynomial($0, order: order, coeffs: c) }
    }

    /// Polynomial transform CRS2 → CRS1 (JS `georefInversePolynomial(coords, order)`).
    public func georefInversePolynomial(_ p: Point2D, order: PolynomialOrder) throws -> Point2D {
        PointGeoreferencer.applyPolynomial(p, order: order, coeffs: try polynomialCoefficients(order: order, inverse: true))
    }

    public func georefInversePolynomial(_ pts: [Point2D], order: PolynomialOrder) throws -> [Point2D] {
        let c = try polynomialCoefficients(order: order, inverse: true)
        return pts.map { PointGeoreferencer.applyPolynomial($0, order: order, coeffs: c) }
    }

    /// Fitted (or supplied) polynomial coefficients, fitting them on demand.
    public func polynomialCoefficients(order: PolynomialOrder, inverse: Bool) throws -> TransformCoefficients {
        lock.lock(); defer { lock.unlock() }
        if let c = inverse ? _params.inverse.poly[order.rawValue] : _params.forward.poly[order.rawValue] { return c }
        let c = inverse
            ? try PointGeoreferencer.calculatePolynomialCoefficients(ctrlPts2, ctrlPts1, order: order)
            : try PointGeoreferencer.calculatePolynomialCoefficients(ctrlPts1, ctrlPts2, order: order)
        if inverse { _params.inverse.poly[order.rawValue] = c } else { _params.forward.poly[order.rawValue] = c }
        return c
    }

    @inline(__always)
    static func polynomialTerms(_ x: Double, _ y: Double, order: PolynomialOrder) -> [Double] {
        switch order {
        case .first: return [1, x, y]
        case .second: return [1, x, y, x * y, x * x, y * y]
        case .third: return [1, x, y, x * y, x * x, y * y, x * x * y, x * y * y, x * x * x, y * y * y]
        }
    }

    static func calculatePolynomialCoefficients(_ sourcePoints: [Point2D], _ targetPoints: [Point2D],
                                                order: PolynomialOrder) throws -> TransformCoefficients {
        let n = sourcePoints.count
        let method = "Polynomial(order=\(order.rawValue))"
        if n < order.requiredPoints {
            throw InsufficientControlPointsError(required: order.requiredPoints, actual: n, method: method)
        }
        let A = sourcePoints.map { polynomialTerms($0.x, $0.y, order: order) }
        let bx = targetPoints.map(\.x)
        let by = targetPoints.map(\.y)
        let AT = MathJS.transpose(A)
        let ATA = MathJS.multiply(AT, A)
        let ATbx = MathJS.multiply(AT, bx)
        let ATby = MathJS.multiply(AT, by)
        let lupATA = MathJS.lup(ATA)
        do {
            return TransformCoefficients(x: try MathJS.lusolve(lupATA, ATbx), y: try MathJS.lusolve(lupATA, ATby))
        } catch let f as MathJS.Failure {
            throw SingularMatrixError(method: method, cause: f.message)
        }
    }

    static func applyPolynomial(_ p: Point2D, order: PolynomialOrder, coeffs: TransformCoefficients) -> Point2D {
        let vec = polynomialTerms(p.x, p.y, order: order)
        return Point2D(MathJS.dot(coeffs.x, vec), MathJS.dot(coeffs.y, vec))
    }

    // MARK: - TPS

    /// Thin plate spline CRS1 → CRS2 (JS `georefTPS`).
    /// - Throws: `InsufficientControlPointsError` (< 3 points), `SingularMatrixError`.
    public func georefTPS(_ p: Point2D) throws -> Point2D {
        PointGeoreferencer.applyTPS(p, coeffs: try tpsCoefficients(inverse: false), refPoints: ctrlPts1)
    }

    public func georefTPS(_ pts: [Point2D]) throws -> [Point2D] {
        let c = try tpsCoefficients(inverse: false)
        return pts.map { PointGeoreferencer.applyTPS($0, coeffs: c, refPoints: ctrlPts1) }
    }

    /// Thin plate spline CRS2 → CRS1 (JS `georefInverseTPS`).
    public func georefInverseTPS(_ p: Point2D) throws -> Point2D {
        PointGeoreferencer.applyTPS(p, coeffs: try tpsCoefficients(inverse: true), refPoints: ctrlPts2)
    }

    public func georefInverseTPS(_ pts: [Point2D]) throws -> [Point2D] {
        let c = try tpsCoefficients(inverse: true)
        return pts.map { PointGeoreferencer.applyTPS($0, coeffs: c, refPoints: ctrlPts2) }
    }

    /// Fitted (or supplied) TPS coefficients: `n` kernel weights followed by 3 affine terms per axis.
    public func tpsCoefficients(inverse: Bool) throws -> TransformCoefficients {
        lock.lock(); defer { lock.unlock() }
        if let c = inverse ? _params.inverse.tps : _params.forward.tps { return c }
        let c = inverse
            ? try PointGeoreferencer.calculateTPSCoefficients(ctrlPts2, ctrlPts1)
            : try PointGeoreferencer.calculateTPSCoefficients(ctrlPts1, ctrlPts2)
        if inverse { _params.inverse.tps = c } else { _params.forward.tps = c }
        return c
    }

    static func makeTPSKernelMatrix(_ points: [Point2D]) -> [[Double]] {
        let n = points.count
        var K = [[Double]](repeating: [Double](repeating: 0, count: n), count: n)
        for i in 0..<n {
            for j in i..<n {
                if i == j { continue }
                let dx = points[i].x - points[j].x, dy = points[i].y - points[j].y
                let rSq = dx * dx + dy * dy
                let val = rSq > 0 ? rSq * JSMath.log(rSq) : 0
                K[i][j] = val
                K[j][i] = val
            }
        }
        return K
    }

    static func calculateTPSCoefficients(_ sourcePoints: [Point2D], _ targetPoints: [Point2D]) throws -> TransformCoefficients {
        let n = sourcePoints.count
        if n < 3 { throw InsufficientControlPointsError(required: 3, actual: n, method: "TPS") }
        let P = sourcePoints.map { [1, $0.x, $0.y] }
        let K = makeTPSKernelMatrix(sourcePoints)
        var M = [[Double]]()
        M.reserveCapacity(n + 3)
        for i in 0..<n { M.append(K[i] + P[i]) }
        for row in MathJS.transpose(P) { M.append(row + [0, 0, 0]) }
        let yx = targetPoints.map(\.x) + [0, 0, 0]
        let yy = targetPoints.map(\.y) + [0, 0, 0]
        let lupM = MathJS.lup(M)
        do {
            return TransformCoefficients(x: try MathJS.lusolve(lupM, yx), y: try MathJS.lusolve(lupM, yy))
        } catch let f as MathJS.Failure {
            throw SingularMatrixError(method: "TPS", cause: f.message)
        }
    }

    static func applyTPS(_ p: Point2D, coeffs: TransformCoefficients, refPoints: [Point2D]) -> Point2D {
        let x = p.x, y = p.y
        let n = refPoints.count
        let wx = coeffs.x, wy = coeffs.y
        var sumX = wx[n] + wx[n + 1] * x + wx[n + 2] * y
        var sumY = wy[n] + wy[n + 1] * x + wy[n + 2] * y
        for i in 0..<n {
            let dx = x - refPoints[i].x, dy = y - refPoints[i].y
            let rSq = dx * dx + dy * dy
            if rSq > 0 {
                let kernelVal = rSq * JSMath.log(rSq)
                sumX += wx[i] * kernelVal
                sumY += wy[i] * kernelVal
            }
        }
        return Point2D(sumX, sumY)
    }

    // MARK: - Affine with triangle-contains

    /// Affine transform CRS1 → CRS2 using the "triangle contains" triangle set
    /// (JS `georefAffineWithTriangleContains`). Returns `nil` when `params.tinOnly == true`.
    public func georefAffineWithTriangleContains(_ p: Point2D) throws -> Point2D? {
        var e = TransformExtra()
        return try georefAffineWithTriangleContains(p, extra: &e)
    }

    public func georefAffineWithTriangleContains(_ p: Point2D, extra: inout TransformExtra) throws -> Point2D? {
        if _params.tinOnly == true { return nil }
        return try triangleContainsTransform(p, data: try forwardTriangleData(), extra: &extra)
    }

    public func georefAffineWithTriangleContains(_ pts: [Point2D]) throws -> [Point2D]? {
        var e = [TransformExtra]()
        return try georefAffineWithTriangleContains(pts, extra: &e)
    }

    public func georefAffineWithTriangleContains(_ pts: [Point2D], extra: inout [TransformExtra]) throws -> [Point2D]? {
        if _params.tinOnly == true { return nil }
        let data = try forwardTriangleData()
        return try batch(pts, extra: &extra) { p, e in try triangleContainsTransform(p, data: data, extra: &e) }
    }

    /// Affine transform CRS2 → CRS1 using the "triangle contains" triangle set
    /// (JS `georefInverseAffineWithTriangleContains`). Returns `nil` when `params.tinOnly == true`.
    public func georefInverseAffineWithTriangleContains(_ p: Point2D) throws -> Point2D? {
        var e = TransformExtra()
        return try georefInverseAffineWithTriangleContains(p, extra: &e)
    }

    public func georefInverseAffineWithTriangleContains(_ p: Point2D, extra: inout TransformExtra) throws -> Point2D? {
        if _params.tinOnly == true { return nil }
        return try triangleContainsTransform(p, data: try inverseTriangleData(), extra: &extra)
    }

    public func georefInverseAffineWithTriangleContains(_ pts: [Point2D]) throws -> [Point2D]? {
        var e = [TransformExtra]()
        return try georefInverseAffineWithTriangleContains(pts, extra: &e)
    }

    public func georefInverseAffineWithTriangleContains(_ pts: [Point2D], extra: inout [TransformExtra]) throws -> [Point2D]? {
        if _params.tinOnly == true { return nil }
        let data = try inverseTriangleData()
        return try batch(pts, extra: &extra) { p, e in try triangleContainsTransform(p, data: data, extra: &e) }
    }

    private func triangleContainsTransform(_ p: Point2D, data: TriangleSetData, extra: inout TransformExtra) throws -> Point2D {
        guard let (idx, inside) = data.locator.locate(p) else { throw GeorefError.noTriangles }
        extra.inside = inside
        return GeometryLib.affineTransformPoint(p, data.affineParams[idx])
    }

    // MARK: - Affine TIN

    /// Affine transform CRS1 → CRS2 on the Delaunay TIN (JS `georefAffineWithTIN`). Outside the
    /// hull the affine frame of the triangle with the nearest centroid is extrapolated.
    /// - Throws: `GeorefError.noTriangles` if the control points have no triangulation.
    public func georefAffineWithTIN(_ p: Point2D) throws -> Point2D {
        var e = TransformExtra()
        return try georefAffineWithTIN(p, extra: &e)
    }

    /// As `georefAffineWithTIN(_:)`, also reporting `inside`, `flippedTriangle` and `orientationOutlier`.
    public func georefAffineWithTIN(_ p: Point2D, extra: inout TransformExtra) throws -> Point2D {
        try tinTransform(p, data: try forwardTINData(), extra: &extra)
    }

    public func georefAffineWithTIN(_ pts: [Point2D]) throws -> [Point2D] {
        var e = [TransformExtra]()
        return try georefAffineWithTIN(pts, extra: &e)
    }

    public func georefAffineWithTIN(_ pts: [Point2D], extra: inout [TransformExtra]) throws -> [Point2D] {
        let data = try forwardTINData()
        return try batch(pts, extra: &extra) { p, e in try tinTransform(p, data: data, extra: &e) }
    }

    /// Affine transform CRS2 → CRS1 on the TIN (JS `georefInverseAffineWithTIN`). Where the TIN's
    /// image folds, a containing triangle that preserves orientation is preferred.
    public func georefInverseAffineWithTIN(_ p: Point2D) throws -> Point2D {
        var e = TransformExtra()
        return try georefInverseAffineWithTIN(p, extra: &e)
    }

    public func georefInverseAffineWithTIN(_ p: Point2D, extra: inout TransformExtra) throws -> Point2D {
        try tinTransform(p, data: try inverseTINData(), extra: &extra)
    }

    public func georefInverseAffineWithTIN(_ pts: [Point2D]) throws -> [Point2D] {
        var e = [TransformExtra]()
        return try georefInverseAffineWithTIN(pts, extra: &e)
    }

    public func georefInverseAffineWithTIN(_ pts: [Point2D], extra: inout [TransformExtra]) throws -> [Point2D] {
        let data = try inverseTINData()
        return try batch(pts, extra: &extra) { p, e in try tinTransform(p, data: data, extra: &e) }
    }

    private func tinTransform(_ p: Point2D, data: TINData, extra: inout TransformExtra) throws -> Point2D {
        guard let (idx, inside) = data.locator.locate(p) else { throw GeorefError.noTriangles }
        extra.inside = inside
        extra.flippedTriangle = inside && data.flipped.contains(idx)
        extra.orientationOutlier = inside && data.outliers.contains(idx)
        return GeometryLib.affineTransformPoint(p, data.affineParams[idx])
    }

    // MARK: - Affine TIN with TPS fallback

    /// Affine TIN inside the hull, thin plate spline outside it
    /// (JS `georefAffineWithTINFallbackTPS`). Orientation plays no part in the decision; it is
    /// reported through `extra.orientationOutlier`.
    /// - Throws: `InsufficientControlPointsError` / `SingularMatrixError` if TPS is needed and cannot be fitted.
    public func georefAffineWithTINFallbackTPS(_ p: Point2D) throws -> Point2D {
        var e = TransformExtra()
        return try georefAffineWithTINFallbackTPS(p, extra: &e)
    }

    public func georefAffineWithTINFallbackTPS(_ p: Point2D, extra: inout TransformExtra) throws -> Point2D {
        try fallbackTransform(p, data: try forwardTINData(), inverse: false, extra: &extra)
    }

    public func georefAffineWithTINFallbackTPS(_ pts: [Point2D]) throws -> [Point2D] {
        var e = [TransformExtra]()
        return try georefAffineWithTINFallbackTPS(pts, extra: &e)
    }

    public func georefAffineWithTINFallbackTPS(_ pts: [Point2D], extra: inout [TransformExtra]) throws -> [Point2D] {
        let data = try forwardTINData()
        return try batch(pts, extra: &extra) { p, e in try fallbackTransform(p, data: data, inverse: false, extra: &e) }
    }

    /// Inverse counterpart of `georefAffineWithTINFallbackTPS` (JS `georefInverseAffineWithTINFallbackTPS`).
    public func georefInverseAffineWithTINFallbackTPS(_ p: Point2D) throws -> Point2D {
        var e = TransformExtra()
        return try georefInverseAffineWithTINFallbackTPS(p, extra: &e)
    }

    public func georefInverseAffineWithTINFallbackTPS(_ p: Point2D, extra: inout TransformExtra) throws -> Point2D {
        try fallbackTransform(p, data: try inverseTINData(), inverse: true, extra: &extra)
    }

    public func georefInverseAffineWithTINFallbackTPS(_ pts: [Point2D]) throws -> [Point2D] {
        var e = [TransformExtra]()
        return try georefInverseAffineWithTINFallbackTPS(pts, extra: &e)
    }

    public func georefInverseAffineWithTINFallbackTPS(_ pts: [Point2D], extra: inout [TransformExtra]) throws -> [Point2D] {
        let data = try inverseTINData()
        return try batch(pts, extra: &extra) { p, e in try fallbackTransform(p, data: data, inverse: true, extra: &e) }
    }

    private func fallbackTransform(_ p: Point2D, data: TINData, inverse: Bool, extra: inout TransformExtra) throws -> Point2D {
        // Containment only: when the point is outside, JS computes the nearest triangle and then
        // discards it, so that (costly, geodesic in geographic CRS) scan is skipped here.
        guard let (idx, inside) = data.locator.locate(p, needNearestWhenOutside: false) else { throw GeorefError.noTriangles }
        extra.inside = inside
        extra.flippedTriangle = inside && data.flipped.contains(idx)
        extra.orientationOutlier = inside && data.outliers.contains(idx)
        if !inside {
            extra.usedFallbackTPS = true
            return inverse ? try georefInverseTPS(p) : try georefTPS(p)
        }
        extra.usedFallbackTPS = false
        return GeometryLib.affineTransformPoint(p, data.affineParams[idx])
    }

    // MARK: - Batch helper (JS `_batchOrSingle`)

    private func batch(_ pts: [Point2D], extra: inout [TransformExtra],
                       _ fn: (Point2D, inout TransformExtra) throws -> Point2D) throws -> [Point2D] {
        var results = [Point2D]()
        results.reserveCapacity(pts.count)
        var extras = [TransformExtra]()
        extras.reserveCapacity(pts.count)
        for p in pts {
            var e = TransformExtra()
            results.append(try fn(p, &e))
            extras.append(e)
        }
        extra = extras
        return results
    }
}
