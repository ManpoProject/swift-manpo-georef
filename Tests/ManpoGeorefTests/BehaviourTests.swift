import XCTest
@testable import ManpoGeoref

/// Ports of the intent of the JS unit tests (`test-georeflib.js`, `test-tin-fallback-tps.js`,
/// `test-fixes.js`, `test-projection.js`) plus Swift-specific API behaviour.
final class BehaviourTests: XCTestCase {
    // MARK: fixtures from test-tin-fallback-tps.js

    private func makeGrid() throws -> PointGeoreferencer {
        var src = [Point2D](), dst = [Point2D]()
        for i in 0..<5 {
            for j in 0..<5 {
                let (fi, fj) = (Double(i), Double(j))
                src.append(Point2D(fi, fj))
                dst.append(Point2D(2 * fi + 10 + 0.05 * Foundation.sin(fi * fj), 2 * fj + 20 + 0.05 * Foundation.cos(fi + fj)))
            }
        }
        return try PointGeoreferencer(ctrlPts1: src, ctrlPts2: dst, crs1: .simple, crs2: .simple)
    }

    /// 3×3 grid whose centre is dragged far outside: the TIN image folds.
    private func makeFlipped() throws -> PointGeoreferencer {
        var src = [Point2D](), dst = [Point2D]()
        for i in 0..<3 {
            for j in 0..<3 {
                src.append(Point2D(Double(i), Double(j)))
                dst.append(Point2D(Double(i) * 10, Double(j) * 10))
            }
        }
        dst[4] = Point2D(-60, -60)
        return try PointGeoreferencer(ctrlPts1: src, ctrlPts2: dst, crs1: .simple, crs2: .simple)
    }

    /// Geographic grid → north-up pixel scan (global handedness flip).
    private func makePixel() throws -> PointGeoreferencer {
        var src = [Point2D](), dst = [Point2D]()
        for i in 0..<4 {
            for j in 0..<4 {
                src.append(Point2D(140.05 + Double(i) * 0.06, 39.65 + Double(j) * 0.06))
                dst.append(Point2D(200 + Double(i) * 500, 1600 - Double(j) * 400))
            }
        }
        return try PointGeoreferencer(ctrlPts1: src, ctrlPts2: dst)
    }

    // MARK: 1. exactness at control points (test-georeflib.js §1, §3)

    func testInterpolantsReproduceControlPoints() throws {
        let g = try makeGrid()
        for (p1, p2) in zip(g.ctrlPts1, g.ctrlPts2) {
            for r in [try g.georefTPS(p1), try g.georefAffineWithTIN(p1), try g.georefAffineWithTINFallbackTPS(p1)] {
                XCTAssertEqual(r.x, p2.x, accuracy: 1e-6)
                XCTAssertEqual(r.y, p2.y, accuracy: 1e-6)
            }
            let back = try g.georefInverseAffineWithTINFallbackTPS(try g.georefAffineWithTINFallbackTPS(p1))
            XCTAssertEqual(back.x, p1.x, accuracy: 1e-6)
            XCTAssertEqual(back.y, p1.y, accuracy: 1e-6)
            let tpsBack = try g.georefInverseTPS(try g.georefTPS(p1))
            XCTAssertEqual(tpsBack.x, p1.x, accuracy: 1e-6)
        }
    }

    func testPolynomialHigherOrderFitsNoWorse() throws {
        let g = try makeGrid()
        func rms(_ order: PolynomialOrder) throws -> Double {
            let r = try zip(g.ctrlPts1, g.ctrlPts2).map { p, q -> Double in
                let t = try g.georefPolynomial(p, order: order)
                return (t.x - q.x) * (t.x - q.x) + (t.y - q.y) * (t.y - q.y)
            }
            return (r.reduce(0, +) / Double(r.count)).squareRoot()
        }
        XCTAssertLessThanOrEqual(try rms(.second), try rms(.first) + 1e-9)
        XCTAssertLessThanOrEqual(try rms(.third), try rms(.second) + 1e-9)
    }

    // MARK: 2. TPS fallback (test-tin-fallback-tps.js §1, §3, §4)

    func testFallbackInsideKeepsTINOutsideUsesTPS() throws {
        let g = try makeGrid()
        var e = TransformExtra()
        let inside = try g.georefAffineWithTINFallbackTPS(Point2D(1.3, 2.6), extra: &e)
        XCTAssertEqual(e, TransformExtra(inside: true, flippedTriangle: false, orientationOutlier: false, usedFallbackTPS: false))
        XCTAssertEqual(inside, try g.georefAffineWithTIN(Point2D(1.3, 2.6)))

        let far = Point2D(-20, -15)
        let out = try g.georefAffineWithTINFallbackTPS(far, extra: &e)
        XCTAssertEqual(e.inside, false)
        XCTAssertEqual(e.usedFallbackTPS, true)
        XCTAssertEqual(out, try g.georefTPS(far))
        XCTAssertNotEqual(out, try g.georefAffineWithTIN(far), "TIN and TPS must disagree for the test to mean anything")

        var extras = [TransformExtra]()
        let batch = try g.georefAffineWithTINFallbackTPS([Point2D(1.3, 2.6), far, Point2D(3.5, 0.5), Point2D(10, 10)], extra: &extras)
        XCTAssertEqual(batch.count, 4)
        XCTAssertEqual(extras.map(\.inside), [true, false, true, false])
        XCTAssertEqual(extras.map(\.usedFallbackTPS), [false, true, false, true])

        let ip = try g.georefInverseAffineWithTINFallbackTPS(inside, extra: &e)
        XCTAssertEqual(e.usedFallbackTPS, false)
        XCTAssertEqual(ip.x, 1.3, accuracy: 1e-9)
        XCTAssertEqual(ip.y, 2.6, accuracy: 1e-9)
        _ = try g.georefInverseAffineWithTINFallbackTPS(Point2D(-100, -100), extra: &e)
        XCTAssertEqual(e.usedFallbackTPS, true)
    }

    func testTriangleContainsOnlySetsInside() throws {
        let g = try makeGrid()
        var extras = [TransformExtra]()
        let r = try XCTUnwrap(try g.georefAffineWithTriangleContains([Point2D(1.2, 1.7), Point2D(9, 9)], extra: &extras))
        XCTAssertEqual(r.count, 2)
        XCTAssertEqual(extras, [TransformExtra(inside: true), TransformExtra(inside: false)])
    }

    // MARK: 3. orientation (test-tin-fallback-tps.js §2, §6, §7)

    func testGlobalHandednessIsNotAnOutlier() throws {
        let g = try makePixel()
        let tris = try g.tinTriangles()
        XCTAssertEqual(try g.tinFlippedIndices().count, tris.count, "every triangle flips (y down)")
        XCTAssertTrue(try g.tinOrientationOutliers().isEmpty)
        var interior = 0
        for i in 0..<30 {
            for j in 0..<30 {
                let p = Point2D(140.05 + 0.18 * Double(i) / 29.5 + 0.001, 39.65 + 0.18 * Double(j) / 29.5 + 0.001)
                var e = TransformExtra()
                let r = try g.georefAffineWithTINFallbackTPS(p, extra: &e)
                guard e.inside == true else { continue }
                interior += 1
                XCTAssertEqual(e.flippedTriangle, true)
                XCTAssertEqual(e.orientationOutlier, false)
                XCTAssertEqual(e.usedFallbackTPS, false)
                XCTAssertEqual(r, try g.georefAffineWithTIN(p))
            }
        }
        XCTAssertGreaterThan(interior, 50)
    }

    func testFlippedTriangleKeepsAffineAndIsReported() throws {
        let g = try makeFlipped()
        XCTAssertFalse(try g.tinFlippedIndices().isEmpty)
        // a point inside a triangle incident to the dragged centre
        var hit = false
        for p in [Point2D(0.8, 0.9), Point2D(1.2, 0.9), Point2D(0.9, 1.2), Point2D(1.1, 1.3)] {
            var e = TransformExtra()
            let r = try g.georefAffineWithTINFallbackTPS(p, extra: &e)
            XCTAssertEqual(e.inside, true)
            XCTAssertEqual(e.usedFallbackTPS, false)
            XCTAssertEqual(r, try g.georefAffineWithTIN(p))
            if e.flippedTriangle == true { hit = true; XCTAssertEqual(e.orientationOutlier, true) }
        }
        XCTAssertTrue(hit, "fixture must put a probe in a flipped triangle")
    }

    func testFoldedInversePrefersUnflippedTriangles() throws {
        let g = try makeFlipped()
        let T = try g.tinTriangles(), V = g.ctrlPts2, F = try g.tinFlippedIndices()
        let C = GeometryLib.centroidsOfTriangles(T, V)
        let locator = TriangleLocator(triangles: T, vertices: V, centroids: C, crs: .simple, flipped: F)
        var decidable = 0, flippedWithout = 0
        var x = -70.0
        while x <= 25 {
            var y = -70.0
            while y <= 25 {
                let p = Point2D(x, y)
                let cover = T.indices.filter { GeometryLib.isPointInTriangle(V[T[$0].a], V[T[$0].b], V[T[$0].c], p) }
                // the indexed lookup always agrees with the reference search
                let ref = try GeometryLib.georefTriangleForPoint(T, V, C, p, crs: .simple, flippedIndices: F)
                XCTAssertEqual(locator.locate(p)?.index, ref.index)
                if cover.count >= 2 && cover.contains(where: { !F.contains($0) }) {
                    decidable += 1
                    let without = try GeometryLib.georefTriangleForPoint(T, V, C, p, crs: .simple).index
                    if F.contains(without) { flippedWithout += 1 }
                    XCTAssertFalse(F.contains(ref.index))
                    var e = TransformExtra()
                    _ = try g.georefInverseAffineWithTIN(p, extra: &e)
                    XCTAssertEqual(e.flippedTriangle, false)
                }
                y += 1.5
            }
            x += 1.5
        }
        XCTAssertGreaterThan(decidable, 100)
        XCTAssertGreaterThan(flippedWithout, 0)
    }

    // MARK: 4. GeometryLib fixes (test-fixes.js)

    func testGeometryLibFixes() throws {
        // getSimilarPoint
        let s1 = (Point2D(0, 0), Point2D(2, 0)), s2 = (Point2D(10, 10), Point2D(10, 14))
        XCTAssertEqual(try GeometryLib.getSimilarPoint(Point2D(0, 0), s1, s2), Point2D(10, 10))
        XCTAssertEqual(try GeometryLib.getSimilarPoint(Point2D(2, 0), s1, s2), Point2D(10, 14))
        XCTAssertEqual(try GeometryLib.getSimilarPoint(Point2D(1, 0), s1, s2), Point2D(10, 12))
        let rot = try GeometryLib.getSimilarPoint(Point2D(0, 1), s1, s2)
        XCTAssertEqual(rot.x, 8, accuracy: 1e-12)
        XCTAssertEqual(rot.y, 10, accuracy: 1e-12)
        XCTAssertThrowsError(try GeometryLib.getSimilarPoint(Point2D(1, 1), (Point2D(0, 0), Point2D(0, 0)), s2))
        // nearestPointOnSegment
        XCTAssertEqual(GeometryLib.nearestPointOnSegment(Point2D(5, 5), Point2D(1, 1), Point2D(1, 1)), Point2D(1, 1))
        XCTAssertEqual(GeometryLib.nearestPointOnSegment(Point2D(5, 1), Point2D(0, 0), Point2D(2, 0)), Point2D(2, 0))
        XCTAssertEqual(GeometryLib.nearestPointOnSegment(Point2D(1, 1), Point2D(0, 0), Point2D(2, 0)), Point2D(1, 0))
        // geoDistancePointToSegmentArc mid-segment branch
        let arc = GeometryLib.geoDistancePointToSegmentArc(Point2D(0.5, 0.01), Point2D(0, 0), Point2D(1, 0))
        XCTAssertTrue(arc.point.x >= 0 && arc.point.x <= 1)
        XCTAssertEqual(arc.distance, 1105.7, accuracy: 2)
        // propOfPointOnLinestring
        let l = [Point2D(0, 0), Point2D(1, 0), Point2D(2, 0)]
        for (x, expected) in [(0.0, 0.0), (0.5, 0.25), (1.0, 0.5), (1.5, 0.75), (2.0, 1.0)] {
            let seg = x < 1 ? 0 : (x == 2 ? 1 : 1)
            XCTAssertEqual(GeometryLib.propOfPointOnLinestring(Point2D(x, 0), l, segIdx: seg, crs: .simple), expected, accuracy: 1e-12)
        }
        // farthestTwoPoints
        let sq = [Point2D(0, 0), Point2D(1, 0), Point2D(1, 1), Point2D(0, 1)]
        let f = GeometryLib.farthestTwoPoints(sq, crs: .simple)
        XCTAssertEqual([f.index1, f.index2], [0, 2])
        // TIN of 4 points
        let tin = GeometryLib.generateTIN(sq)
        XCTAssertEqual(tin.trianglesLen, GeometryLib.trianglesInTIN(tin).count * 3)
        XCTAssertTrue(tin.triangles.allSatisfy { (0...3).contains($0) })
        // affine inverse round trip
        let m = try GeometryLib.affineParamsOfTriangle(sq, [Point2D(3, 4), Point2D(5, 4), Point2D(5, 7)])
        let fwd = GeometryLib.affineTransformPoint(Point2D(0.3, 0.6), m)
        let back = try GeometryLib.affineTransformInversePoint(fwd, m)
        XCTAssertEqual(back.x, 0.3, accuracy: 1e-12)
        XCTAssertEqual(back.y, 0.6, accuracy: 1e-12)
    }

    // MARK: 5. Projection (test-projection.js)

    func testUTMRoundTrips() {
        for (lon, lat, zone, north) in [(139.6917, 35.6895, 54, true), (151.2093, -33.8688, 56, false)] {
            let u = ProjectionLib.wgs84ToUTM(lon: lon, lat: lat)
            XCTAssertEqual(u.zone, zone)
            XCTAssertEqual(u.isNorthernHemisphere, north)
            let back = ProjectionLib.utmToWGS84(x: u.x, y: u.y, zone: u.zone, isNorthernHemisphere: u.isNorthernHemisphere)
            XCTAssertEqual(back.x, lon, accuracy: 1e-8)
            XCTAssertEqual(back.y, lat, accuracy: 1e-8)
        }
    }

    // MARK: 6. Swift API behaviour

    func testErrors() throws {
        XCTAssertThrowsError(try PointGeoreferencer(ctrlPts1: [Point2D(0, 0)], ctrlPts2: [])) {
            XCTAssertEqual($0 as? GeorefError, .controlPointCountMismatch(count1: 1, count2: 0))
        }
        let two = try PointGeoreferencer(ctrlPts1: [Point2D(0, 0), Point2D(1, 1)], ctrlPts2: [Point2D(0, 0), Point2D(1, 1)], crs1: .simple)
        XCTAssertThrowsError(try two.georefTPS(Point2D(0, 0))) {
            XCTAssertEqual($0 as? InsufficientControlPointsError, InsufficientControlPointsError(required: 3, actual: 2, method: "TPS"))
        }
        XCTAssertThrowsError(try two.georefAffineWithTIN(Point2D(0, 0))) { XCTAssertEqual($0 as? NoTrianglesError, NoTrianglesError(method: "TIN", actual: 2)) }
        XCTAssertThrowsError(try two.georefPolynomial(Point2D(0, 0), order: .first)) {
            XCTAssertEqual(($0 as? InsufficientControlPointsError)?.message, "Polynomial(order=1): need at least 3 control points, got 2")
        }
    }

    func testTinOnlyAndPrecompute() throws {
        let g = try makeGrid()
        let tinOnly = try PointGeoreferencer(ctrlPts1: g.ctrlPts1, ctrlPts2: g.ctrlPts2, crs1: .simple, crs2: .simple,
                                             params: GeorefParams(tinOnly: true))
        XCTAssertNil(try tinOnly.georefAffineWithTriangleContains(Point2D(1, 1)))
        XCTAssertNil(try tinOnly.georefInverseAffineWithTriangleContains([Point2D(12, 22)]))
        let eager = try PointGeoreferencer(ctrlPts1: g.ctrlPts1, ctrlPts2: g.ctrlPts2, crs1: .simple, crs2: .simple,
                                           params: GeorefParams(tinOnly: false)).precompute()
        XCTAssertEqual(try eager.georefAffineWithTIN(Point2D(1.5, 1.5)), try g.georefAffineWithTIN(Point2D(1.5, 1.5)))
    }

    func testParamsExportAndReuse() throws {
        let g = try makeGrid()
        _ = try g.georefTPS(Point2D(1, 1))
        _ = try g.georefInversePolynomial(Point2D(12, 22), order: .second)
        let data = try JSONEncoder().encode(g.params)
        let params = try JSONDecoder().decode(GeorefParams.self, from: data)
        XCTAssertNotNil(params.forward.tps)
        XCTAssertNotNil(params.inverse.poly[2])
        // Reusing the exported coefficients gives identical results without refitting.
        let h = try PointGeoreferencer(ctrlPts1: g.ctrlPts1, ctrlPts2: g.ctrlPts2, crs1: .simple, crs2: .simple, params: params)
        XCTAssertEqual(try h.georefTPS(Point2D(-3, 7)), try g.georefTPS(Point2D(-3, 7)))
        XCTAssertEqual(try h.georefInversePolynomial(Point2D(5, 5), order: .second), try g.georefInversePolynomial(Point2D(5, 5), order: .second))
    }

    func testConcurrentUseIsSafeAndDeterministic() throws {
        let g = try makePixel()
        let pts = (0..<200).map { Point2D(140.0 + Double($0) * 0.0015, 39.6 + Double($0 % 17) * 0.015) }
        let expected = try PointGeoreferencer(ctrlPts1: g.ctrlPts1, ctrlPts2: g.ctrlPts2).georefAffineWithTINFallbackTPS(pts)
        var results = [[Point2D]?](repeating: nil, count: 8)
        let lock = NSLock()
        DispatchQueue.concurrentPerform(iterations: 8) { i in
            let r = try? g.georefAffineWithTINFallbackTPS(pts)
            lock.lock(); results[i] = r; lock.unlock()
        }
        for r in results { XCTAssertEqual(r, expected) }
    }

    func testPerformanceOfSinglePointTransform() throws {
        // A realistic map: ~150 control points. Inside points use the grid index.
        var src = [Point2D](), dst = [Point2D]()
        var seed: UInt64 = 42
        func rnd() -> Double { seed = seed &* 6364136223846793005 &+ 1442695040888963407; return Double(seed >> 11) / Double(1 << 53) }
        for _ in 0..<150 {
            let lon = 139.7 + rnd() * 0.1, lat = 35.65 + rnd() * 0.08
            src.append(Point2D(lon, lat))
            dst.append(Point2D((lon - 139.7) * 40000 + rnd(), (35.73 - lat) * 50000 + rnd()))
        }
        let g = try PointGeoreferencer(ctrlPts1: src, ctrlPts2: dst).precompute()
        _ = try g.georefTPS(src[0])
        let queries = (0..<2000).map { _ in Point2D(139.7 + rnd() * 0.1, 35.65 + rnd() * 0.08) }
        let start = Date()
        _ = try g.georefAffineWithTINFallbackTPS(queries)
        let elapsed = Date().timeIntervalSince(start)
        print("[perf] 2000 points, 150 control points, fallback TPS: \(elapsed * 1000) ms")
        XCTAssertLessThan(elapsed, 5)
    }
}
