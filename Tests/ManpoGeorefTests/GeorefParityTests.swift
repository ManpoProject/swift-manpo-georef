import XCTest
@testable import ManpoGeoref

/// Golden tests: every `PointGeoreferencer` method, forward and inverse, against the output of
/// the reference JS library (`Tools/generate-fixtures/generate.mjs` → `Fixtures/georef.json`).
/// Tolerance: bit-identical results (see `Parity`).
final class GeorefParityTests: XCTestCase {
    private func crs(_ v: JSONValue) -> Crs { v.string == "Geographic" ? .geographic : .simple }

    private func makeGeoref(_ d: JSONValue) throws -> PointGeoreferencer {
        try PointGeoreferencer(ctrlPts1: d["ctrlPts1"]!.points, ctrlPts2: d["ctrlPts2"]!.points,
                               crs1: crs(d["crs1"]!), crs2: crs(d["crs2"]!))
    }

    func testDatasetStructure() throws {
        var parity = Parity()
        for d in Fixtures.georef["datasets"]!.array {
            let name = d["name"]!.string
            let g = try makeGeoref(d)
            let s = d["structure"]!
            if let tinError = s["tinError"] {
                XCTAssertThrowsError(try g.tinTriangles()) { assertSameError($0, tinError, "\(name): forward TIN") }
                continue
            }
            let tin = try XCTUnwrap(try g.tin())
            XCTAssertEqual(tin.triangles, s["triangles"]!.array.flatMap(\.ints), "\(name): triangles")
            XCTAssertEqual(tin.halfedges, s["halfedges"]!.ints, "\(name): halfedges")
            XCTAssertEqual(tin.hull, s["hull"]!.ints, "\(name): hull")
            XCTAssertEqual(try g.tinTriangles(), s["triangles"]!.triangles, "\(name): triangle list")
            XCTAssertEqual(try g.tinFlippedIndices(), Set(s["flipped"]!.ints), "\(name): flipped")
            XCTAssertEqual(try g.tinOrientationOutliers(), Set(s["outliers"]!.ints), "\(name): outliers")
            var affine = [("forwardAffine", try g.tinForwardAffineParams())]
            if let e = s["inverseTinError"] {
                XCTAssertThrowsError(try g.tinInverseAffineParams()) { assertSameError($0, e, "\(name): inverse TIN") }
            } else {
                affine.append(("inverseAffine", try g.tinInverseAffineParams()))
            }
            for (label, actual) in affine {
                let expected = s[label]!.array
                XCTAssertEqual(actual.count, expected.count, "\(name): \(label) count")
                for (i, (a, e)) in zip(actual, expected).enumerated() {
                    for r in 0..<3 { parity.check(a.rows[r], e[r].doubles, "\(name) \(label)[\(i)] row \(r)") }
                }
            }
            if let t1 = s["containsTriangles1"] {
                XCTAssertEqual(try g.forwardContainsTriangles(), t1.triangles, "\(name): contains triangles 1")
                XCTAssertEqual(try g.inverseContainsTriangles(), s["containsTriangles2"]!.triangles, "\(name): contains triangles 2")
            }
            for dir in ["forward", "inverse"] {
                let inverse = dir == "inverse"
                checkCoefficients(s["\(dir)TPS"]!, "\(name) \(dir)TPS", &parity) { try g.tpsCoefficients(inverse: inverse) }
                for order in PolynomialOrder.allCases {
                    checkCoefficients(s["\(dir)Poly\(order.rawValue)"]!, "\(name) \(dir)Poly\(order.rawValue)", &parity) {
                        try g.polynomialCoefficients(order: order, inverse: inverse)
                    }
                }
            }
        }
        parity.report("structure (affine params, TPS and polynomial coefficients)")
        XCTAssertEqual(parity.mismatches, 0)
    }

    private func checkCoefficients(_ expected: JSONValue, _ what: String, _ parity: inout Parity,
                                   _ fn: () throws -> TransformCoefficients) {
        do {
            let c = try fn()
            guard let r = expected["r"] else {
                return XCTFail("\(what): JS threw \(expected["error"]!), Swift returned coefficients")
            }
            parity.check(c.x, r["x"]!.doubles, "\(what).x")
            parity.check(c.y, r["y"]!.doubles, "\(what).y")
            XCTAssertEqual(c.center == nil, r["center"] == nil, "\(what): center presence")
            if let center = r["center"], let scale = r["scale"] {
                parity.check(c.center ?? [], center.doubles, "\(what).center")
                parity.check(c.scale ?? [], scale.doubles, "\(what).scale")
            }
        } catch {
            guard let e = expected["error"] else { return XCTFail("\(what): Swift threw \(error), JS did not") }
            assertSameError(error, e, what)
        }
    }

    func testAllMethodsAgainstJS() throws {
        var parity = Parity()
        var extrasCompared = 0
        var errorsCompared = 0
        for d in Fixtures.georef["datasets"]!.array {
            let name = d["name"]!.string
            let fq = d["forwardQueries"]!.points, iq = d["inverseQueries"]!.points
            guard case let .object(results) = d["results"]! else { return XCTFail("results") }
            for method in results.keys.sorted() {
                let rows = results[method]!.array
                let g = try makeGeoref(d) // fresh instance per method, like the generator
                let inverse = method.contains("Inverse")
                let queries = inverse ? iq : fq
                XCTAssertEqual(rows.count, queries.count, "\(name) \(method): row count")
                for (i, (p, row)) in zip(queries, rows).enumerated() {
                    let what = "\(name) \(method) #\(i) \(p)"
                    var extra = TransformExtra()
                    do {
                        let r = try call(method, g, p, &extra)
                        guard let expectedR = row["r"] else {
                            XCTFail("\(what): JS threw \(row["error"]!), Swift returned \(String(describing: r))")
                            continue
                        }
                        if expectedR.isNull {
                            XCTAssertNil(r, "\(what): JS returned null")
                        } else if let r {
                            parity.check(r, expectedR.point, what)
                        } else {
                            XCTFail("\(what): Swift returned nil")
                        }
                        if let e = row["e"] {
                            extrasCompared += 1
                            XCTAssertEqual(extra.inside, e["inside"]?.optBool, "\(what): inside")
                            XCTAssertEqual(extra.flippedTriangle, e["flippedTriangle"]?.optBool, "\(what): flippedTriangle")
                            XCTAssertEqual(extra.orientationOutlier, e["orientationOutlier"]?.optBool, "\(what): orientationOutlier")
                            XCTAssertEqual(extra.usedFallbackTPS, e["usedFallbackTPS"]?.optBool, "\(what): usedFallbackTPS")
                        }
                    } catch {
                        guard let e = row["error"] else {
                            XCTFail("\(what): Swift threw \(error), JS returned \(row)")
                            continue
                        }
                        errorsCompared += 1
                        assertSameError(error, e, what)
                    }
                }
            }
        }
        parity.report("transforms (all methods, all datasets); \(extrasCompared) extra objects, \(errorsCompared) errors")
        XCTAssertEqual(parity.mismatches, 0)
        XCTAssertGreaterThan(parity.compared, 20000)
    }

    private func call(_ method: String, _ g: PointGeoreferencer, _ p: Point2D, _ e: inout TransformExtra) throws -> Point2D? {
        switch method {
        case "georefAffineWithTIN": return try g.georefAffineWithTIN(p, extra: &e)
        case "georefInverseAffineWithTIN": return try g.georefInverseAffineWithTIN(p, extra: &e)
        case "georefAffineWithTINFallbackTPS": return try g.georefAffineWithTINFallbackTPS(p, extra: &e)
        case "georefInverseAffineWithTINFallbackTPS": return try g.georefInverseAffineWithTINFallbackTPS(p, extra: &e)
        case "georefAffineWithTriangleContains": return try g.georefAffineWithTriangleContains(p, extra: &e)
        case "georefInverseAffineWithTriangleContains": return try g.georefInverseAffineWithTriangleContains(p, extra: &e)
        case "georefTPS": return try g.georefTPS(p)
        case "georefInverseTPS": return try g.georefInverseTPS(p)
        default:
            if method.hasPrefix("georefPolynomial") || method.hasPrefix("georefInversePolynomial"),
               let order = PolynomialOrder(rawValue: Int(String(method.last!))!) {
                return method.hasPrefix("georefInverse")
                    ? try g.georefInversePolynomial(p, order: order)
                    : try g.georefPolynomial(p, order: order)
            }
            XCTFail("unknown method \(method)")
            return nil
        }
    }

    /// Batch calls must equal per-point calls, with `extra` arrays parallel to the input (JS `_batchOrSingle`).
    func testBatchMatchesSinglePoint() throws {
        for d in Fixtures.georef["datasets"]!.array
        where (d["structure"]!["triangles"]?.array.count ?? 0) > 0 && d["structure"]!["inverseTinError"] == nil {
            let name = d["name"]!.string
            let g = try makeGeoref(d)
            let fq = d["forwardQueries"]!.points, iq = d["inverseQueries"]!.points
            var extras = [TransformExtra]()
            let batch = try g.georefAffineWithTIN(fq, extra: &extras)
            XCTAssertEqual(extras.count, fq.count)
            for (i, p) in fq.enumerated() {
                var e = TransformExtra()
                XCTAssertEqual(batch[i], try g.georefAffineWithTIN(p, extra: &e), "\(name) #\(i)")
                XCTAssertEqual(extras[i], e)
            }
            if (try? g.georefInverseTPS(iq[0])) != nil, (try? g.georefTPS(fq[0])) != nil {
                let b2 = try g.georefInverseAffineWithTINFallbackTPS(iq, extra: &extras)
                for (i, p) in iq.enumerated() {
                    var e = TransformExtra()
                    XCTAssertEqual(b2[i], try g.georefInverseAffineWithTINFallbackTPS(p, extra: &e), "\(name) inv #\(i)")
                    XCTAssertEqual(extras[i], e)
                }
                XCTAssertEqual(try g.georefTPS(fq), try fq.map { try g.georefTPS($0) })
            }
        }
    }

    /// The grid-indexed triangle search must agree with the literal port of JS
    /// `georefTriangleForPoint` on every query, including the flipped preference.
    func testLocatorMatchesReferenceSearch() throws {
        for d in Fixtures.georef["datasets"]!.array where (d["structure"]!["triangles"]?.array.count ?? 0) > 0 {
            let name = d["name"]!.string
            let p1 = d["ctrlPts1"]!.points, p2 = d["ctrlPts2"]!.points
            let tris = d["structure"]!["triangles"]!.triangles
            let flipped = Set(d["structure"]!["flipped"]!.ints)
            for (vertices, queries, crs, fl) in [
                (p1, d["forwardQueries"]!.points, crs(d["crs1"]!), nil as Set<Int>?),
                (p2, d["inverseQueries"]!.points, crs(d["crs2"]!), flipped),
            ] {
                let cents = GeometryLib.centroidsOfTriangles(tris, vertices)
                let loc = TriangleLocator(triangles: tris, vertices: vertices, centroids: cents, crs: crs, flipped: fl)
                for p in queries {
                    let ref = try GeometryLib.georefTriangleForPoint(tris, vertices, cents, p, crs: crs, flippedIndices: fl)
                    let got = loc.locate(p)
                    XCTAssertEqual(got?.index, ref.index, "\(name) \(p)")
                    XCTAssertEqual(got?.inside, ref.inside, "\(name) \(p)")
                }
            }
        }
    }

    func testRoundTripsAtControlPoints() throws {
        var parity = Parity()
        for d in Fixtures.georef["datasets"]!.array {
            let g = try makeGeoref(d)
            let rt = d["roundTrip"]!
            do {
                let got = try d["ctrlPts1"]!.points.map { try g.georefInverseAffineWithTIN(try g.georefAffineWithTIN($0)) }
                guard let expected = rt["r"] else { XCTFail("\(d["name"]!.string): JS threw"); continue }
                for (a, e) in zip(got, expected.points) { parity.check(a, e, "\(d["name"]!.string) round trip") }
            } catch {
                XCTAssertNotNil(rt["error"], "\(d["name"]!.string): \(error)")
            }
        }
        XCTAssertEqual(parity.mismatches, 0)
    }
}
