import XCTest
@testable import ManpoGeoref

/// Behaviour introduced by manpo-georeflib 0.2.0 (see its CHANGELOG), plus the JS number
/// formatting used in its error messages.
final class JS020BehaviourTests: XCTestCase {
    func testJSNumberFormatMatchesNode() {
        // (value, String(value) in node)
        let cases: [(Double, String)] = [
            (0.0000000000000000, "0"),
            (-0.0, "0"),
            (1.0000000000000000, "1"),
            (-1.0000000000000000, "-1"),
            (0.50000000000000000, "0.5"),
            (123.00000000000000, "123"),
            (1.0000000000000000e+21, "1e+21"),
            (1.0000000000000000e+20, "100000000000000000000"),
            (1.2345678901234568e+20, "123456789012345680000"),
            (1.4999999999999999e-7, "1.5e-7"),
            (9.9999999999999995e-7, "0.000001"),
            (0.0000012340000000000000, "0.000001234"),
            (9.9999999999999995e-8, "1e-7"),
            (2.2204460492503131e-16, "2.220446049250313e-16"),
            (4.1633363423443370e-17, "4.163336342344337e-17"),
            (1.7976931348623157e+308, "1.7976931348623157e+308"),
            (4.9406564584124654e-324, "5e-324"),
            (-3.1400000000000001, "-3.14"),
            (100.00000000000000, "100"),
            (0.10000000000000001, "0.1"),
            (12345.678000000000, "12345.678"),
            (1.0000000000000001e+300, "1e+300"),
            (-2.5000000000000002e-10, "-2.5e-10")
        ]
        for (v, s) in cases { XCTAssertEqual(JSNumberFormat.string(v), s, "\(v)") }
        XCTAssertEqual(JSNumberFormat.string(.nan), "NaN")
        XCTAssertEqual(JSNumberFormat.string(-.infinity), "-Infinity")
    }

    func testSingularInputsThrow() throws {
        let line = (0..<4).map { Point2D(Double($0), Double($0)) }
        let g = try PointGeoreferencer(ctrlPts1: line, ctrlPts2: line.map { Point2D($0.x * 10, $0.y * 10) }, crs1: .simple, crs2: .simple)
        XCTAssertThrowsError(try g.georefTPS(Point2D(5, 1))) { XCTAssertTrue($0 is SingularMatrixError) }
        XCTAssertThrowsError(try g.georefPolynomial(Point2D(5, 1), order: .first)) { XCTAssertTrue($0 is SingularMatrixError) }
        XCTAssertThrowsError(try g.georefAffineWithTIN(Point2D(5, 1))) {
            XCTAssertEqual($0 as? NoTrianglesError, NoTrianglesError(method: "TIN", actual: 4))
        }
        // As in JS: the TIN methods throw even for an empty batch, the fallback methods check per point.
        XCTAssertThrowsError(try g.georefAffineWithTIN([Point2D]()))
        XCTAssertEqual(try g.georefAffineWithTINFallbackTPS([Point2D]()), [])
    }

    func testTPSRankCheckIsScaleIndependent() throws {
        // The same valid configuration at very different scales must fit (JS 0.2.0 normalises before checking).
        let base = [Point2D(0, 0), Point2D(1, 0.1), Point2D(0.3, 1), Point2D(1.2, 1.1), Point2D(0.6, 0.4)]
        for s in [1e-3, 1, 1e3, 1e6, 1e9] {
            let src = base.map { Point2D($0.x * s + 5e5, $0.y * s + 4e6) }
            let g = try PointGeoreferencer(ctrlPts1: src, ctrlPts2: base, crs1: .simple, crs2: .simple)
            XCTAssertNoThrow(try g.georefTPS(src[4]), "scale \(s)")
        }
        // Same as JS 0.2.0: a 1e-9 spread around a large offset passes the rank check, but the
        // solve itself still uses mathjs, whose absolute 1e-15 zero test then rejects the system.
        let tiny = base.map { Point2D($0.x * 1e-9 + 5e5, $0.y * 1e-9 + 4e6) }
        XCTAssertThrowsError(try PointGeoreferencer(ctrlPts1: tiny, ctrlPts2: base, crs1: .simple, crs2: .simple).georefTPS(tiny[0])) {
            XCTAssertEqual(($0 as? SingularMatrixError)?.cause, "Linear system cannot be solved since matrix is singular")
        }
    }

    func testLegacyPolynomialCoefficientsAreAppliedToRawCoordinates() throws {
        // Coefficients without center/scale (exported by ≤ 0.1.7) evaluate the raw monomials.
        var params = GeorefParams()
        params.forward.poly[1] = TransformCoefficients(x: [1, 2, 3], y: [4, 5, 6])
        let pts = [Point2D(0, 0), Point2D(1, 0), Point2D(0, 1)]
        let g = try PointGeoreferencer(ctrlPts1: pts, ctrlPts2: pts, crs1: .simple, crs2: .simple, params: params)
        XCTAssertEqual(try g.georefPolynomial(Point2D(10, 100), order: .first), Point2D(1 + 20 + 300, 4 + 50 + 600))
        // Newly fitted coefficients carry the normalisation and survive a Codable round trip.
        _ = try g.georefInversePolynomial(Point2D(0, 0), order: .first)
        let c = try XCTUnwrap(g.params.inverse.poly[1])
        XCTAssertNotNil(c.center)
        XCTAssertEqual(try JSONDecoder().decode(TransformCoefficients.self, from: JSONEncoder().encode(c)), c)
    }
}
