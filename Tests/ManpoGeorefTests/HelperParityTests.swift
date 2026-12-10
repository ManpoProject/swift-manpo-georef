import XCTest
@testable import ManpoGeoref

/// Golden tests for the building blocks: Delaunator, ProjectionLib and GeometryLib.
/// Tolerance: bit-identical (see `Parity`); integer outputs must be equal.
final class HelperParityTests: XCTestCase {
    func testDelaunatorMatchesJS() {
        for c in Fixtures.georef["delaunator"]!.array {
            let name = c["name"]!.string
            let d = Delaunator(coords: c["coords"]!.doubles)
            XCTAssertEqual(d.triangles, c["triangles"]!.ints, "\(name): triangles")
            XCTAssertEqual(d.halfedges, c["halfedges"]!.ints, "\(name): halfedges")
            XCTAssertEqual(d.hull, c["hull"]!.ints, "\(name): hull")
        }
    }

    func testProjectionMatchesJS() {
        var parity = Parity()
        let k = Fixtures.georef["projection"]!["constants"]!
        parity.check(ProjectionLib.e, k["e"]!.double, "e")
        parity.check(ProjectionLib.e0, k["e0"]!.double, "e0")
        parity.check(ProjectionLib.b, k["b"]!.double, "b")
        for c in Fixtures.georef["projection"]!["cases"]!.array {
            let lon = c["lon"]!.double, lat = c["lat"]!.double
            XCTAssertEqual(ProjectionLib.getUTMZone(lon), c["zone"]!.int)
            for (u, e) in [(ProjectionLib.wgs84ToUTM(lon: lon, lat: lat), c["utm"]!),
                           (ProjectionLib.wgs84ToUTM(lon: lon, lat: lat, zone: c["forcedZone"]!.int), c["utmForced"]!)] {
                parity.check(u.x, e["x"]!.double, "utm.x \(lon),\(lat)")
                parity.check(u.y, e["y"]!.double, "utm.y \(lon),\(lat)")
                XCTAssertEqual(u.zone, e["zone"]!.int)
                XCTAssertEqual(u.isNorthernHemisphere, e["isNorthernHemisphere"]!.bool)
            }
            let u = ProjectionLib.wgs84ToUTM(lon: lon, lat: lat)
            parity.check(ProjectionLib.utmToWGS84(x: u.x, y: u.y, zone: u.zone, isNorthernHemisphere: u.isNorthernHemisphere),
                         c["back"]!.point, "back \(lon),\(lat)")
        }
        parity.report("ProjectionLib")
        XCTAssertEqual(parity.mismatches, 0)
    }

    func testGeometryLibMatchesJS() throws {
        var parity = Parity()
        let g = Fixtures.georef["geometry"]!

        for c in g["similar"]!.array {
            let s1 = c["seg1"]!.points, s2 = c["seg2"]!.points
            do {
                let r = try GeometryLib.getSimilarPoint(c["p"]!.point, (s1[0], s1[1]), (s2[0], s2[1]))
                parity.check(r, try XCTUnwrap(c["r"]).point, "getSimilarPoint")
            } catch {
                assertSameError(error, try XCTUnwrap(c["error"]), "getSimilarPoint")
            }
        }

        for c in g["segment"]!.array {
            let p = c["p"]!.point, a = c["a"]!.point, b = c["b"]!.point
            parity.check(GeometryLib.nearestPointOnSegment(p, a, b), c["nearest"]!.point, "nearestPointOnSegment")
            let s = GeometryLib.simpleDistancePointToSegment(p, a, b)
            parity.check(s.distance, c["simple"]![0].double, "simpleDistancePointToSegment")
            parity.check(s.point, c["simple"]![1].point, "simpleDistancePointToSegment.point")
        }

        for c in g["geoSegment"]!.array {
            let r = GeometryLib.geoDistancePointToSegmentArc(c["p"]!.point, c["a"]!.point, c["b"]!.point)
            parity.check(r.distance, c["r"]![0].double, "geoDistancePointToSegmentArc")
            parity.check(r.point, c["r"]![1].point, "geoDistancePointToSegmentArc.point")
        }

        for c in g["linestring"]!.array {
            let crs: Crs = c["geo"]!.bool ? .geographic : .simple
            let p = c["p"]!.point, l1 = c["l1"]!.points, l2 = c["l2"]!.points
            let d = try GeometryLib.distancePointToLinestring(p, l1, crs: crs)
            let ed = try XCTUnwrap(c["dist"]!["r"])
            parity.check(d.distance, ed[0].double, "distancePointToLinestring")
            parity.check(d.point, ed[1].point, "distancePointToLinestring.point")
            XCTAssertEqual(d.segmentIndex, ed[2].int)
            let ref = try GeometryLib.linearRefPointOnLinestring(p, l1, l2, crs1: crs, crs2: .simple, bf: c["bf"]!.double)
            let er = try XCTUnwrap(c["ref"]!["r"])
            if er[0].isNull { XCTAssertNil(ref.point) } else { parity.check(try XCTUnwrap(ref.point), er[0].point, "linearRef") }
            parity.check(ref.distance, er[1].double, "linearRef.distance")
            for (t, e) in zip([-0.1, 0, 0.13, 0.5, 0.77, 1, 1.2], c["props"]!.array) {
                parity.check(GeometryLib.pointOfPropOnLinestring(t, l1, crs: crs), e.point, "pointOfPropOnLinestring \(t)")
            }
        }

        for c in g["nearest"]!.array {
            let crs: Crs = c["geo"]!.bool ? .geographic : .simple
            let p = c["p"]!.point, pts = c["pts"]!.points
            XCTAssertEqual(GeometryLib.nearestPoint(p, pts, crs: crs)?.index, c["one"]![0].int)
            let two = GeometryLib.nearestTwoPoints(p, pts, crs: crs)
            XCTAssertEqual([two.index1, two.index2], [c["two"]![0].int, c["two"]![1].int])
            let three = GeometryLib.nearestThreePoints(p, pts, crs: crs)
            XCTAssertEqual([three.index1, three.index2, three.index3], (0..<3).map { c["three"]![$0].int })
            let far = GeometryLib.farthestTwoPoints(pts, crs: crs)
            XCTAssertEqual([far.index1, far.index2], c["farthest"]!.ints)
        }

        for c in g["affineInverse"]!.array {
            let m = try GeometryLib.affineParamsOfTriangle(c["t1"]!.points, c["t2"]!.points)
            for r in 0..<3 { parity.check(m.rows[r], c["m"]![r].doubles, "affineParamsOfTriangle") }
            parity.check(GeometryLib.affineTransformPoint(c["p"]!.point, m), c["fwd"]!.point, "affineTransformPoint")
            parity.check(try GeometryLib.affineTransformInversePoint(c["p"]!.point, m), c["inv"]!.point, "affineTransformInversePoint")
        }

        let td = g["triangleForPointData"]!
        let pts = td["pts"]!.points, tris = td["triangles"]!.triangles, flipped = Set(td["flipped"]!.ints)
        let cents = GeometryLib.centroidsOfTriangles(tris, pts)
        XCTAssertEqual(GeometryLib.trianglesInTIN(GeometryLib.generateTIN(pts)), tris)
        for c in g["triangleForPoint"]!.array {
            let p = c["p"]!.point
            let plain = try GeometryLib.georefTriangleForPoint(tris, pts, cents, p, crs: .simple)
            XCTAssertEqual(plain.index, c["plain"]![0].int)
            XCTAssertEqual(plain.inside, c["plain"]![1].bool)
            let fl = try GeometryLib.georefTriangleForPoint(tris, pts, cents, p, crs: .simple, flippedIndices: flipped)
            XCTAssertEqual(fl.index, c["flipped"]![0].int)
            XCTAssertEqual(fl.inside, c["flipped"]![1].bool)
            XCTAssertEqual(try GeometryLib.nearestTriangleIndex(p, tris, pts, crs: .simple), c["nearestTriangleIndex"]!.int)
        }
        for c in g["nearestTriangleInTIN"]!.array {
            let tin = GeometryLib.generateTIN(c["pts"]!.points)
            do {
                let r = try GeometryLib.nearestTriangleInTIN(c["p"]!.point, tin, crs: .simple)
                XCTAssertEqual(r, try XCTUnwrap(c["r"]).int)
            } catch {
                assertSameError(error, try XCTUnwrap(c["error"]), "nearestTriangleInTIN")
            }
        }
        XCTAssertThrowsError(try GeometryLib.georefTriangleForPoint([], [Point2D(0, 0)], [], Point2D(0, 0), crs: .simple)) {
            assertSameError($0, g["georefTriangleForPointEmpty"]!["error"]!, "georefTriangleForPoint([])")
        }

        parity.report("GeometryLib")
        XCTAssertEqual(parity.mismatches, 0)
    }
}
