import Foundation
import XCTest
@testable import ManpoGeoref

/// Compares the Swift port of GeographicLib's geodesic routines against golden
/// values produced by the pinned JS package geographiclib-geodesic 2.1.1
/// (see Tools/generate-fixtures/gen-geodesic.mjs).
final class GeodesicTests: XCTestCase {
    /// A JSON value that is either a number or the string "-0".
    private struct JSNumber: Decodable {
        let value: Double
        init(from decoder: Decoder) throws {
            let c = try decoder.singleValueContainer()
            if let d = try? c.decode(Double.self) {
                value = d
            } else {
                let s = try c.decode(String.self)
                guard s == "-0" else {
                    throw DecodingError.dataCorruptedError(in: c, debugDescription: "unexpected string \(s)")
                }
                value = -0.0
            }
        }
    }

    private struct Fixture: Decodable {
        let inverse: [[JSNumber]]
        let direct: [[JSNumber]]
    }

    private static func loadFixture() throws -> (inverse: [[Double]], direct: [[Double]]) {
        let url = try XCTUnwrap(Bundle.module.url(forResource: "geodesic", withExtension: "json",
                                                  subdirectory: "Fixtures"))
        let fixture = try JSONDecoder().decode(Fixture.self, from: Data(contentsOf: url))
        return (fixture.inverse.map { $0.map(\.value) }, fixture.direct.map { $0.map(\.value) })
    }

    /// Distance between two doubles in units in the last place (0 if bit-identical).
    private static func ulpDistance(_ a: Double, _ b: Double) -> UInt64 {
        if a.bitPattern == b.bitPattern { return 0 }
        if a.isNaN || b.isNaN { return .max }
        func ordered(_ x: Double) -> Int64 {
            let bits = Int64(bitPattern: x.bitPattern)
            return bits < 0 ? Int64.min - bits : bits
        }
        let d = ordered(a).subtractingReportingOverflow(ordered(b))
        if d.overflow { return .max }
        return d.partialValue.magnitude
    }

    private struct Stats {
        var compared = 0
        var nonIdentical = 0
        var maxUlp: UInt64 = 0
        var maxUlpWhere = ""
        var perField: [String: (count: Int, maxUlp: UInt64)] = [:]

        mutating func record(_ field: String, _ got: Double, _ want: Double, _ row: Int) {
            compared += 1
            let u = GeodesicTests.ulpDistance(got, want)
            if u != 0 {
                nonIdentical += 1
                var e = perField[field] ?? (0, 0)
                e.count += 1
                e.maxUlp = Swift.max(e.maxUlp, u)
                perField[field] = e
                if u > maxUlp {
                    maxUlp = u
                    maxUlpWhere = "\(field) row \(row): got \(got) want \(want)"
                }
            }
        }

        func summary(_ name: String) -> String {
            let fields = perField.keys.sorted().map { "\($0)=\(perField[$0]!.count)/max \(perField[$0]!.maxUlp) ulp" }
            return "[\(name)] compared \(compared) values, non-bit-identical \(nonIdentical), max ULP \(maxUlp)"
                + (maxUlpWhere.isEmpty ? "" : " (\(maxUlpWhere))")
                + (fields.isEmpty ? "" : "; per field: " + fields.joined(separator: ", "))
        }
    }

    /// Tolerance check: relative error <= 1e-14, or absolute error within
    /// `absTol` (1e-9 m for distances, 1e-12 deg for angles).
    private func assertClose(_ got: Double, _ want: Double, absTol: Double, _ message: @autoclosure () -> String,
                             file: StaticString = #filePath, line: UInt = #line) {
        if got.bitPattern == want.bitPattern { return }
        let diff = Swift.abs(got - want)
        let rel = diff / Swift.max(Swift.abs(got), Swift.abs(want))
        XCTAssert(rel <= 1e-14 || diff <= absTol,
                  "\(message()): got \(got) want \(want) (diff \(diff), rel \(rel))", file: file, line: line)
    }

    private static let angleTol = 1e-12
    private static let distTol = 1e-9

    func testInverseMatchesJS() throws {
        let rows = try Self.loadFixture().inverse
        XCTAssertGreaterThan(rows.count, 1000)
        let g = Geodesic.wgs84
        var stats = Stats()
        let names = ["lat1", "lon1", "lat2", "lon2", "s12", "azi1", "azi2", "a12"]
        for (i, row) in rows.enumerated() {
            XCTAssertEqual(row.count, 12)
            let r = g.inverse(lat1: row[0], lon1: row[1], lat2: row[2], lon2: row[3])
            let got = [r.lat1, r.lon1, r.lat2, r.lon2, r.s12, r.azi1, r.azi2, r.a12]
            for k in 0..<8 {
                let want = row[4 + k]
                stats.record(names[k], got[k], want, i)
                assertClose(got[k], want, absTol: names[k] == "s12" ? Self.distTol : Self.angleTol,
                            "inverse row \(i) \(names[k]) input \(row[0...3])")
            }
        }
        let summary = stats.summary("inverse")
        print(summary + " [JSMath fdlibm: \(Self.jsMathIsFDLibm)]")
        if Self.jsMathIsFDLibm {
            XCTAssertEqual(stats.nonIdentical, 0, summary)
        }
    }

    func testDirectMatchesJS() throws {
        let rows = try Self.loadFixture().direct
        XCTAssertGreaterThan(rows.count, 500)
        let g = Geodesic.wgs84
        var stats = Stats()
        let names = ["lat1", "lon1", "azi1", "s12", "lat2", "lon2", "azi2", "a12"]
        for (i, row) in rows.enumerated() {
            XCTAssertEqual(row.count, 12)
            let r = g.direct(lat1: row[0], lon1: row[1], azi1: row[2], s12: row[3])
            let got = [r.lat1, r.lon1, r.azi1, r.s12, r.lat2, r.lon2, r.azi2, r.a12]
            for k in 0..<8 {
                let want = row[4 + k]
                stats.record(names[k], got[k], want, i)
                assertClose(got[k], want, absTol: names[k] == "s12" ? Self.distTol : Self.angleTol,
                            "direct row \(i) \(names[k]) input \(row[0...3])")
            }
        }
        let summary = stats.summary("direct")
        print(summary + " [JSMath fdlibm: \(Self.jsMathIsFDLibm)]")
        if Self.jsMathIsFDLibm {
            XCTAssertEqual(stats.nonIdentical, 0, summary)
        }
    }

    /// Spot checks independent of the fixture (values from node).
    func testKnownValues() {
        let g = Geodesic.wgs84
        let inv = g.inverse(lat1: 35.68, lon1: 139.76, lat2: 35.69, lon2: 139.77)
        XCTAssertEqual(inv.s12, 1431.9440336276987, accuracy: 1e-9)
        XCTAssertEqual(inv.azi1, 39.20628864903769, accuracy: 1e-12)
        XCTAssertEqual(inv.azi2, 39.2121219349537, accuracy: 1e-12)
        XCTAssertEqual(inv.a12, 0.012891937172796599, accuracy: 1e-15)
        let dir = g.direct(lat1: 35.68, lon1: 139.76, azi1: 370, s12: 1000)
        XCTAssertEqual(dir.azi1, 10)
        XCTAssertEqual(dir.lat2, 35.68887587196004, accuracy: 1e-12)
        XCTAssertEqual(dir.lon2, 139.76191841445976, accuracy: 1e-12)
        XCTAssertEqual(dir.azi2, 10.001119050716348, accuracy: 1e-12)
        // JS quirk: Inverse(0,0,0,0) reports azimuths of 180 (latsign flips calp).
        let z = g.inverse(lat1: 0, lon1: 0, lat2: 0, lon2: 0)
        XCTAssertEqual(z.azi1, 180)
        XCTAssertEqual(z.azi2, 180)
        XCTAssertEqual(z.s12, 0)
    }

    /// True once `JSMath` reproduces V8's fdlibm-based Math (FDLibm.swift)
    /// rather than the platform libm; bit-exactness is only asserted then.
    /// Probes: arguments where V8 (node 22) and glibc's correctly rounded
    /// sin/cos differ in the last bit; the expected values are node's.
    static let jsMathIsFDLibm: Bool = {
        JSMath.cos(0.1).bitPattern == (0.9950041652780257).bitPattern
            && JSMath.sin(0.10370370366999995).bitPattern == (0.10351792407248413).bitPattern
            && JSMath.sin(0.1077777777069999).bitPattern == (0.10756924019852837).bitPattern
    }()
}
