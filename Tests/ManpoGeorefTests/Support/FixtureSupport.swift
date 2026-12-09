import Foundation
import XCTest
@testable import ManpoGeoref

/// Minimal JSON value for reading the golden fixtures.
enum JSONValue: Decodable {
    case null
    case bool(Bool)
    case number(Double)
    case string(String)
    case array([JSONValue])
    case object([String: JSONValue])

    init(from decoder: Decoder) throws {
        let c = try decoder.singleValueContainer()
        if c.decodeNil() { self = .null; return }
        if let b = try? c.decode(Bool.self) { self = .bool(b); return }
        if let d = try? c.decode(Double.self) { self = .number(d); return }
        if let s = try? c.decode(String.self) { self = .string(s); return }
        if let a = try? c.decode([JSONValue].self) { self = .array(a); return }
        self = .object(try c.decode([String: JSONValue].self))
    }

    subscript(_ key: String) -> JSONValue? {
        if case let .object(o) = self { return o[key] }
        return nil
    }

    subscript(_ i: Int) -> JSONValue {
        if case let .array(a) = self { return a[i] }
        fatalError("not an array: \(self)")
    }

    var isNull: Bool { if case .null = self { return true }; return false }

    /// A number, including the string encodings "-0", "NaN", "Infinity", "-Infinity".
    var double: Double {
        switch self {
        case let .number(d): return d
        case let .string(s):
            switch s {
            case "-0": return -0.0
            case "NaN": return .nan
            case "Infinity": return .infinity
            case "-Infinity": return -.infinity
            default: fatalError("not a number: \(s)")
            }
        default: fatalError("not a number: \(self)")
        }
    }

    var int: Int { Int(double) }
    var bool: Bool { if case let .bool(b) = self { return b }; fatalError("not a bool: \(self)") }
    var optBool: Bool? { if case let .bool(b) = self { return b }; return nil }
    var string: String { if case let .string(s) = self { return s }; fatalError("not a string: \(self)") }
    var array: [JSONValue] { if case let .array(a) = self { return a }; fatalError("not an array: \(self)") }
    var doubles: [Double] { array.map(\.double) }
    var ints: [Int] { array.map(\.int) }
    var point: Point2D { let a = array; return Point2D(a[0].double, a[1].double) }
    var points: [Point2D] { array.map(\.point) }
    var triangles: [Triangle] { array.map { let t = $0.ints; return Triangle(t[0], t[1], t[2]) } }
}

enum Fixtures {
    static func load(_ name: String) throws -> JSONValue {
        guard let url = Bundle.module.url(forResource: name, withExtension: "json", subdirectory: "Fixtures") else {
            throw NSError(domain: "Fixtures", code: 1, userInfo: [NSLocalizedDescriptionKey: "missing fixture \(name).json"])
        }
        return try JSONDecoder().decode(JSONValue.self, from: Data(contentsOf: url))
    }

    static let georef: JSONValue = {
        do { return try load("georef") } catch { fatalError("\(error)") }
    }()
}

/// Parity statistics for one comparison family.
///
/// The tolerance policy is **bit equality** (0 ULP): every arithmetic step, every libm call
/// (via the fdlibm port) and every comparison follows the JS reference in the same order,
/// so any difference is a porting bug, not rounding noise. `+0`/`-0` are distinguished,
/// and any NaN equals any NaN.
struct Parity {
    var compared = 0
    var mismatches = 0
    var maxRelError = 0.0

    static func identical(_ a: Double, _ b: Double) -> Bool {
        if a.isNaN && b.isNaN { return true }
        return a.bitPattern == b.bitPattern
    }

    mutating func check(_ actual: Double, _ expected: Double, _ what: @autoclosure () -> String,
                        file: StaticString = #filePath, line: UInt = #line) {
        compared += 1
        if Parity.identical(actual, expected) { return }
        mismatches += 1
        let rel = Swift.abs(actual - expected) / Swift.max(Swift.abs(expected), 1e-300)
        maxRelError = Swift.max(maxRelError, rel.isNaN ? .infinity : rel)
        if mismatches <= 20 {
            XCTFail("\(what()): got \(actual) expected \(expected) (rel \(rel))", file: file, line: line)
        }
    }

    mutating func check(_ actual: Point2D, _ expected: Point2D, _ what: @autoclosure () -> String,
                        file: StaticString = #filePath, line: UInt = #line) {
        let w = what()
        check(actual.x, expected.x, "\(w).x", file: file, line: line)
        check(actual.y, expected.y, "\(w).y", file: file, line: line)
    }

    mutating func check(_ actual: [Double], _ expected: [Double], _ what: @autoclosure () -> String,
                        file: StaticString = #filePath, line: UInt = #line) {
        let w = what()
        XCTAssertEqual(actual.count, expected.count, "\(w): count", file: file, line: line)
        for (i, (a, e)) in zip(actual, expected).enumerated() { check(a, e, "\(w)[\(i)]", file: file, line: line) }
    }

    func report(_ label: String) {
        print("[parity] \(label): \(compared) values, \(mismatches) not bit-identical, max rel error \(maxRelError)")
    }
}

/// Maps a Swift error to the JS error name/message recorded in the fixtures.
func jsErrorDescription(_ error: Error) -> (name: String, message: String) {
    switch error {
    case let e as InsufficientControlPointsError: return ("InsufficientControlPointsError", e.message)
    case let e as SingularMatrixError: return ("SingularMatrixError", e.message)
    case GeorefError.noTriangles: return ("TypeError", "")
    case let GeorefError.math(m): return ("Error", m)
    case let GeorefError.illegalArgument(m): return ("Error", m)
    case let e as GeorefError: return ("Error", e.message)
    default: return ("?", "\(error)")
    }
}

func assertSameError(_ error: Error, _ expected: JSONValue, _ what: String, file: StaticString = #filePath, line: UInt = #line) {
    let (name, message) = jsErrorDescription(error)
    let eName = expected["name"]!.string, eMessage = expected["message"]!.string
    XCTAssertEqual(name, eName, "\(what): error type", file: file, line: line)
    // JS TypeErrors come from crashing on an empty triangle list; their text is incidental.
    if eName != "TypeError" {
        XCTAssertEqual(message, eMessage, "\(what): error message", file: file, line: line)
    }
}
