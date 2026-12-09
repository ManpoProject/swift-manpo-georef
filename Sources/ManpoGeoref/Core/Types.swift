import Foundation

/// A 2D coordinate. For `Crs.geographic` it is `(x: longitude, y: latitude)` in degrees,
/// matching the `[lon, lat]` arrays of the JavaScript library; for `Crs.simple` it is a
/// plain Cartesian / pixel coordinate `(x, y)`.
///
/// Encodes to and decodes from a two-element JSON array `[x, y]`, like the JS library.
public struct Point2D: Hashable, Sendable, Codable, CustomStringConvertible {
    public var x: Double
    public var y: Double

    @inlinable public init(x: Double, y: Double) { self.x = x; self.y = y }
    @inlinable public init(_ x: Double, _ y: Double) { self.x = x; self.y = y }

    /// Creates a point from a JS-style `[x, y]` array; returns `nil` unless it has at least two elements.
    public init?(_ array: [Double]) {
        guard array.count >= 2 else { return nil }
        self.x = array[0]
        self.y = array[1]
    }

    /// The point as a JS-style `[x, y]` array.
    public var array: [Double] { [x, y] }

    public var isFinite: Bool { x.isFinite && y.isFinite }

    public var description: String { "[\(x), \(y)]" }

    public init(from decoder: Decoder) throws {
        var c = try decoder.unkeyedContainer()
        x = try c.decode(Double.self)
        y = try c.decode(Double.self)
    }

    public func encode(to encoder: Encoder) throws {
        var c = encoder.unkeyedContainer()
        try c.encode(x)
        try c.encode(y)
    }
}

/// Coordinate reference system of a set of points (JS `Crs`).
public enum Crs: String, Sendable, Codable, CaseIterable {
    /// Longitude/latitude in degrees on WGS84. Distances are geodesic (GeographicLib).
    case geographic = "Geographic"
    /// Plain Cartesian / pixel coordinates. Distances are Euclidean.
    case simple = "Simple"
}

/// A triangle given by the indices of its three vertices in a point array.
public struct Triangle: Hashable, Sendable, Codable {
    public var a: Int
    public var b: Int
    public var c: Int
    @inlinable public init(_ a: Int, _ b: Int, _ c: Int) { self.a = a; self.b = b; self.c = c }
    /// JS-style `[a, b, c]`.
    public var indices: [Int] { [a, b, c] }
    @inlinable public func contains(_ i: Int) -> Bool { a == i || b == i || c == i }

    public init(from decoder: Decoder) throws {
        var c = try decoder.unkeyedContainer()
        a = try c.decode(Int.self)
        b = try c.decode(Int.self)
        self.c = try c.decode(Int.self)
    }

    public func encode(to encoder: Encoder) throws {
        var e = encoder.unkeyedContainer()
        try e.encode(a)
        try e.encode(b)
        try e.encode(c)
    }
}

/// A 3×3 affine transform matrix `[[m1, m2, tx], [m3, m4, ty], [0, 0, 1]]` stored row-major,
/// the Swift counterpart of the mathjs matrix the JS library keeps per triangle.
public struct AffineMatrix: Hashable, Sendable, Codable {
    public var rows: [[Double]]
    public init(rows: [[Double]]) { self.rows = rows }
    public subscript(_ r: Int, _ c: Int) -> Double { rows[r][c] }

    public init(from decoder: Decoder) throws { rows = try [[Double]](from: decoder) }
    public func encode(to encoder: Encoder) throws { try rows.encode(to: encoder) }
}

/// Supported polynomial orders (JS `order` argument 1, 2 or 3).
public enum PolynomialOrder: Int, Sendable, Codable, CaseIterable {
    case first = 1
    case second = 2
    case third = 3

    /// Minimum number of control points required (JS `requiredPoints`).
    public var requiredPoints: Int {
        switch self {
        case .first: return 3
        case .second: return 6
        case .third: return 10
        }
    }
}
