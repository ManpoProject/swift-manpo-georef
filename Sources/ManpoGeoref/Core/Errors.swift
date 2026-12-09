import Foundation

/// Thrown when there are not enough control points for the requested transform
/// (JS `InsufficientControlPointsError`).
public struct InsufficientControlPointsError: Error, Equatable, Sendable, CustomStringConvertible, LocalizedError {
    /// Minimum number of points needed.
    public let required: Int
    /// Number of points supplied.
    public let actual: Int
    /// Name of the transform method, e.g. `"TPS"` or `"Polynomial(order=2)"`.
    public let method: String

    public init(required: Int, actual: Int, method: String) {
        self.required = required
        self.actual = actual
        self.method = method
    }

    /// Same text as the JS `message`.
    public var message: String { "\(method): need at least \(required) control points, got \(actual)" }
    public var description: String { "InsufficientControlPointsError: \(message)" }
    public var errorDescription: String? { message }
}

/// Thrown when the control-point matrix is singular or near-singular, usually because
/// too many points are collinear or coincident (JS `SingularMatrixError`).
public struct SingularMatrixError: Error, Equatable, Sendable, CustomStringConvertible, LocalizedError {
    /// Name of the transform method that failed.
    public let method: String
    /// Original error message from the linear solver (identical to the mathjs message).
    public let cause: String

    public init(method: String, cause: String) {
        self.method = method
        self.cause = cause
    }

    /// Same text as the JS `message`.
    public var message: String { "\(method): control-point matrix is singular or near-singular (\(cause))" }
    public var description: String { "SingularMatrixError: \(message)" }
    public var errorDescription: String? { message }
}

/// Errors for conditions where the JS library throws a plain `Error` or a `TypeError`.
public enum GeorefError: Error, Equatable, Sendable, CustomStringConvertible, LocalizedError {
    /// `ctrlPts1` and `ctrlPts2` differ in length (JS: plain `Error` from the constructor, same text).
    case controlPointCountMismatch(count1: Int, count2: Int)
    /// The Delaunay triangulation (or the triangle-contains set) has no triangle: fewer than
    /// three control points, or all of them collinear/coincident. The JS library crashes with a
    /// `TypeError` in this situation; the Swift port reports it explicitly.
    case noTriangles
    /// A mathjs operation failed (e.g. `inv` of a matrix with zero determinant), carrying the
    /// mathjs message verbatim. JS throws a plain `Error` with that message.
    case math(String)
    /// An argument the JS function validates was illegal (`"Not a legal point"`, `"Not a legal line"`,
    /// `"The two geo-ref points are the same"`).
    case illegalArgument(String)

    public var message: String {
        switch self {
        case let .controlPointCountMismatch(c1, c2):
            return "PointGeoreferencer: ctrlPts1 and ctrlPts2 must have the same length (got \(c1) vs \(c2))"
        case .noTriangles:
            return "PointGeoreferencer: the triangulation has no triangles (need at least 3 non-collinear control points)"
        case let .math(m):
            return m
        case let .illegalArgument(m):
            return m
        }
    }

    public var description: String { message }
    public var errorDescription: String? { message }
}
