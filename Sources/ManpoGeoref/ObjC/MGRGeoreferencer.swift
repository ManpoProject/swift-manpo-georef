// Objective-C facade for the Manpo iOS app.
//
// Compiled only where the Objective-C runtime exists (Apple platforms), so Linux builds of the
// core library are unaffected. From Objective-C:   @import ManpoGeoref;
//
// Points cross the boundary as `CGPoint` (x = longitude, y = latitude for geographic CRS),
// as `NSValue`-wrapped `CGPoint`s in arrays, or as flat C arrays of doubles for bulk work.

#if canImport(ObjectiveC)
import Foundation
#if canImport(CoreGraphics)
import CoreGraphics
#endif

/// Coordinate reference system (Swift `Crs`).
@objc(MGRCrs)
public enum MGRCrs: Int {
    /// Longitude/latitude in degrees (WGS84).
    case geographic = 0
    /// Plain Cartesian / pixel coordinates.
    case simple = 1

    var crs: Crs { self == .geographic ? .geographic : .simple }
}

/// Transform method selector.
@objc(MGRTransformMethod)
public enum MGRTransformMethod: Int {
    /// Affine on the Delaunay TIN, thin plate spline outside the hull (recommended).
    case affineTINFallbackTPS = 0
    /// Affine on the Delaunay TIN, extrapolating the nearest triangle outside the hull.
    case affineTIN = 1
    /// Thin plate spline.
    case tps = 2
    /// Least-squares polynomial of order 1, 2, 3.
    case polynomial1 = 3
    case polynomial2 = 4
    case polynomial3 = 5
    /// Affine with the "triangle contains" triangle set (O(n⁴) setup; small point sets only).
    case affineTriangleContains = 6
}

/// Per-point diagnostics (Swift `TransformExtra`, JS `extra`). Each property is `nil` where the
/// JS `extra` object would not have the key.
@objc(MGRTransformExtra)
public final class MGRTransformExtra: NSObject {
    @objc public internal(set) var inside: NSNumber?
    @objc public internal(set) var flippedTriangle: NSNumber?
    @objc public internal(set) var orientationOutlier: NSNumber?
    @objc public internal(set) var usedFallbackTPS: NSNumber?

    @objc public override init() { super.init() }

    init(_ e: TransformExtra) {
        super.init()
        set(e)
    }

    func set(_ e: TransformExtra) {
        inside = e.inside.map { NSNumber(value: $0) }
        flippedTriangle = e.flippedTriangle.map { NSNumber(value: $0) }
        orientationOutlier = e.orientationOutlier.map { NSNumber(value: $0) }
        usedFallbackTPS = e.usedFallbackTPS.map { NSNumber(value: $0) }
    }

    public override var description: String {
        "<MGRTransformExtra inside=\(inside?.description ?? "nil") flippedTriangle=\(flippedTriangle?.description ?? "nil") orientationOutlier=\(orientationOutlier?.description ?? "nil") usedFallbackTPS=\(usedFallbackTPS?.description ?? "nil")>"
    }
}

/// Error codes in `ManpoGeorefErrorDomain`.
@objc(MGRErrorCode)
public enum MGRErrorCode: Int {
    case insufficientControlPoints = 1
    case singularMatrix = 2
    case controlPointCountMismatch = 3
    case noTriangles = 4
    case math = 5
    case illegalArgument = 6
    case invalidArgument = 7
}

func mgrNSError(_ error: Error) -> NSError {
    let code: MGRErrorCode
    var info: [String: Any] = [:]
    switch error {
    case let e as InsufficientControlPointsError:
        code = .insufficientControlPoints
        info["required"] = e.required
        info["actual"] = e.actual
    case is SingularMatrixError: code = .singularMatrix
    case GeorefError.controlPointCountMismatch: code = .controlPointCountMismatch
    case GeorefError.noTriangles: code = .noTriangles
    case GeorefError.math: code = .math
    case GeorefError.illegalArgument: code = .illegalArgument
    default: code = .invalidArgument
    }
    info[NSLocalizedDescriptionKey] = (error as? LocalizedError)?.errorDescription ?? "\(error)"
    return NSError(domain: MGRGeoreferencer.errorDomain, code: code.rawValue, userInfo: info)
}

private let cgPointObjCType = "{CGPoint=dd}"

@inline(__always) func mgrPoint(_ v: NSValue) -> Point2D {
    var p = CGPoint.zero
    #if canImport(Darwin)
    v.getValue(&p, size: MemoryLayout<CGPoint>.size)
    #else // only reached by the Linux compile check of this file
    v.getValue(&p)
    #endif
    return Point2D(Double(p.x), Double(p.y))
}

@inline(__always) func mgrValue(_ p: Point2D) -> NSValue {
    var c = CGPoint(x: CGFloat(p.x), y: CGFloat(p.y))
    return NSValue(bytes: &c, objCType: cgPointObjCType)
}

/// Objective-C wrapper around `PointGeoreferencer`. Thread-safe.
///
///     MGRGeoreferencer *g = [[MGRGeoreferencer alloc] initWithControlPoints1:geo
///                                controlPoints2:pixels crs1:MGRCrsGeographic crs2:MGRCrsSimple error:&err];
///     CGPoint px;
///     MGRTransformExtra *extra = [MGRTransformExtra new];
///     if ([g transformPoint:CGPointMake(lon, lat) method:MGRTransformMethodAffineTINFallbackTPS
///                   inverse:NO result:&px extra:extra error:&err]) { ... }
@objc(MGRGeoreferencer)
public final class MGRGeoreferencer: NSObject {
    /// Error domain of every `NSError` thrown by this class (`ManpoGeorefErrorDomain`); codes are `MGRErrorCode`.
    @objc public static let errorDomain = "ManpoGeorefErrorDomain"

    /// The underlying Swift georeferencer.
    public let georeferencer: PointGeoreferencer

    /// - Parameters:
    ///   - controlPoints1: `NSValue`-wrapped `CGPoint`s in CRS1 (`[NSValue valueWithCGPoint:]`).
    ///   - controlPoints2: the corresponding points in CRS2.
    @objc public init(controlPoints1: [NSValue], controlPoints2: [NSValue], crs1: MGRCrs, crs2: MGRCrs) throws {
        do {
            georeferencer = try PointGeoreferencer(ctrlPts1: controlPoints1.map(mgrPoint), ctrlPts2: controlPoints2.map(mgrPoint),
                                                   crs1: crs1.crs, crs2: crs2.crs)
        } catch { throw mgrNSError(error) }
        super.init()
    }

    /// Flat-array initializer: `xy1`/`xy2` hold `count` interleaved `x, y` pairs.
    @objc public init(coordinates1 xy1: UnsafePointer<Double>, coordinates2 xy2: UnsafePointer<Double>, count: Int,
                      crs1: MGRCrs, crs2: MGRCrs) throws {
        let p1 = (0..<Swift.max(count, 0)).map { Point2D(xy1[2 * $0], xy1[2 * $0 + 1]) }
        let p2 = (0..<Swift.max(count, 0)).map { Point2D(xy2[2 * $0], xy2[2 * $0 + 1]) }
        do {
            georeferencer = try PointGeoreferencer(ctrlPts1: p1, ctrlPts2: p2, crs1: crs1.crs, crs2: crs2.crs)
        } catch { throw mgrNSError(error) }
        super.init()
    }

    /// Builds the TINs now so the first transform is fast (JS `precompute()`).
    @objc public func precompute() throws {
        do { try georeferencer.precompute() } catch { throw mgrNSError(error) }
    }

    @objc public var controlPointCount: Int { georeferencer.ctrlPts1.count }

    private func run(_ p: Point2D, _ method: MGRTransformMethod, _ inverse: Bool, _ e: inout TransformExtra) throws -> Point2D {
        let g = georeferencer
        switch (method, inverse) {
        case (.affineTINFallbackTPS, false): return try g.georefAffineWithTINFallbackTPS(p, extra: &e)
        case (.affineTINFallbackTPS, true): return try g.georefInverseAffineWithTINFallbackTPS(p, extra: &e)
        case (.affineTIN, false): return try g.georefAffineWithTIN(p, extra: &e)
        case (.affineTIN, true): return try g.georefInverseAffineWithTIN(p, extra: &e)
        case (.tps, false): return try g.georefTPS(p)
        case (.tps, true): return try g.georefInverseTPS(p)
        case (.polynomial1, _), (.polynomial2, _), (.polynomial3, _):
            let order = PolynomialOrder(rawValue: method.rawValue - MGRTransformMethod.polynomial1.rawValue + 1)!
            return inverse ? try g.georefInversePolynomial(p, order: order) : try g.georefPolynomial(p, order: order)
        case (.affineTriangleContains, _):
            let r = inverse ? try g.georefInverseAffineWithTriangleContains(p, extra: &e)
                : try g.georefAffineWithTriangleContains(p, extra: &e)
            guard let r else { throw GeorefError.illegalArgument("triangle-contains methods are disabled (tinOnly)") }
            return r
        }
    }

    /// Transforms one point. `inverse == NO` maps CRS1 → CRS2.
    /// - Parameters:
    ///   - result: receives the transformed point.
    ///   - extra: optional; filled with the per-point diagnostics.
    @objc(transformPoint:method:inverse:result:extra:error:)
    public func transform(_ point: CGPoint, method: MGRTransformMethod, inverse: Bool,
                          result: UnsafeMutablePointer<CGPoint>, extra: MGRTransformExtra?) throws {
        var e = TransformExtra()
        do {
            let r = try run(Point2D(Double(point.x), Double(point.y)), method, inverse, &e)
            result.pointee = CGPoint(x: CGFloat(r.x), y: CGFloat(r.y))
            extra?.set(e)
        } catch { throw mgrNSError(error) }
    }

    /// Transforms an array of `NSValue`-wrapped `CGPoint`s. If `extras` is given it is replaced
    /// with one `MGRTransformExtra` per point.
    @objc(transformPoints:method:inverse:extras:error:)
    public func transform(_ points: [NSValue], method: MGRTransformMethod, inverse: Bool,
                          extras: NSMutableArray?) throws -> [NSValue] {
        var out = [NSValue]()
        out.reserveCapacity(points.count)
        extras?.removeAllObjects()
        do {
            for v in points {
                var e = TransformExtra()
                out.append(mgrValue(try run(mgrPoint(v), method, inverse, &e)))
                extras?.add(MGRTransformExtra(e))
            }
        } catch { throw mgrNSError(error) }
        return out
    }

    /// Bulk transform of `count` interleaved `x, y` pairs from `input` into `output` (may alias).
    /// `insideFlags`, if non-NULL, receives one `inside` flag per point (NO when not reported).
    @objc(transformCoordinates:output:count:method:inverse:insideFlags:error:)
    public func transformCoordinates(_ input: UnsafePointer<Double>, output: UnsafeMutablePointer<Double>, count: Int,
                                     method: MGRTransformMethod, inverse: Bool,
                                     insideFlags: UnsafeMutablePointer<ObjCBool>?) throws {
        do {
            for i in 0..<Swift.max(count, 0) {
                var e = TransformExtra()
                let r = try run(Point2D(input[2 * i], input[2 * i + 1]), method, inverse, &e)
                output[2 * i] = r.x
                output[2 * i + 1] = r.y
                insideFlags?[i] = ObjCBool(e.inside ?? false)
            }
        } catch { throw mgrNSError(error) }
    }
}
#endif
