import Foundation

/// Converts degrees to radians (JS `degsToRads`).
@inlinable public func degsToRads(_ deg: Double) -> Double { (deg * Double.pi) / 180.0 }

/// Converts radians to degrees (JS `radsToDegs`).
@inlinable public func radsToDegs(_ rad: Double) -> Double { rad * 180 / Double.pi }

/// Result of `ProjectionLib.wgs84ToUTM` (JS `{ x, y, zone, isNorthernHemisphere }`).
public struct UTMCoordinate: Hashable, Sendable, Codable {
    /// Easting in metres.
    public var x: Double
    /// Northing in metres (with the 10 000 km false northing in the southern hemisphere).
    public var y: Double
    public var zone: Int
    public var isNorthernHemisphere: Bool
}

/// Lightweight map projection utilities (JS `ProjectionLib`): WGS84 ⇄ UTM, using the same
/// series expansion as the JS library, so results agree bit for bit.
public enum ProjectionLib {
    // WGS84 ellipsoid constants
    public static let a = 6378137.0
    public static let f = 1 / 298.257223563
    public static let b = a * (1 - f)
    public static let e = JSMath.sqrt(1 - (b * b) / (a * a))
    public static let e0 = e / JSMath.sqrt(1 - e * e)

    /// UTM scale factor.
    public static let k0 = 0.9996

    /// Standard UTM zone (1–60) for a longitude in degrees (JS `getUTMZone`).
    /// For a non-finite longitude JS returns `NaN`; Swift returns 0 (an invalid zone) instead of trapping.
    public static func getUTMZone(_ lon: Double) -> Int {
        let z = ((lon + 180) / 6).rounded(.down)
        guard z.isFinite, Swift.abs(z) < 1e15 else { return 0 }
        return Int(z) + 1
    }

    /// WGS84 longitude/latitude → UTM easting/northing (JS `wgs84ToUTM`).
    /// - Parameter zone: forced UTM zone; `nil` (or 0, as in JS) computes it from `lon`.
    public static func wgs84ToUTM(lon: Double, lat: Double, zone: Int? = nil) -> UTMCoordinate {
        let zone = (zone == nil || zone == 0) ? getUTMZone(lon) : zone!
        let lonOrigin = Double((zone - 1) * 6 - 180 + 3) // central meridian
        let lonOriginRad = degsToRads(lonOrigin)
        let latRad = degsToRads(lat)
        let lonRad = degsToRads(lon)

        let N = a / JSMath.sqrt(1 - e * e * JSMath.sin(latRad) * JSMath.sin(latRad))
        let T = JSMath.tan(latRad) * JSMath.tan(latRad)
        let C = e0 * e0 * JSMath.cos(latRad) * JSMath.cos(latRad)
        let A = (lonRad - lonOriginRad) * JSMath.cos(latRad)

        let e4 = JSMath.pow(e, 4), e6 = JSMath.pow(e, 6)
        let m1 = (1 - e * e / 4 - 3 * e4 / 64 - 5 * e6 / 256) * latRad
        let m2 = (3 * e * e / 8 + 3 * e4 / 32 + 45 * e6 / 1024) * JSMath.sin(2 * latRad)
        let m3 = (15 * e4 / 256 + 45 * e6 / 1024) * JSMath.sin(4 * latRad)
        let m4 = (35 * e6 / 3072) * JSMath.sin(6 * latRad)
        let M = a * (m1 - m2 + m3 - m4)

        let eastingSeries = A + (1 - T + C) * A * A * A / 6
            + (5 - 18 * T + T * T + 72 * C - 58 * e0 * e0) * JSMath.pow(A, 5) / 120
        let easting = k0 * N * eastingSeries + 500000.0

        let northingSeries = A * A / 2 + (5 - T + 9 * C + 4 * C * C) * JSMath.pow(A, 4) / 24
            + (61 - 58 * T + T * T + 600 * C - 330 * e0 * e0) * JSMath.pow(A, 6) / 720
        var northing = k0 * (M + N * JSMath.tan(latRad) * northingSeries)
        if lat < 0 {
            northing += 10000000.0 // 10 million meter offset for southern hemisphere
        }

        return UTMCoordinate(x: easting, y: northing, zone: zone, isNorthernHemisphere: lat >= 0)
    }

    /// UTM easting/northing → WGS84 `[lon, lat]` (JS `utmToWGS84`).
    public static func utmToWGS84(x xIn: Double, y yIn: Double, zone: Int, isNorthernHemisphere: Bool) -> Point2D {
        let x = xIn - 500000.0
        var y = yIn
        if !isNorthernHemisphere {
            y -= 10000000.0
        }

        let lonOrigin = Double((zone - 1) * 6 - 180 + 3)
        let e1 = (1 - JSMath.sqrt(1 - e * e)) / (1 + JSMath.sqrt(1 - e * e))

        let M = y / k0
        let e4 = JSMath.pow(e, 4), e6 = JSMath.pow(e, 6)
        let mu = M / (a * (1 - e * e / 4 - 3 * e4 / 64 - 5 * e6 / 256))

        let e1_3 = JSMath.pow(e1, 3), e1_4 = JSMath.pow(e1, 4)
        let phi1Rad = mu + (3 * e1 / 2 - 27 * e1_3 / 32) * JSMath.sin(2 * mu)
            + (21 * e1 * e1 / 16 - 55 * e1_4 / 32) * JSMath.sin(4 * mu)
            + (151 * e1_3 / 96) * JSMath.sin(6 * mu)
            + (1097 * e1_4 / 512) * JSMath.sin(8 * mu)

        let N1 = a / JSMath.sqrt(1 - e * e * JSMath.sin(phi1Rad) * JSMath.sin(phi1Rad))
        let T1 = JSMath.tan(phi1Rad) * JSMath.tan(phi1Rad)
        let C1 = e0 * e0 * JSMath.cos(phi1Rad) * JSMath.cos(phi1Rad)
        let R1 = a * (1 - e * e) / JSMath.pow(1 - e * e * JSMath.sin(phi1Rad) * JSMath.sin(phi1Rad), 1.5)
        let D = x / (N1 * k0)

        let latSeries = D * D / 2
            - (5 + 3 * T1 + 10 * C1 - 4 * C1 * C1 - 9 * e0 * e0) * JSMath.pow(D, 4) / 24
            + (61 + 90 * T1 + 298 * C1 + 45 * T1 * T1 - 252 * e0 * e0 - 3 * C1 * C1) * JSMath.pow(D, 6) / 720
        var lat = phi1Rad - (N1 * JSMath.tan(phi1Rad) / R1) * latSeries
        lat = radsToDegs(lat)

        var lon = (D - (1 + 2 * T1 + C1) * JSMath.pow(D, 3) / 6
            + (5 - 2 * C1 + 28 * T1 - 3 * C1 * C1 + 8 * e0 * e0 + 24 * T1 * T1) * JSMath.pow(D, 5) / 120)
            / JSMath.cos(phi1Rad)
        lon = lonOrigin + radsToDegs(lon)

        return Point2D(lon, lat)
    }
}
