/*
 * GeoMath.swift
 * Swift port of Math.js from geographiclib-geodesic 2.1.1 (itself a
 * transcription of Math.hpp, Constants.hpp, and Accumulator.hpp into
 * JavaScript).
 *
 * Copyright (c) Charles Karney (2011-2021) <karney@alum.mit.edu> and licensed
 * under the MIT/X11 License.  For more information, see
 * https://geographiclib.sourceforge.io/
 *
 * This port reproduces the JavaScript operation order exactly; every JS
 * `Math.*` transcendental goes through `JSMath` so results match V8 bit for
 * bit. Only the parts needed by Geodesic.Inverse / Geodesic.Direct are ported.
 */

/// JavaScript semantics of the non-transcendental `Math.*` helpers used by
/// GeographicLib.
enum JSNum {
    /// `Math.round`: rounds half toward +infinity, keeps -0 for x in [-0.5, -0]
    /// (V8: ceil(x), minus one if that overshoots by more than 0.5).
    @inline(__always) static func round(_ x: Double) -> Double {
        if !x.isFinite { return x }
        var r = x.rounded(.up)
        if r - 0.5 > x { r -= 1 }
        return r
    }

    /// `Math.max(a, b)`: NaN-propagating; +0 is greater than -0.
    @inline(__always) static func max(_ a: Double, _ b: Double) -> Double {
        if a.isNaN || b.isNaN { return .nan }
        if a == b { return (a == 0 && a.sign == .minus) ? b : a }
        return a > b ? a : b
    }

    /// `Math.min(a, b)`: NaN-propagating; -0 is less than +0.
    @inline(__always) static func min(_ a: Double, _ b: Double) -> Double {
        if a.isNaN || b.isNaN { return .nan }
        if a == b { return (a == 0 && a.sign == .plus) ? b : a }
        return a < b ? a : b
    }

    /// ToInt32 (as used by `q & 3` in JS); only small integral values occur.
    @inline(__always) static func toInt32(_ x: Double) -> Int {
        if !x.isFinite { return 0 }
        let t = x.rounded(.towardZero)
        let m = t.truncatingRemainder(dividingBy: 4294967296)
        var i = Int64(m)
        if i < 0 { i += 4294967296 }
        if i >= 2147483648 { i -= 4294967296 }
        return Int(i)
    }
}

/// Port of `geodesic.Math`.
enum GeoMath {
    static let digits = 53
    static let epsilon: Double = JSMath.pow(0.5, Double(digits - 1))
    static let degree: Double = Double.pi / 180

    @inline(__always) static func sq(_ x: Double) -> Double { x * x }

    /// GeographicLib's own hypot (NOT Math.hypot): sqrt(x*x + y*y).
    @inline(__always) static func hypot(_ x: Double, _ y: Double) -> Double {
        JSMath.sqrt(x * x + y * y)
    }

    @inline(__always) static func cbrt(_ x: Double) -> Double { JSMath.cbrt(x) }
    @inline(__always) static func log1p(_ x: Double) -> Double { JSMath.log1p(x) }
    @inline(__always) static func atanh(_ x: Double) -> Double { JSMath.atanh(x) }

    /// `Math.abs(x) * (y < 0 || (y === 0 && 1/y < 0) ? -1 : 1)`.
    /// Note: a NaN `y` gives a positive result (unlike IEEE copysign).
    @inline(__always) static func copysign(_ x: Double, _ y: Double) -> Double {
        Swift.abs(x) * ((y < 0 || (y == 0 && 1 / y < 0)) ? -1 : 1)
    }

    /// Error-free sum: s = round(u + v), t = u + v - s.
    @inline(__always) static func sum(_ u: Double, _ v: Double) -> (s: Double, t: Double) {
        let s = u + v
        var up = s - v
        var vpp = s - up
        up -= u
        vpp -= v
        // JS: t = s ? 0 - (up + vpp) : s   (s is falsy for 0, -0, NaN)
        let t = (s != 0 && !s.isNaN) ? 0 - (up + vpp) : s
        return (s, t)
    }

    /// Evaluate a polynomial of order N with coefficients p[s...].
    @inline(__always) static func polyval(_ N: Int, _ p: [Double], _ s: Int, _ x: Double) -> Double {
        var n = N
        var i = s
        var y: Double
        if n < 0 {
            y = 0
        } else {
            y = p[i]; i += 1
        }
        n -= 1
        while n >= 0 {
            y = y * x + p[i]; i += 1
            n -= 1
        }
        return y
    }

    @inline(__always) static func angRound(_ x: Double) -> Double {
        let z = 1.0 / 16
        var y = Swift.abs(x)
        // The compiler mustn't "simplify" z - (z - y) to y
        y = y < z ? z - (z - y) : y
        return copysign(y, x)
    }

    /// JS `x %= y; return x < -y/2 ? x + y : (x < y/2 ? x : x - y);`
    @inline(__always) static func remainder(_ x: Double, _ y: Double) -> Double {
        let r = x.truncatingRemainder(dividingBy: y)
        return r < -y / 2 ? r + y : (r < y / 2 ? r : r - y)
    }

    @inline(__always) static func angNormalize(_ x: Double) -> Double {
        let y = remainder(x, 360)
        return Swift.abs(y) == 180 ? copysign(180, x) : y
    }

    @inline(__always) static func latFix(_ x: Double) -> Double {
        Swift.abs(x) > 90 ? .nan : x
    }

    static func angDiff(_ x: Double, _ y: Double) -> (d: Double, e: Double) {
        var r = sum(remainder(-x, 360), remainder(y, 360))
        r = sum(remainder(r.s, 360), r.t)
        var d = r.s
        let e = r.t
        if d == 0 || Swift.abs(d) == 180 {
            d = copysign(d, e == 0 ? y - x : -e)
        }
        return (d, e)
    }

    static func sincosd(_ x: Double) -> (s: Double, c: Double) {
        var d = x.truncatingRemainder(dividingBy: 360)
        let q = JSNum.round(d / 90)
        d -= 90 * q
        let r = d * degree
        var s = JSMath.sin(r)
        var c = JSMath.cos(r)
        if Swift.abs(d) == 45 {
            c = JSMath.sqrt(0.5)
            s = copysign(c, r)
        } else if Swift.abs(d) == 30 {
            c = JSMath.sqrt(0.75)
            s = copysign(0.5, r)
        }
        var sinx: Double, cosx: Double
        switch JSNum.toInt32(q) & 3 {
        case 0: sinx = s; cosx = c
        case 1: sinx = c; cosx = -s
        case 2: sinx = -s; cosx = -c
        default: sinx = -c; cosx = s
        }
        cosx += 0
        if sinx == 0 { sinx = copysign(sinx, x) }
        return (sinx, cosx)
    }

    static func sincosde(_ x: Double, _ t: Double) -> (s: Double, c: Double) {
        var d = x.truncatingRemainder(dividingBy: 360)
        let q = JSNum.round(d / 90)
        d = angRound((d - 90 * q) + t)
        let r = d * degree
        var s = JSMath.sin(r)
        var c = JSMath.cos(r)
        if Swift.abs(d) == 45 {
            c = JSMath.sqrt(0.5)
            s = copysign(c, r)
        } else if Swift.abs(d) == 30 {
            c = JSMath.sqrt(0.75)
            s = copysign(0.5, r)
        }
        var sinx: Double, cosx: Double
        switch JSNum.toInt32(q) & 3 {
        case 0: sinx = s; cosx = c
        case 1: sinx = c; cosx = -s
        case 2: sinx = -s; cosx = -c
        default: sinx = -c; cosx = s
        }
        cosx += 0
        if sinx == 0 { sinx = copysign(sinx, x + t) }
        return (sinx, cosx)
    }

    static func atan2d(_ yIn: Double, _ xIn: Double) -> Double {
        var y = yIn, x = xIn
        var q = 0
        if Swift.abs(y) > Swift.abs(x) { swap(&x, &y); q = 2 }
        if copysign(1, x) < 0 { x = -x; q += 1 }
        var ang = JSMath.atan2(y, x) / degree
        switch q {
        case 1: ang = copysign(180, y) - ang
        case 2: ang = 90 - ang
        case 3: ang = -90 + ang
        default: break
        }
        return ang
    }
}
