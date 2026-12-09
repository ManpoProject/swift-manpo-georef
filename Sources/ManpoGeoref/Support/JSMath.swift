import Foundation

/// The exact numeric semantics of JavaScript's `Math.*` functions as implemented by V8
/// (the engine behind Node.js and Chrome), so that this port reproduces the reference JS
/// library bit for bit on every platform.
///
/// V8 does not use the platform libm: its transcendental functions are a port of fdlibm
/// (`src/base/ieee754.cc`, see `FDLibm.swift`), and `Math.hypot` is a Torque builtin that
/// normalises by the largest argument and uses Kahan summation. glibc and Apple's libm
/// differ from both in the last bit for a few percent of inputs, so every call site in
/// this package that mirrors a JS `Math.*` call goes through here instead of Foundation.
public enum JSMath {
    // V8's fdlibm port (`v8::base::ieee754`), bit-exact; see FDLibm.swift.
    @inline(__always) public static func sin(_ x: Double) -> Double { FDLibm.sin(x) }
    @inline(__always) public static func cos(_ x: Double) -> Double { FDLibm.cos(x) }
    @inline(__always) public static func tan(_ x: Double) -> Double { FDLibm.tan(x) }
    @inline(__always) public static func asin(_ x: Double) -> Double { FDLibm.asin(x) }
    @inline(__always) public static func acos(_ x: Double) -> Double { FDLibm.acos(x) }
    @inline(__always) public static func atan(_ x: Double) -> Double { FDLibm.atan(x) }
    @inline(__always) public static func atan2(_ y: Double, _ x: Double) -> Double { FDLibm.atan2(y, x) }
    @inline(__always) public static func atanh(_ x: Double) -> Double { FDLibm.atanh(x) }
    @inline(__always) public static func log(_ x: Double) -> Double { FDLibm.log(x) }
    @inline(__always) public static func log1p(_ x: Double) -> Double { FDLibm.log1p(x) }
    @inline(__always) public static func cbrt(_ x: Double) -> Double { FDLibm.cbrt(x) }
    /// `Math.pow(x, y)` and the `x ** y` operator (V8 uses the same fdlibm `pow` for both).
    @inline(__always) public static func pow(_ x: Double, _ y: Double) -> Double { FDLibm.pow(x, y) }
    /// `Math.sqrt` is correctly rounded everywhere (IEEE 754 requires it).
    @inline(__always) public static func sqrt(_ x: Double) -> Double { x.squareRoot() }

    /// `Math.hypot(a, b)` with V8's algorithm (builtins/math.tq `MathHypot`).
    public static func hypot(_ a: Double, _ b: Double) -> Double {
        if a.isNaN || b.isNaN {
            if a.isInfinite || b.isInfinite { return .infinity }
            return .nan
        }
        let absA = Swift.abs(a), absB = Swift.abs(b)
        let maxV = Swift.max(absA, absB)
        if maxV == .infinity { return .infinity }
        if maxV == 0 { return 0 }
        // Kahan summation over the arguments normalised by the largest one.
        var sum = 0.0
        var compensation = 0.0
        do {
            let n = absA / maxV
            let summand = n * n - compensation
            let preliminary = sum + summand
            compensation = (preliminary - sum) - summand
            sum = preliminary
        }
        do {
            let n = absB / maxV
            let summand = n * n - compensation
            let preliminary = sum + summand
            sum = preliminary
        }
        return sum.squareRoot() * maxV
    }
}
