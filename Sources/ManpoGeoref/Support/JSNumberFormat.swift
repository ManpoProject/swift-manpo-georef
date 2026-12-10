/// JavaScript's `Number.prototype.toString()` (ECMAScript Number::toString, radix 10), used where
/// the JS library interpolates numbers into error messages, so the messages are identical.
///
/// Both JS and Swift print the shortest digit string that round-trips; only the layout differs
/// (JS: `0.00001`, `1e-7`, `1e+21`, `0`; Swift: `1e-05`, `1e-07`, `1e+21`, `0.0`).
enum JSNumberFormat {
    static func string(_ v: Double) -> String {
        if v.isNaN { return "NaN" }
        if v == 0 { return "0" } // +0 and -0
        if v.isInfinite { return v < 0 ? "-Infinity" : "Infinity" }
        let sign = v < 0 ? "-" : ""
        // Shortest round-trip digits from Swift, e.g. "1.2345e-05", "123.45", "1e+20".
        var text = "\(Swift.abs(v))"
        var exp10 = 0
        if let e = text.firstIndex(where: { $0 == "e" || $0 == "E" }) {
            exp10 = Int(text[text.index(after: e)...])!
            text = String(text[..<e])
        }
        // text is now "ddd.ddd"; split into digits and decimal-point position
        let parts = text.split(separator: ".", omittingEmptySubsequences: false)
        let intPart = String(parts[0])
        let fracPart = parts.count > 1 ? String(parts[1]) : ""
        var digits = intPart + fracPart
        var pointPos = intPart.count + exp10 // value = 0.digits × 10^pointPos
        // normalise: strip leading zeros (adjusting the point) and trailing zeros
        while digits.hasPrefix("0") && digits.count > 1 {
            digits.removeFirst()
            pointPos -= 1
        }
        while digits.hasSuffix("0") && digits.count > 1 { digits.removeLast() }
        let k = digits.count
        let n = pointPos
        if k <= n && n <= 21 {
            return sign + digits + String(repeating: "0", count: n - k)
        }
        if 0 < n && n <= 21 {
            let i = digits.index(digits.startIndex, offsetBy: n)
            return sign + digits[..<i] + "." + digits[i...]
        }
        if -6 < n && n <= 0 {
            return sign + "0." + String(repeating: "0", count: -n) + digits
        }
        let e = n - 1
        let mant = k == 1 ? digits : String(digits.first!) + "." + digits.dropFirst()
        return sign + mant + "e" + (e >= 0 ? "+" : "-") + String(Swift.abs(e))
    }
}
