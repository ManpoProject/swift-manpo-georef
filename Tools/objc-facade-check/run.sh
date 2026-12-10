#!/usr/bin/env bash
# Exercises the Objective-C facade's logic on Linux, where `@objc` is unavailable:
# copies the package to a temp dir, strips the `#if canImport(ObjectiveC)` guard and the
# `@objc` attributes, and runs FacadeSmoke.swift against it. On Apple platforms the real
# facade is compiled by a normal `swift build` (see .github/workflows/ci.yml).
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
root="$(cd "$here/../.." && pwd)"
work="$(mktemp -d)"
trap 'rm -rf "$work"' EXIT
cp -r "$root/Package.swift" "$root/Sources" "$work/"
mkdir -p "$work/Tests/ManpoGeorefTests/Fixtures"
touch "$work/Tests/ManpoGeorefTests/Fixtures/.keep"
cp "$here/FacadeSmoke.swift" "$work/Tests/ManpoGeorefTests/"
f="$work/Sources/ManpoGeoref/ObjC/MGRGeoreferencer.swift"
# drop the first `#if canImport(ObjectiveC)` and the last `#endif`, then every @objc / @objc(Name) attribute
last=$(grep -n '^#endif' "$f" | tail -1 | cut -d: -f1)
sed -i -e "${last}d" "$f"
sed -i -e '0,/^#if canImport(ObjectiveC)$/{/^#if canImport(ObjectiveC)$/d}' "$f"
sed -i -E 's/@objc(\([^)]*\))?[[:space:]]*//g' "$f"
cd "$work" && swift test
