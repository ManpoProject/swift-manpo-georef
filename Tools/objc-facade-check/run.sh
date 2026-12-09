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
python3 - "$work/Sources/ManpoGeoref/ObjC/MGRGeoreferencer.swift" <<'PY'
import re, sys
p = sys.argv[1]
s = open(p).read()
s = s.replace('#if canImport(ObjectiveC)\n', '', 1)
s = s[:s.rstrip().rfind('#endif')]
s = re.sub(r'@objc(\([^)]*\))?\s*', '', s)
open(p, 'w').write(s)
PY
cd "$work" && swift test
