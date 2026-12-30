#!/bin/bash
# Compile the glue code together with the CONRAD classes it needs, then run it.
#   phantom/run.sh <MainClass> [args...]      (relative paths must contain a "/")
# Set JAVA_HOME (JDK 11 or newer) and CONRAD_HOME to override the defaults.
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
conrad="${CONRAD_HOME:-$here/../CONRAD}"
build="$here/build"
java_home="${JAVA_HOME:-/opt/homebrew/opt/openjdk@17}"
mkdir -p "$build/classes"

# phantom/lib comes first so that its JOCL replaces the one shipped with CONRAD.
cp="$(find "$here/lib" -name '*.jar' | sort | tr '\n' ':')"
cp+="$(find "$conrad/lib" "$conrad/plugins" -name '*.jar' \
        ! -name 'jocl*' ! -name 'gluegen*' | sort | tr '\n' ':')"

# macOS keeps OpenCL only in the dyld cache; JOCL needs a library file it can open by name.
if [[ "$(uname)" == Darwin && ! -f "$build/libOpenCL.dylib" ]]; then
  clang -dynamiclib -arch arm64 -arch x86_64 -Wl,-reexport_framework,OpenCL \
        -install_name @rpath/libOpenCL.dylib -o "$build/libOpenCL.dylib"
fi

if [[ ! -f "$build/stamp" || -n "$(find "$here/src" "$conrad/src/edu/stanford/rsl/conrad" \
        \( -name '*.java' -o -name '*.cl' \) -newer "$build/stamp" -print -quit)" ]]; then
  # Materials are loaded by name from XML, so javac cannot discover those classes itself.
  # CONRAD mixes ISO-8859-1 and UTF-8 sources; only comments are affected.
  "$java_home/bin/javac" -encoding ISO-8859-1 -nowarn -proc:none -implicit:class \
      -sourcepath "$conrad/src" -cp "$cp" -d "$build/classes" \
      $(find "$here/src" "$conrad/src/edu/stanford/rsl/conrad/physics/materials" -name '*.java') 2> "$build/javac.log" \
    || { grep -A3 error: "$build/javac.log" >&2; exit 1; }
  touch "$build/stamp"
fi

main="$1"; shift
# CONRAD looks for its material database below the working directory, so run there.
args=()
for a in "$@"; do [[ "$a" == */* && "$a" != /* ]] && a="$PWD/$a"; args+=("$a"); done
cd "$conrad"
exec "$java_home/bin/java" ${JAVA_OPTS:-} -Xmx6g -Djava.awt.headless=true \
     -Djava.library.path="$build" -cp "$build/classes:$conrad/src:$cp" "$main" "${args[@]}"
