"""The scripts in app/static must not tread on each other.

They are plain <script> tags, not modules, so every one of them shares a
single global scope. A function declared at the top level of two files does
not raise anything: the one that loads last silently replaces the other.
That is exactly what happened once — map.js and trace.js both declared
draw(), and because trace.js is only included when a construct has a
sequencing read, uploading an .ab1 file made the plasmid map stop drawing
and sit on "Loading…" for ever, with nothing in the console.

So each file is wrapped in a function, and this checks that it stays that
way, and that no name escapes into the global scope twice.
"""

import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
STATIC = ROOT / "app" / "static"

# the vendored libraries are somebody else's minified bundles and are left
# alone; they already keep to themselves
VENDORED = {"3Dmol-min.js", "seqviz.min.js"}

DECLARATION = re.compile(
    r"^(?:async\s+)?(?:function|const|let|var|class)\s+([A-Za-z_$][\w$]*)",
    re.M)


def check(label, condition, detail=""):
    if condition:
        print(f"  ok   {label}" + (f" — {detail}" if detail else ""))
    else:
        print(f"  FAIL {label}" + (f" — {detail}" if detail else ""))
        raise AssertionError(label)


def main() -> int:
    ours = sorted(p for p in STATIC.glob("*.js") if p.name not in VENDORED)
    check("there are scripts to check", len(ours) >= 3,
          ", ".join(p.name for p in ours))

    print("every script keeps its names to itself:")
    exported: dict[str, list[str]] = {}
    for path in ours:
        text = path.read_text()
        body = re.sub(r"\A(?:\s|/\*.*?\*/|//[^\n]*\n)+", "", text, flags=re.S)
        check(f"{path.name} opens with the wrapper",
              body.startswith("(function"),
              "an unwrapped file puts every name it declares into the one "
              "scope all of these scripts share")
        check(f"{path.name} closes it", text.rstrip().endswith("})();"))

        # names declared at column 0 inside the wrapper are still local to
        # it; what matters is that the wrapper is there at all, so the only
        # thing that can collide is an explicit window.* assignment
        globals_set = re.findall(r"^\s*window\.([A-Za-z_$][\w$]*)\s*=",
                                 text, re.M)
        exported[path.name] = globals_set

    seen: dict[str, str] = {}
    clashes = []
    for name, names in exported.items():
        for symbol in names:
            if symbol in seen:
                clashes.append(f"{symbol} ({seen[symbol]} and {name})")
            seen[symbol] = name
    check("no two scripts put the same name on window", not clashes,
          "; ".join(clashes) or
          ", ".join(f"{k}: {', '.join(v)}" for k, v in exported.items() if v))

    print("and the names they used to share are gone from the global scope:")
    for path in ours:
        text = path.read_text()
        wrapper = text.index("(function () {")
        before = text[:wrapper]
        stray = DECLARATION.findall(before)
        check(f"nothing is declared before the wrapper in {path.name}",
              not stray, ", ".join(stray))

    print()
    print("all static script tests passed")
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except AssertionError:
        sys.exit(1)
