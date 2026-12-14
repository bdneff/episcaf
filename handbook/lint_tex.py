"""Lint handbook/*.tex files for VOICE.md formatting and phrasing rules."""
from pathlib import Path
import re
import sys

HANDBOOK_DIR = Path(__file__).resolve().parent
FILES = sorted(HANDBOOK_DIR.glob("*.tex"))

BANNED_SUBSTRINGS = [
    "\u2014",
    "---",
    "!",
    "`",
    "**",
]

BANNED_PATTERNS = [
    r"\bcrucially\b",
    r"\bremarkably\b",
    r"\bfundamentally\b",
    r"\bnotably\b",
    r"\belegantly\b",
    r"\bstarkly\b",
    r"\bbanking\b",
    r"\brolling into\b",
    r"\bknocking out\b",
    r"\bgovern designability\b",
    r"\bcompute spend\b",
    r"\bdelve\b",
    r"\btapestry\b",
    r"\bunderscores\b",
    r"\bunderscoring\b",
    r"\bleverages\b",
    r"\bleveraging\b",
    r"\bpivotal\b",
    r"\bseamless\b",
    r"\bgame-changing\b",
    r"\bbifurcate\b",
    r"\bsnag\b",
    r"\bembarrassingly\b",
    r"\bexplicate\b",
    r"\belucidate\b",
    r"\bcompute bill\b",
    r"\bwipe out\b",
    r"\bscrape past\b",
    r"\\begin\{itemize\}",
    r"\\begin\{enumerate\}",
]


def main() -> int:
    if not FILES:
        print("No .tex files found in", HANDBOOK_DIR)
        return 1
    issues = []
    for path in FILES:
        text = path.read_text(encoding="utf-8")
        for lineno, line in enumerate(text.splitlines(), 1):
            for sub in BANNED_SUBSTRINGS:
                if sub in line:
                    issues.append(f"{path.name}:{lineno}: banned substring {sub!r}: {line}")
            for pat in BANNED_PATTERNS:
                if re.search(pat, line, flags=re.IGNORECASE):
                    issues.append(f"{path.name}:{lineno}: banned pattern {pat}: {line}")
    if issues:
        for item in issues:
            print(item)
        return 1
    print(f"LINT OK: 0 issues across {len(FILES)} .tex file(s)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
