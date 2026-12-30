"""Validate Markdown hygiene, math delimiter balance, header structure, and leak scan."""
from __future__ import annotations

import json
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from guard import enforce_no_optimize

enforce_no_optimize()

REQUIRED_HEADERS = [
    "### Problem",
    "### Which open part does this address?",
    "### Earlier submissions this builds on",
    "### Result",
    "### Claim",
    "### Checker verdict",
    "### Materials",
    "### AI trajectory",
    "### Sources used",
    "### Tools used",
    "### AI models and settings",
    "### Harness",
    "### Approximate AI working time",
    "### Tokens or cost",
    "### Contributors",
    "### Notes",
    "### Confirmation",
    "### Credit consent",
]

LEAK_PATTERNS = [
    r"/pscratch/",
    r"/global/homes/",
    r"/home/xhuang",
    r"ghp_[A-Za-z0-9]{20,}",
    r"github_pat_[A-Za-z0-9_]{20,}",
    r"AIza[A-Za-z0-9_\-]{20,}",
    r"sk-[A-Za-z0-9]{20,}",
]


def check_math_balance(text: str, label: str) -> None:
    # Strip fenced code blocks and inline code spans before counting $ / $$
    cleaned = re.sub(r"```.*?```", "", text, flags=re.S)
    cleaned = re.sub(r"`[^`\n]*`", "", cleaned)
    # Reject blockquote math fences like > ```math
    assert not re.search(r"^>\s*```math", text, flags=re.M), f"{label}: forbidden '> ```math'"
    # Count $$ (unescaped)
    dd = len(re.findall(r"(?<!\\)\$\$", cleaned))
    assert dd % 2 == 0, f"{label}: unbalanced $$ ({dd})"
    cleaned_no_dd = re.sub(r"(?<!\\)\$\$", "", cleaned)
    sd = len(re.findall(r"(?<!\\)\$", cleaned_no_dd))
    assert sd % 2 == 0, f"{label}: unbalanced $ ({sd})"


def check_leaks(repo: Path) -> int:
    hits = 0
    for p in sorted(repo.rglob("*")):
        if not p.is_file():
            continue
        rel = p.relative_to(repo).as_posix()
        if rel.startswith(".git/") or rel == "cpp/verify_pc1543":
            continue
        # Never leak scan this script's own regex literal list
        if rel == "scripts/check_md_hygiene.py":
            continue
        try:
            txt = p.read_text(errors="ignore")
        except Exception:
            continue
        for pat in LEAK_PATTERNS:
            if re.search(pat, txt):
                print(f"LEAK HIT in {rel}: {pat}", file=sys.stderr)
                hits += 1
    return hits


def check_issue_body(issue_path: Path, ref_tail: str | None = None) -> None:
    text = issue_path.read_text()
    headers = re.findall(r"^### .*", text, flags=re.M)
    assert headers == REQUIRED_HEADERS, f"Header mismatch: got {len(headers)} -> {headers}"
    assert not re.search(r"^#### ", text, flags=re.M), "Nested #### header forbidden"
    assert not re.search(r"^>+\s*### ", text, flags=re.M), "Quoted/nested ### header forbidden"
    check_math_balance(text, issue_path.name)
    # Check no forbidden patterns in issue text
    for pat in LEAK_PATTERNS:
        assert not re.search(pat, text), f"Leak in {issue_path.name}: {pat}"
    # Check exact tail (Contributors / Confirmation / Credit consent) if ref provided
    if ref_tail is not None:
        ref_contrib = ref_tail[: ref_tail.index("### Notes")].strip()
        ref_conf = ref_tail[ref_tail.index("### Confirmation") :]
        got_contrib = text[text.index("### Contributors") : text.index("### Notes")].strip()
        got_conf = text[text.index("### Confirmation") :]
        assert got_contrib == ref_contrib, f"Contributors mismatch:\n{got_contrib!r}\nvs\n{ref_contrib!r}"
        assert got_conf == ref_conf, f"Confirmation/Credit consent tail mismatch:\n{got_conf!r}\nvs\n{ref_conf!r}"


def main() -> None:
    repo = Path(__file__).resolve().parent.parent
    for md in ("README.md", "proof.md", "log.md"):
        p = repo / md
        if p.exists():
            check_math_balance(p.read_text(), md)
    leaks = check_leaks(repo)
    assert leaks == 0, f"LEAK_HITS={leaks}"
    if len(sys.argv) >= 2 and sys.argv[1] == "--issue":
        issue_p = Path(sys.argv[2])
        ref_tail = None
        if len(sys.argv) >= 4:
            ref_body = json.loads(Path(sys.argv[3]).read_text())["body"]
            ref_tail = ref_body[ref_body.index("### Contributors") :]
        check_issue_body(issue_p, ref_tail)
        print(f"ISSUE HYGIENE PASS: {issue_p.name} (18 headers, balanced math, exact tail)")
    print(f"MD HYGIENE PASS: LEAK_HITS={leaks}")


if __name__ == "__main__":
    main()
