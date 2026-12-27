"""Build the arXiv submission package from paper.tex, and test-build it.

arXiv makes the TeX source of a paper public, so the package has no comments: they hold notes and TODOs for the
author. The date line is emptied (arXiv shows its own dates), and the supplement goes in anc/ as an ancillary file.

Usage, from writeup/, after paper.pdf and supplement.pdf are built:
    python -X utf8 make_arxiv.py
Output:
    arxiv/                      the package as a folder
    arxiv_submission.tar.gz     the same, to upload to arXiv
    arxiv_test/                 a copy compiled with pdflatex, as a check (paper.pdf there is what arXiv will show)
"""
import pathlib
import re
import shutil
import subprocess
import sys
import tarfile

HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE / "arxiv"
TEST = HERE / "arxiv_test"
TAR = HERE / "arxiv_submission.tar.gz"
MAIN = "paper.tex"
DATE_LINE = re.compile(r"^\\date\{[^}]*\}$", re.MULTILINE)
NO_DATE = r"\date{}"
FORBIDDEN = ["TODO", "DRAFT", "Draft", "NOTES.md"]


def comment_start(line):
    """Index of the first % that starts a comment (not escaped as \\%), or -1."""
    i = 0
    while i < len(line):
        c = line[i]
        if c == "\\":
            i += 2
            continue
        if c == "%":
            return i
        i += 1
    return -1


def strip_comments(text):
    """Remove all comments.

    A line that is only a comment is dropped. A comment after text is cut, but its % is kept, because a % at the
    end of a line also suppresses the space that the line end would make.
    """
    out = []
    for line in text.splitlines():
        pos = comment_start(line)
        if pos < 0:
            out.append(line.rstrip())
        elif line[:pos].strip() == "":
            continue
        else:
            out.append(line[: pos + 1])
    return "\n".join(out) + "\n"


def inputs(text):
    """Files named in \\input{...}, in order."""
    return re.findall(r"\\input\{([^}]+)\}", text)


def collect(name, seen):
    """The main file and everything it inputs, recursively."""
    if name in seen:
        return
    seen.append(name)
    text = (HERE / name).read_text(encoding="utf-8")
    for sub in inputs(strip_comments(text)):
        collect(sub if sub.endswith(".tex") else sub + ".tex", seen)


def build():
    if OUT.exists():
        shutil.rmtree(OUT)
    files = []
    collect(MAIN, files)
    for name in files:
        text = strip_comments((HERE / name).read_text(encoding="utf-8"))
        if name == MAIN:
            text, count = DATE_LINE.subn(lambda m: NO_DATE, text)
            if count != 1:
                sys.exit(f"expected one \\date{{...}} line in {MAIN}, found {count}")
        for word in FORBIDDEN:
            if word in text:
                sys.exit(f"{name}: '{word}' is still in the text")
        for i, line in enumerate(text.splitlines(), 1):
            pos = comment_start(line)
            if pos >= 0 and line[pos + 1 :].strip():
                sys.exit(f"{name}:{i}: a comment is left")
        dest = OUT / name
        dest.parent.mkdir(parents=True, exist_ok=True)
        dest.write_text(text, encoding="utf-8", newline="\n")
    (OUT / "anc").mkdir()
    shutil.copy2(HERE / "supplement.pdf", OUT / "anc" / "supplement.pdf")
    with tarfile.open(TAR, "w:gz") as tar:
        for path in sorted(OUT.rglob("*")):
            if path.is_file():
                tar.add(path, arcname=path.relative_to(OUT).as_posix())
    print("package:", ", ".join(files), "+ anc/supplement.pdf")
    print("archive:", TAR.name, TAR.stat().st_size, "bytes")


def test():
    if TEST.exists():
        shutil.rmtree(TEST)
    shutil.copytree(OUT, TEST)
    for _ in range(3):
        subprocess.run(["pdflatex", "-interaction=nonstopmode", "--disable-installer", MAIN], cwd=TEST,
                       stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    log = (TEST / "paper.log").read_text(encoding="latin-1")
    errors = [l for l in log.splitlines() if l.startswith("! ")]
    warnings = [l for l in log.splitlines() if "undefined" in l or "multiply defined" in l or "Overfull" in l]
    pages = re.search(r"Output written on paper\.pdf \((\d+) pages", log)
    print("test build:", "errors", len(errors), "| undefined/multiply/overfull", len(warnings),
          "| pages", pages.group(1) if pages else "none")
    for l in errors + warnings:
        print("  ", l)
    return not errors and not warnings and pages


if __name__ == "__main__":
    build()
    sys.exit(0 if test() else 1)
