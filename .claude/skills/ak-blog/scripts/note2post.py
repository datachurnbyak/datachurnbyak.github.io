#!/usr/bin/env python3
"""Turn an ak-note (or any Markdown note) into a Jekyll post draft for datachurnbyak.github.io.

Subcommands
  draft   NOTE      write _drafts/<slug>.md (+ copy local images), print a short report
  scan    FILE      privacy scan only (run it again on the rewritten draft)
  publish DRAFT     move _drafts/<slug>.md -> _posts/<date>-<slug>.md and set the dates

Only the standard library is used. The site root defaults to the repo this script lives in.
"""
from __future__ import annotations

import argparse
import datetime as dt
import json
import re
import shutil
import sys
from pathlib import Path

SKILL_DIR = Path(__file__).resolve().parents[1]
DEFAULT_SITE = Path(__file__).resolve().parents[4]  # <site>/.claude/skills/ak-blog/scripts/
TZ = "-0600"  # America/Chicago, as in _config.yml (CST; good enough for post dates)
AUTHOR = "Amrit Koirala"

# --------------------------------------------------------------------------- parsing

HEADER_TOKEN = re.compile(r"^(cat:\s*\S+|#[\w.+-]+|done|##.+)$")


def split_front_matter(text: str) -> tuple[dict, str]:
    """Return (front matter dict, body). Handles the simple `key: value` front matter ak-notes use."""
    if not text.startswith("---"):
        return {}, text
    end = text.find("\n---", 3)
    if end == -1:
        return {}, text
    raw, body = text[3:end], text[end + 4:]
    fm: dict = {}
    for line in raw.splitlines():
        m = re.match(r"^([A-Za-z_][\w-]*):\s*(.*)$", line)
        if not m:
            continue
        key, val = m.group(1), m.group(2).strip()
        if len(val) >= 2 and val[0] == val[-1] and val[0] in "\"'":
            val = val[1:-1]
        fm[key] = val
    return fm, body.lstrip("\n")


def parse_header_line(body: str) -> tuple[dict, str]:
    """Read the ak-note header line (`cat: 4.2 #tag #tag2 done ##Shelf`) if it is the first line."""
    lines = body.split("\n")
    i = 0
    while i < len(lines) and not lines[i].strip():
        i += 1
    if i >= len(lines):
        return {}, body
    line = lines[i].strip()
    if not (line.startswith("cat:") or line.startswith("#")) or line.startswith("# ") or line.startswith("## "):
        return {}, body
    info: dict = {"cat": None, "tags": [], "done": False, "shelf": None}
    shelf = re.search(r"(?:^|\s)##(\S.*)$", line)
    if shelf:
        info["shelf"] = shelf.group(1).strip()
        line = line[: shelf.start()].strip()
    rest = line
    m = re.match(r"^cat:\s*(\S+)\s*(.*)$", rest)
    if m:
        info["cat"], rest = m.group(1), m.group(2)
    for tok in rest.split():
        if tok == "done":
            info["done"] = True
        elif tok.startswith("#") and len(tok) > 1:
            info["tags"].append(tok[1:])
        else:
            return {}, body  # not a header line after all
    return info, "\n".join(lines[i + 1:]).lstrip("\n")


def slugify(text: str, max_len: int = 60) -> str:
    text = re.sub(r"\(.*?\)", "", text.lower())
    text = re.sub(r"[^a-z0-9]+", "-", text).strip("-")
    if len(text) > max_len:
        text = text[:max_len].rsplit("-", 1)[0]
    return text or "post"


def plain_text(md: str) -> str:
    md = re.sub(r"`([^`]*)`", r"\1", md)
    md = re.sub(r"!\[[^\]]*\]\([^)]*\)", "", md)
    md = re.sub(r"\[([^\]]*)\]\([^)]*\)", r"\1", md)
    md = re.sub(r"[*>#]+", "", md)
    md = re.sub(r"(?<!\w)_+|_+(?!\w)", "", md)  # emphasis underscores only, keep x86_64
    return re.sub(r"\s+", " ", md).strip()


def truncate(text: str, n: int = 155) -> str:
    if len(text) <= n:
        return text
    return text[:n].rsplit(" ", 1)[0].rstrip(",;:") + "…"


# --------------------------------------------------------------------------- body transforms

FENCE = re.compile(r"^(\s*)(```|~~~)")


def split_code(body: str) -> list[tuple[bool, str]]:
    """Split body into (is_code, chunk) pieces on fenced code blocks."""
    out, buf, in_code, fence = [], [], False, None
    for line in body.split("\n"):
        m = FENCE.match(line)
        if m and (not in_code or line.strip().startswith(fence)):
            if not in_code:
                if buf:
                    out.append((False, "\n".join(buf)))
                buf, in_code, fence = [line], True, m.group(2)
            else:
                buf.append(line)
                out.append((True, "\n".join(buf)))
                buf, in_code, fence = [], False, None
            continue
        buf.append(line)
    if buf:
        out.append((in_code, "\n".join(buf)))
    return out


def protect_liquid(body: str) -> tuple[str, int]:
    """Jekyll runs Liquid on posts: wrap code that contains {{ or {% in raw tags so the build doesn't break."""
    n = 0
    pieces = []
    for is_code, chunk in split_code(body):
        if is_code and ("{{" in chunk or "{%" in chunk):
            chunk = "{% raw %}\n" + chunk + "\n{% endraw %}"
            n += 1
        elif not is_code:
            def raw_inline(m):
                nonlocal n
                n += 1
                return "{% raw %}" + m.group(0) + "{% endraw %}"
            chunk = re.sub(r"`[^`\n]*(\{\{|\{%)[^`\n]*`", raw_inline, chunk)
        pieces.append(chunk)
    return "\n".join(pieces), n


def convert_inline_math(body: str) -> tuple[str, int]:
    """kramdown's MathJax engine wants $$...$$ even inline; convert $x$ outside code."""
    n = 0
    pieces = []
    for is_code, chunk in split_code(body):
        if not is_code:
            parts = re.split(r"(`[^`\n]*`)", chunk)
            for i, p in enumerate(parts):
                if p.startswith("`"):
                    continue
                def rep(m):
                    nonlocal n
                    n += 1
                    return "$$" + m.group(1) + "$$"
                parts[i] = re.sub(r"(?<![\$\\])\$(?!\$)([^\s$](?:[^$\n]*?[^\s$])?)\$(?!\$)(?!\d)", rep, p)
            chunk = "".join(parts)
        pieces.append(chunk)
    return "\n".join(pieces), n


def troubleshooting_block(body: str) -> str:
    """ak-note 4.x notes start with **Failure:** / **Diagnosis:** / **Solution:** lines -> a reader-facing box."""
    labels = {"Failure": "Problem", "Diagnosis": "Cause", "Solution": "Fix"}
    lines = body.split("\n")
    found = [i for i, l in enumerate(lines[:12]) if re.match(r"^\*\*(Failure|Diagnosis|Solution):\*\*", l.strip())]
    if not found:
        return body
    box = []
    for i in found:
        m = re.match(r"^\*\*(Failure|Diagnosis|Solution):\*\*\s*(.*)$", lines[i].strip())
        box.append(f"> **{labels[m.group(1)]}:** {m.group(2)}")
    rest = [l for i, l in enumerate(lines) if i not in found]
    return "\n>\n".join(box) + "\n\n" + "\n".join(rest).lstrip("\n")


def take_summary(body: str) -> tuple[str, str]:
    """Pull out the `## Summary` section. Returns (summary text, body without it)."""
    m = re.search(r"^##\s+Summary\s*\n(.*?)(?=^##\s|\Z)", body, flags=re.M | re.S)
    if not m:
        return "", body
    summary = m.group(1).strip()
    return summary, (body[: m.start()] + body[m.end():]).strip("\n")


IMG_MD = re.compile(r"!\[([^\]]*)\]\(\s*<?([^)\s>]+)>?(\s+\"[^\"]*\")?\s*\)")
IMG_HTML = re.compile(r"(<img\b[^>]*?\bsrc=[\"'])([^\"']+)([\"'])", re.I)


def copy_images(body: str, note_dir: Path, site: Path, slug: str, dry: bool) -> tuple[str, list, list]:
    """Copy local images next to the post and rewrite their paths to the theme's `:slug/file` form."""
    copied, missing = [], []
    dest_dir = site / "assets" / "img" / "posts" / slug

    def resolve(src: str):
        if re.match(r"^(https?:|data:|:|/assets/)", src):
            return None  # remote, inline, or already a site path
        p = (note_dir / src).expanduser()
        return p if p.is_file() else False

    def handle(src: str) -> str:
        p = resolve(src)
        if p is None:
            return src
        if p is False:
            missing.append(src)
            return src
        dest = dest_dir / p.name
        if not dry:
            dest_dir.mkdir(parents=True, exist_ok=True)
            shutil.copy2(p, dest)
        copied.append(f"assets/img/posts/{slug}/{p.name}")
        return f":{slug}/{p.name}"

    pieces = []
    for is_code, chunk in split_code(body):
        if not is_code:
            chunk = IMG_MD.sub(lambda m: f"![{m.group(1)}]({handle(m.group(2))}{m.group(3) or ''})", chunk)
            chunk = IMG_HTML.sub(lambda m: m.group(1) + handle(m.group(2)) + m.group(3), chunk)
        pieces.append(chunk)
    return "\n".join(pieces), copied, missing


# --------------------------------------------------------------------------- privacy scan

ALLOWED_EMAILS = {"datachurnbyak@gmail.com"}
CHECKS = [
    # (severity, kind, regex)
    ("high", "private key", r"-----BEGIN [A-Z ]*PRIVATE KEY-----"),
    ("high", "GitHub token", r"\b(gh[pousr]_[A-Za-z0-9]{20,}|github_pat_[A-Za-z0-9_]{20,})"),
    ("high", "API key", r"\b(sk-(ant-)?[A-Za-z0-9_-]{20,}|AKIA[0-9A-Z]{16}|xox[abposr]-[A-Za-z0-9-]{10,}|AIza[0-9A-Za-z_-]{30,})"),
    ("high", "bearer token", r"\bBearer\s+[A-Za-z0-9._~+/-]{20,}"),
    ("high", "password value", r"(?i)\b(password|passwd|pwd|passphrase|secret|token)\s*[:=]\s*['\"]?(?!<)[^\s'\"<>]{4,}"),
    ("medium", "IP address", r"\b(?:\d{1,3}\.){3}\d{1,3}\b"),
    ("medium", "email address", r"[\w.+-]+@[\w-]+(?:\.[\w-]+)+"),
    ("medium", "user@host login", r"\b[a-z_][\w-]*@(?:\d{1,3}\.){3}\d{1,3}\b|\b[a-z_][\w-]*@[a-z][\w-]*(?:\.(?:local|lan|internal|home))\b"),
    ("medium", "home/user path", r"(/Users/[^/\s`'\"]+|/home/[^/\s`'\"]+|C:\\\\Users\\\\[^\\\s]+)"),
    ("medium", "internal hostname", r"\b[\w-]+\.(?:local|lan|internal|corp|intranet)\b"),
    ("medium", "BCM / work system", r"(?i)\b(bcm\.edu|baylor|onedrive_baylor)\b"),
    ("medium", "MAC address", r"\b(?:[0-9A-Fa-f]{2}:){5}[0-9A-Fa-f]{2}\b"),
    ("medium", "patient / clinical data", r"(?i)\b(patient|MRN|medical record|date of birth|DOB|PHI|IRB)\b"),
    ("low", "unpublished / confidential", r"(?i)\b(unpublished|confidential|do not share|internal only|embargo|manuscript in prep)\w*"),
]


def scan_text(text: str) -> list[dict]:
    findings = []
    for ln, line in enumerate(text.split("\n"), 1):
        for sev, kind, rx in CHECKS:
            for m in re.finditer(rx, line):
                hit = m.group(0)
                if kind == "email address" and (hit.lower() in ALLOWED_EMAILS or "noreply" in hit):
                    continue
                if kind == "IP address" and (hit.startswith("127.") or hit == "0.0.0.0" or not all(0 <= int(x) <= 255 for x in hit.split("."))):
                    continue
                if kind == "email address" and re.match(r"[a-z_][\w-]*@(?:\d{1,3}\.){3}\d{1,3}$", hit):
                    continue  # reported as user@host
                shown = hit if sev != "high" else hit[:6] + "…(masked)"
                findings.append({"line": ln, "severity": sev, "kind": kind, "match": shown})
    return findings


def print_findings(findings: list[dict], label: str) -> None:
    if not findings:
        print(f"privacy scan ({label}): clean")
        return
    counts = {s: sum(f["severity"] == s for f in findings) for s in ("high", "medium", "low")}
    print(f"privacy scan ({label}): {counts['high']} high, {counts['medium']} medium, {counts['low']} low")
    for f in findings:
        print(f"  L{f['line']:<4} {f['severity']:<6} {f['kind']}: {f['match']}")


# --------------------------------------------------------------------------- category map


def load_category_map() -> dict:
    return json.loads((SKILL_DIR / "category_map.json").read_text())


def map_category(code: str | None, cmap: dict) -> str:
    if not code:
        return cmap["default"]
    by_code = cmap["by_code"]
    if code in by_code:
        return by_code[code]
    area = code.split(".")[0]
    return by_code.get(area, cmap["default"])


# --------------------------------------------------------------------------- front matter output


def q(s: str) -> str:
    return json.dumps(s, ensure_ascii=False)  # a JSON string is a valid YAML double-quoted scalar


def build_front_matter(d: dict) -> str:
    tags = ", ".join(q(t) for t in d["tags"])
    lines = [
        "---",
        "# Draft made by the ak-blog skill from an ak-note.",
        f"# source note: {Path(d['source']).name}   (removed on publish)",
        f"lng_pair: {q('id_' + d['slug'])}",
        f"title: {q(d['title'])}",
        f"author: {q(AUTHOR)}",
        f"category: {q(d['category'])}",
        f"tags: [{tags}]",
        (f"img: {q(d['img'])}" if d.get("img") else "#img: \":<slug>/<file>.png\"   # thumbnail; none found in the note"),
        f"date: {d['date']}",
        f"meta_modify_date: {d['date']}",
        f"meta_description: {q(d['meta_description'])}",
    ]
    lines.append("---")
    return "\n".join(lines) + "\n"


# --------------------------------------------------------------------------- commands


def cmd_draft(a) -> int:
    note = Path(a.note).expanduser().resolve()
    site = Path(a.site).expanduser().resolve()
    if not note.is_file():
        print(f"error: note not found: {note}", file=sys.stderr)
        return 2
    if not (site / "_config.yml").is_file():
        print(f"error: not a Jekyll site (no _config.yml): {site}", file=sys.stderr)
        return 2

    text = note.read_text(encoding="utf-8")
    fm, body = split_front_matter(text)
    header, body = parse_header_line(body)
    title = a.title or fm.get("title") or note.stem
    slug = a.slug or slugify(title)
    created = fm.get("created") or fm.get("date") or dt.date.today().isoformat()
    created = str(created)[:10]

    cmap = load_category_map()
    category = a.category or map_category(header.get("cat") or fm.get("category"), cmap)
    tags = [t.replace("-", " ") for t in header.get("tags", [])]
    if header.get("shelf"):
        tags.append(header["shelf"])

    # drop an H1 that repeats the title (the theme prints the title itself)
    body = re.sub(r"^#\s+.+\n+", "", body, count=1) if body.lstrip().startswith("# ") else body
    body = troubleshooting_block(body)
    summary, body = take_summary(body)
    if summary:
        paras = re.split(r"\n\s*\n", summary, maxsplit=1)
        first = f"<!-- outline-start -->{paras[0].strip()}<!-- outline-end -->"
        intro = first + ("\n\n" + paras[1].strip() if len(paras) > 1 else "")
        body = intro + "\n\n" + body
    else:
        first_para = next((p for p in re.split(r"\n\s*\n", body) if p.strip() and not p.lstrip().startswith(("#", "```", ">", "|", "-", "*", "1."))), "")
        if first_para:
            body = body.replace(first_para, f"<!-- outline-start -->{first_para.strip()}<!-- outline-end -->", 1)
    meta_desc = truncate(plain_text(summary.split("\n\n")[0] if summary else first_para if not summary else ""))

    body, copied, missing = copy_images(body, note.parent, site, slug, a.dry_run)
    n_math = 0
    if a.math:
        body, n_math = convert_inline_math(body)
    body, n_raw = protect_liquid(body)

    img = a.img or (f":{slug}/{Path(copied[0]).name}" if copied else None)
    d = {
        "source": str(note),
        "slug": slug,
        "title": title,
        "category": category,
        "tags": tags,
        "img": img,
        "date": f"{created} 09:00:00 {TZ}",
        "meta_description": meta_desc,
    }
    out = build_front_matter(d) + "\n" + body.strip() + "\n"

    dest = site / "_drafts" / f"{slug}.md"
    if dest.exists() and not a.force:
        print(f"error: {dest.relative_to(site)} exists (use --force or --slug)", file=sys.stderr)
        return 3
    if not a.dry_run:
        dest.parent.mkdir(exist_ok=True)
        dest.write_text(out, encoding="utf-8")

    print(f"draft: {dest.relative_to(site)}{'  (dry run, nothing written)' if a.dry_run else ''}")
    print(f"title: {title}")
    print(f"slug: {slug}   url after publish: /posts/<date>-{slug}")
    print(f"category: {category}   (note cat: {header.get('cat') or fm.get('category') or 'none'})")
    print(f"tags: {', '.join(tags) or 'none'}")
    print(f"meta_description: {meta_desc or '(empty: write one)'}")
    print(f"images copied: {len(copied)}" + (f"   MISSING: {', '.join(missing)}" if missing else ""))
    print(f"thumbnail: {img or 'none (set img: in the front matter)'}")
    if a.math:
        print(f"inline math converted: {n_math}")
    if n_raw:
        print(f"code wrapped in raw tags (Liquid braces): {n_raw}")
    print(f"words: {len(plain_text(body).split())}")
    print_findings(scan_text(out), "draft")
    return 0


def cmd_scan(a) -> int:
    p = Path(a.file).expanduser()
    findings = scan_text(p.read_text(encoding="utf-8"))
    if a.json:
        print(json.dumps(findings, indent=1))
    else:
        print_findings(findings, p.name)
    return 1 if any(f["severity"] == "high" for f in findings) else 0


def cmd_publish(a) -> int:
    site = Path(a.site).expanduser().resolve()
    draft = Path(a.draft).expanduser()
    if not draft.is_absolute():
        draft = (site / draft) if (site / draft).exists() else draft.resolve()
    if not draft.is_file():
        print(f"error: draft not found: {draft}", file=sys.stderr)
        return 2
    text = draft.read_text(encoding="utf-8")
    findings = scan_text(text)
    high = [f for f in findings if f["severity"] == "high"]
    print_findings(findings, draft.name)
    if high and not a.allow_findings:
        print("refusing to publish: high-severity findings (fix them, or --allow-findings if they are false alarms)")
        return 1
    date = a.date or dt.date.today().isoformat()
    stamp = f"{date} {a.time} {TZ}"
    text = re.sub(r"^date:.*$", f"date: {stamp}", text, count=1, flags=re.M)
    text = re.sub(r"^meta_modify_date:.*$", f"meta_modify_date: {stamp}", text, count=1, flags=re.M)
    text = re.sub(r"^# Draft made by the ak-blog skill from an ak-note\.\n", "", text, count=1, flags=re.M)
    text = re.sub(r"^# source(?: note)?:.*\n", "", text, count=1, flags=re.M)
    dest = site / "_posts" / f"{date}-{draft.stem}.md"
    if dest.exists() and not a.force:
        print(f"error: {dest.relative_to(site)} exists", file=sys.stderr)
        return 3
    if a.dry_run:
        print(f"would publish: {dest.relative_to(site)}  (dry run)")
        return 0
    dest.write_text(text, encoding="utf-8")
    draft.unlink()
    print(f"published: {dest.relative_to(site)}   url: /posts/{dest.stem}")
    return 0


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--site", default=str(DEFAULT_SITE), help="Jekyll site root (default: this repo)")
    sub = p.add_subparsers(dest="cmd", required=True)

    d = sub.add_parser("draft", help="note -> _drafts/<slug>.md")
    d.add_argument("note")
    d.add_argument("--slug")
    d.add_argument("--title")
    d.add_argument("--category", help="override the mapped site category")
    d.add_argument("--img", help="thumbnail, e.g. :my-slug/figure.png")
    d.add_argument("--math", action="store_true", help="convert inline $x$ to $$x$$ for MathJax")
    d.add_argument("--force", action="store_true", help="overwrite an existing draft")
    d.add_argument("--dry-run", action="store_true")
    d.set_defaults(func=cmd_draft)

    s = sub.add_parser("scan", help="privacy scan a file")
    s.add_argument("file")
    s.add_argument("--json", action="store_true")
    s.set_defaults(func=cmd_scan)

    u = sub.add_parser("publish", help="_drafts/<slug>.md -> _posts/<date>-<slug>.md")
    u.add_argument("draft")
    u.add_argument("--date", help="YYYY-MM-DD (default today)")
    u.add_argument("--time", default="09:00:00")
    u.add_argument("--allow-findings", action="store_true")
    u.add_argument("--force", action="store_true")
    u.add_argument("--dry-run", action="store_true")
    u.set_defaults(func=cmd_publish)

    a = p.parse_args(argv)
    return a.func(a)


if __name__ == "__main__":
    sys.exit(main())
