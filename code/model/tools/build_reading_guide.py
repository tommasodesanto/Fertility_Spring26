#!/usr/bin/env python3
"""Build the offline HTML edition of ``code/model/docs/READ_THE_MODEL.md``.

The input document remains the editorial source.  This program deliberately
embeds only the source files it links to, so the resulting reader is useful
offline without becoming a second, unpinned source tree.
"""

from __future__ import annotations

import argparse
import html
import io
import json
import keyword
import re
import subprocess
import sys
import textwrap
import tokenize
from dataclasses import dataclass
from pathlib import Path
from urllib.parse import unquote, urlsplit


SOURCE_SUFFIXES = {".py", ".sh", ".csv", ".json"}
EXTERNAL_ROOT = Path("/Users/tommasodesanto/fertility_runs")
LINK_RE = re.compile(r"\[([^\]]+)\]\(([^)\s]+)(?:\s+[^)]*)?\)")
HTML_LINK_RE = re.compile(r"<a\s+([^>]*?)href=(['\"])(.*?)\2([^>]*)>(.*?)</a>", re.S | re.I)
HEADING_RE = re.compile(r"<h([123])([^>]*)>(.*?)</h\1>", re.S | re.I)
TABLE_RE = re.compile(r"(<table\b.*?</table>)", re.S | re.I)


@dataclass(frozen=True)
class Source:
    ident: str
    path: Path
    display_path: str
    group: str
    text: str


def repo_root() -> Path:
    # This file lives at code/model/tools/build_reading_guide.py.
    return Path(__file__).resolve().parents[3]


def readable_path(path: Path, root: Path) -> str:
    try:
        return str(path.relative_to(root))
    except ValueError:
        try:
            return "~/" + str(path.relative_to(Path.home()))
        except ValueError:
            return str(path)


def source_group(path: Path, root: Path) -> str:
    lowered = str(path).lower()
    if "review_bundle_estate_a" in lowered:
        return "October data" if path.suffix in {".csv", ".json"} else "October model"
    if path == EXTERNAL_ROOT or EXTERNAL_ROOT in path.parents or path.name == "lm_ea.py":
        return "December code"
    return "Project tools / other"


def resolve_target(href: str, document: Path, root: Path) -> tuple[Path | None, int | None, int | None]:
    """Resolve a Markdown href and optional ``#L42`` or ``#L42-L47`` fragment."""
    decoded = unquote(html.unescape(href))
    parsed = urlsplit(decoded)
    if parsed.scheme or parsed.netloc:
        return None, None, None
    raw_path = parsed.path
    if not raw_path:
        return None, None, None
    candidate = Path(raw_path)
    resolved = candidate if candidate.is_absolute() else (document.parent / candidate)
    # resolve(strict=False) also normalizes the many ../../../ links in the guide.
    resolved = resolved.resolve()
    try:
        resolved.relative_to(root)
    except ValueError:
        try:
            resolved.relative_to(EXTERNAL_ROOT)
        except ValueError as exc:
            raise ValueError(f"external link is not under {EXTERNAL_ROOT}: {href}") from exc
    fragment = parsed.fragment
    if not fragment:
        return resolved, None, None
    match = re.fullmatch(r"L(\d+)(?:-L(\d+))?", fragment)
    if match:
        first_line = int(match.group(1))
        last_line = int(match.group(2) or match.group(1))
        if first_line < 1 or last_line < first_line:
            raise ValueError(f"bad source line range in link: {href}")
        return resolved, first_line, last_line if match.group(2) else None
    if fragment.startswith("L"):
        raise ValueError(f"malformed source line range in link: {href}")
    # Normal document anchors do not identify source lines.
    return resolved, None, None


def discover_sources(markdown: str, document: Path, root: Path) -> dict[Path, Source]:
    found: dict[Path, Source] = {}
    for _label, href in LINK_RE.findall(markdown):
        if href.startswith("#"):
            continue
        target, first_line, last_line = resolve_target(href, document, root)
        if target is not None and target.name == "readout_index.json":
            continue
        if target is None or target.suffix.lower() not in SOURCE_SUFFIXES:
            continue
        if not target.is_file():
            raise FileNotFoundError(f"linked source file does not exist: {href} -> {target}")
        if target not in found:
            text = target.read_text(encoding="utf-8")
            ident = f"s{len(found) + 1:03d}"
            found[target] = Source(
                ident=ident,
                path=target,
                display_path=readable_path(target, root),
                group=source_group(target, root),
                text=text,
            )
        if first_line is not None:
            source_lines_count = len(found[target].text.splitlines())
            final_line = last_line or first_line
            if final_line > source_lines_count:
                raise ValueError(
                    f"linked source line range L{first_line}-L{final_line} is outside {target}"
                )
    return found


def excerpt_lines(source: Source, first_line: int, last_line: int) -> list[str]:
    lines = source.text.splitlines()
    if first_line < 1 or last_line < first_line or last_line > len(lines):
        raise ValueError(
            f"source line range L{first_line}-L{last_line} is outside {source.path} "
            f"(has {len(lines)} lines)"
        )
    # Preserve source, except for common leading blank indentation and trailing space.
    return textwrap.dedent("\n".join(line.rstrip() for line in lines[first_line - 1:last_line])).split("\n")


def highlight_excerpt_lines(lines: list[str]) -> list[str]:
    """Add brief non-semantic annotations; fall back to escaped source safely."""
    spans: list[list[tuple[int, int, str]]] = [[] for _ in lines]
    try:
        tokens = tokenize.generate_tokens(io.StringIO("\n".join(lines)).readline)
        for token in tokens:
            css_class = (
                "kw" if token.type == tokenize.NAME and keyword.iskeyword(token.string)
                else "str" if token.type == tokenize.STRING
                else "comment" if token.type == tokenize.COMMENT
                else None
            )
            if css_class is None:
                continue
            (start_row, start_column), (end_row, end_column) = token.start, token.end
            for row in range(start_row, end_row + 1):
                if not 1 <= row <= len(lines):
                    continue
                start = start_column if row == start_row else 0
                end = end_column if row == end_row else len(lines[row - 1])
                if start < end:
                    spans[row - 1].append((start, end, css_class))
    except (tokenize.TokenError, IndentationError, SyntaxError):
        return [html.escape(line) for line in lines]

    rendered: list[str] = []
    for line, line_spans in zip(lines, spans):
        cursor, pieces = 0, []
        for start, end, css_class in sorted(line_spans):
            if start < cursor or end > len(line):
                return [html.escape(original) for original in lines]
            pieces.extend((html.escape(line[cursor:start]),
                           f'<span class="{css_class}">{html.escape(line[start:end])}</span>'))
            cursor = end
        pieces.append(html.escape(line[cursor:]))
        rendered.append("".join(pieces))
    return rendered


def source_excerpt(source: Source, first_line: int, last_line: int, function_name: str) -> str:
    lines = excerpt_lines(source, first_line, last_line)
    rendered_lines = highlight_excerpt_lines(lines)
    short_path = "/".join(source.path.parts[-2:])
    line_label = str(first_line) if first_line == last_line else f"{first_line}\u2013{last_line}"
    caption = (
        f'<figcaption><a href="#src-{source.ident}-L{first_line}" data-source="{source.ident}" '
        f'data-line="{first_line}" title="{html.escape(source.display_path, quote=True)}">'
        f'{html.escape(short_path)} \u00b7 {line_label}</a> '
        f'<span class="function-name">{html.escape(function_name)}</span></figcaption>'
    )
    rows = "".join(
        f'<span class="source-row"><span class="line-no" aria-hidden="true">{line}</span>'
        f'<span class="line-code">{code}</span></span>'
        for line, code in zip(range(first_line, last_line + 1), rendered_lines)
    )
    return f'<figure class="source-excerpt">{caption}<pre><code>{rows}</code></pre></figure>'


def expand_source_excerpts(article: str, document: Path, root: Path, sources: dict[Path, Source]) -> str:
    """Replace exact standalone Python range links with inline source excerpts."""
    paragraph_re = re.compile(r"<p>\s*(.*?)\s*</p>", re.S | re.I)

    def replace(match: re.Match[str]) -> str:
        link = HTML_LINK_RE.fullmatch(match.group(1))
        if not link:
            return match.group(0)
        _before, _quote, href, _after, label = link.groups()
        target, first_line, last_line = resolve_target(href, document, root)
        label_text = plain_text(label)
        if (target is None or target.suffix.lower() != ".py" or last_line is None
                or not label_text.startswith("Python: ")):
            return match.group(0)
        function_name = label_text.removeprefix("Python: ")
        if not re.fullmatch(r"[A-Za-z_]\w*", function_name):
            raise ValueError(f"Python excerpt label must name one function: {label_text!r}")
        source = sources.get(target)
        if source is None:
            raise RuntimeError(f"source was not discovered: {href}")
        return source_excerpt(source, first_line, last_line, function_name)

    return paragraph_re.sub(replace, article)


def pandoc_html(document: Path) -> str:
    command = [
        "pandoc", str(document), "-f", "gfm+tex_math_dollars", "-t", "html5",
        "--mathml", "--no-highlight", "--wrap=none",
    ]
    completed = subprocess.run(command, capture_output=True, text=True, encoding="utf-8")
    if completed.returncode:
        raise RuntimeError(f"pandoc failed:\n{completed.stderr.strip()}")
    if completed.stderr.strip():
        raise RuntimeError(f"pandoc emitted a conversion warning:\n{completed.stderr.strip()}")
    return completed.stdout


def plain_text(fragment: str) -> str:
    return re.sub(r"\s+", " ", html.unescape(re.sub(r"<[^>]+>", "", fragment))).strip()


def slug(text: str, used: set[str]) -> str:
    base = re.sub(r"[^a-z0-9]+", "-", plain_text(text).lower()).strip("-") or "section"
    result, number = base, 2
    while result in used:
        result = f"{base}-{number}"
        number += 1
    used.add(result)
    return result


def add_heading_ids(article: str) -> tuple[str, list[tuple[int, str, str]]]:
    headings: list[tuple[int, str, str]] = []
    used: set[str] = set()

    def replace(match: re.Match[str]) -> str:
        level, attrs, body = int(match.group(1)), match.group(2), match.group(3)
        existing = re.search(r"\bid=(['\"])(.*?)\1", attrs, re.I)
        if existing:
            ident = html.unescape(existing.group(2))
            used.add(ident)
        elif level == 1:
            ident = "overview" if "overview" not in used else slug("overview", used)
            attrs += f' id="{ident}"'
            used.add(ident)
        else:
            ident = slug(body, used)
            attrs += f' id="{ident}"'
        headings.append((level, ident, plain_text(body)))
        return f"<h{level}{attrs}>{body}</h{level}>"

    return HEADING_RE.sub(replace, article), headings


def source_json(sources: dict[Path, Source]) -> str:
    data = [
        {"id": s.ident,
         "name": ("engine/equilibrium.py" if s.path.name == "equilibrium.py" and "/engine/" in s.display_path
                  else "model/equilibrium.py" if s.path.name == "equilibrium.py" else s.path.name),
         "group": s.group, "path": s.display_path, "text": s.text}
        for s in sources.values()
    ]
    # A literal '<' can terminate a script element even in JSON data.
    return json.dumps(data, ensure_ascii=False, separators=(",", ":")).replace("<", "\\u003c").replace(">", "\\u003e").replace("&", "\\u0026")


def rewrite_links(article: str, document: Path, root: Path, sources: dict[Path, Source]) -> str:
    def replace(match: re.Match[str]) -> str:
        before, quote, href, after, label = match.groups()
        if href.startswith("#"):
            return match.group(0)
        target, line, last_line = resolve_target(href, document, root)
        suffix = target.suffix.lower() if target else ""
        if suffix == ".html":
            return f'<span class="separate-guide">{label} (earlier guide, separate file)</span>'
        if target and target.name in {"CALIBRATION_STATUS.md", "readout_index.json"}:
            return f'<span class="local-reference">{label} (local reference)</span>'
        if target and suffix in SOURCE_SUFFIXES:
            if last_line is not None:
                raise ValueError(
                    "Python source ranges must be standalone links labelled 'Python: function_name': "
                    f"{href}"
                )
            source = sources.get(target)
            if source is None:
                raise RuntimeError(f"source was not discovered: {href}")
            line = line or 1
            title = html.escape(f"{source.group}: {source.path.name}, line {line}", quote=True)
            return (f'<a data-source="{source.ident}" data-line="{line}" href="#src-{source.ident}-L{line}" '
                    f'title="{title}">{label}</a>')
        raise ValueError(f"unsupported linked target in guide: {href}")

    return HTML_LINK_RE.sub(replace, article)


def contents_fragment(headings: list[tuple[int, str, str]]) -> str:
    pieces = []
    for level, ident, label in headings:
        if level > 3:
            continue
        name = "Overview" if level == 1 else label
        pieces.append(f'<a class="toc-h{level}" href="#{html.escape(ident, quote=True)}">{html.escape(name)}</a>')
    return "\n".join(pieces)


def build(root: Path, output: Path) -> tuple[int, int]:
    root = root.resolve()
    document = root / "code/model/docs/READ_THE_MODEL.md"
    template_path = root / "code/model/tools/reading_guide.html"
    script_path = root / "code/model/tools/reading_guide.js"
    markdown = document.read_text(encoding="utf-8")
    template = template_path.read_text(encoding="utf-8")
    script = script_path.read_text(encoding="utf-8")
    for token in ("{{ARTICLE}}", "{{CONTENTS}}", "{{SOURCES}}", "{{SCRIPT}}"):
        if template.count(token) != 1:
            raise ValueError(f"template must contain {token} exactly once")
    sources = discover_sources(markdown, document, root)
    article = pandoc_html(document)
    article, headings = add_heading_ids(article)
    article = expand_source_excerpts(article, document, root, sources)
    article = rewrite_links(article, document, root, sources)
    article = TABLE_RE.sub(r'<div class="table-scroll">\1</div>', article)
    result = (template.replace("{{ARTICLE}}", article)
                      .replace("{{CONTENTS}}", contents_fragment(headings))
                      .replace("{{SOURCES}}", source_json(sources))
                      .replace("{{SCRIPT}}", script))
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(result, encoding="utf-8")
    return len(headings), len(sources)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, help="HTML output path (default: code/model/docs/READ_THE_MODEL.html)")
    args = parser.parse_args()
    root = repo_root()
    output = args.output.resolve() if args.output else root / "code/model/docs/READ_THE_MODEL.html"
    try:
        headings, sources = build(root, output)
    except (OSError, RuntimeError, ValueError, subprocess.SubprocessError) as exc:
        print(f"build_reading_guide: {exc}", file=sys.stderr)
        return 1
    print(f"built {output} ({headings} headings, {sources} source files)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
