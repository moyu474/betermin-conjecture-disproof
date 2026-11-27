#!/usr/bin/env python3
"""
Brace-balanced converter from paper/main.tex + paper/references.bib +
paper/figures/*.svg into a publication-styled HTML document (with KaTeX)
and compiled A4 PDF paper/paper_preview.pdf via headless Chrome.
"""

import html
import re
import subprocess
from pathlib import Path


def extract_braced(text: str, pos: int):
    """Given text[pos] == '{', return (inner_content, next_pos_after_closing_brace)."""
    assert text[pos] == "{"
    depth = 0
    i = pos
    while i < len(text):
        ch = text[i]
        if ch == "\\" and i + 1 < len(text):
            i += 2
            continue
        if ch == "{":
            depth += 1
        elif ch == "}":
            depth -= 1
            if depth == 0:
                return text[pos + 1 : i], i + 1
        i += 1
    raise ValueError(f"Unclosed brace at {pos}")


def extract_bracketed(text: str, pos: int):
    """Given text[pos] == '[', return (inner_content, next_pos_after_closing_bracket)."""
    assert text[pos] == "["
    depth = 0
    i = pos
    while i < len(text):
        ch = text[i]
        if ch == "\\" and i + 1 < len(text):
            i += 2
            continue
        if ch == "[":
            depth += 1
        elif ch == "]":
            depth -= 1
            if depth == 0:
                return text[pos + 1 : i], i + 1
        i += 1
    raise ValueError(f"Unclosed bracket at {pos}")


def parse_bib(bib_text: str):
    entries = {}
    i = 0
    while True:
        m = re.search(r"@(\w+)\{([^,]+),", bib_text[i:])
        if not m:
            break
        key = m.group(2).strip()
        start = i + m.start() + len(m.group(1)) + 1
        body, next_i = extract_braced(bib_text, start)
        i = next_i
        fields = {}
        j = 0
        while True:
            fm = re.search(r"(\w+)\s*=\s*\{", body[j:])
            if not fm:
                break
            fname = fm.group(1).lower()
            val, next_j = extract_braced(body, j + fm.end() - 1)
            j = next_j
            val = re.sub(r"\s+", " ", val.strip())
            val = (
                val.replace("{\\'e}", "é")
                .replace("\\'e", "é")
                .replace("{\\\"o}", "ö")
                .replace("\\\"o", "ö")
                .replace("{\\v{S}}", "Š")
                .replace("{\\v{e}}", "ě")
            )
            # Clean outer BibTeX capitalization braces ONLY outside $...$ math spans
            def strip_text_braces(s_in: str) -> str:
                parts = re.split(r"(\$[^$]+\$)", s_in)
                for idx_p in range(0, len(parts), 2):
                    parts[idx_p] = parts[idx_p].replace("{", "").replace("}", "")
                return "".join(parts)

            val = strip_text_braces(val)
            fields[fname] = val
        entries[key] = fields
    return entries


def format_bib_entry(f: dict) -> str:
    author = f.get("author", "")
    title = f.get("title", "")
    journal = f.get("journal", "")
    publisher = f.get("publisher", "")
    vol = f.get("volume", "")
    num = f.get("number", "")
    pages = f.get("pages", "")
    year = f.get("year", "")
    doi = f.get("doi", "")
    eprint = f.get("eprint", "")
    # Note: title may contain inline math like $\mathbb{R}^2$, do not escape $ or \
    parts = [f"{html.escape(author)}, <em>{title}</em>"]
    if journal:
        j = html.escape(journal)
        if vol:
            j += f" <b>{html.escape(vol)}</b>"
            if num:
                j += f"({html.escape(num)})"
        if pages:
            j += f", {html.escape(pages.replace('--', '–'))}"
        if year:
            j += f" ({html.escape(year)})"
        parts.append(j)
    elif publisher:
        parts.append(f"{html.escape(publisher)} ({html.escape(year)})")
    if doi:
        parts.append(f"DOI: {html.escape(doi)}")
    if eprint:
        parts.append(f"arXiv:{html.escape(eprint)}")
    return ", ".join(parts) + "."


def replace_cmd_with_arg(text: str, cmd: str, fn):
    """Replace all occurrences of \cmd{arg} using brace-balanced scanning."""
    out = []
    pos = 0
    needle = "\\" + cmd + "{"
    while True:
        idx = text.find(needle, pos)
        if idx == -1:
            out.append(text[pos:])
            break
        out.append(text[pos:idx])
        arg, end = extract_braced(text, idx + len(needle) - 1)
        out.append(fn(arg))
        pos = end
    return "".join(out)


def build_html_and_pdf():
    root = Path(__file__).resolve().parent.parent
    tex = (root / "paper" / "main.tex").read_text(encoding="utf-8")
    bib = parse_bib((root / "paper" / "references.bib").read_text(encoding="utf-8"))

    body = re.search(r"\\begin\{document\}(.*)\\end\{document\}", tex, re.S).group(1)
    # Strip LaTeX comments (lines or trailing % not preceded by \)
    body = re.sub(r"(?<!\\)%[^\n]*", "", body)
    body = body.replace("\\maketitle", "")
    body = re.sub(r"\\bibliographystyle\{[^}]+\}", "", body)
    body = re.sub(r"\\bibliography\{[^}]+\}", "", body)

    # Expand custom macros into KaTeX-native expressions
    macros = {
        r"\Atwo": r"\mathsf{A}_2",
        r"\Ztwo": r"\mathbb{Z}^2",
        r"\Lcal": r"\mathcal{L}_2",
        r"\Fcal": r"\mathcal{F}",
        r"\Qcal": r"\mathcal{Q}",
        r"\DeltaH": r"\Delta_{\mathbb{H}}",
        r"\Hess": r"\operatorname{Hess}",
        r"\PSL": r"\operatorname{PSL}",
        r"\sump": r"{\sum}'",
        r"\HH": r"\mathbb{H}",
        r"\R": r"\mathbb{R}",
        r"\Z": r"\mathbb{Z}",
        r"\N": r"\mathbb{N}",
        r"\C": r"\mathbb{C}",
    }
    for k, v in macros.items():
        body = re.sub(re.escape(k) + r"(?![A-Za-z])", lambda _, val=v: val, body)

    # Number citations in order of appearance
    cite_order = []
    cite_map = {}

    def repl_cite(m):
        opt = m.group(1)
        keys = [k.strip() for k in m.group(2).split(",")]
        nums = []
        for k in keys:
            if k not in cite_map:
                cite_order.append(k)
                cite_map[k] = len(cite_order)
            nums.append(str(cite_map[k]))
        inner = ", ".join(nums)
        if opt:
            opt_clean = opt.replace("\\S", "§").replace("~", "\u00a0")
            inner += f", {opt_clean}"
        return f"[{inner}]"

    body = re.sub(r"\\cite(?:\[([^\]]*)\])?\{([^}]+)\}", repl_cite, body)

    label_map = {}

    # 1. Sections, unnumbered \section*{}, & appendix (brace-balanced)
    sec_num = 0
    in_app = False
    out = []
    pos = 0
    while pos < len(body):
        m = re.search(r"(\\appendix\b|\\section(\*?)\{)", body[pos:])
        if not m:
            out.append(body[pos:])
            break
        out.append(body[pos : pos + m.start()])
        if m.group(1).startswith("\\appendix"):
            in_app = True
            sec_num = 0
            pos = pos + m.end()
        else:
            is_star = m.group(2) == "*"
            title, next_p = extract_braced(body, pos + m.end() - 1)
            if is_star:
                out.append(f"<h2>{title}</h2>")
            else:
                sec_num += 1
                sec_id = chr(ord("A") + sec_num - 1) if in_app else str(sec_num)
                lm = re.match(r"\s*\\label\{([^}]+)\}", body[next_p:])
                if lm:
                    label_map[lm.group(1)] = sec_id
                    next_p += lm.end()
                prefix = f"Appendix {sec_id}." if in_app else f"{sec_id}."
                out.append(f"<h2>{prefix} {title}</h2>")
            pos = next_p
    body = "".join(out)

    # 2. Theorem-like environments (bracket-balanced optional title!)
    thm_titles = {
        "theorem": "Theorem",
        "lemma": "Lemma",
        "proposition": "Proposition",
        "corollary": "Corollary",
        "conjecture": "Conjecture",
    }
    thm_idx = {k: 0 for k in thm_titles}
    out = []
    pos = 0
    pat_thm = re.compile(r"\\begin\{(theorem|lemma|proposition|corollary|conjecture)\}")
    while True:
        m = pat_thm.search(body, pos)
        if not m:
            out.append(body[pos:])
            break
        out.append(body[pos : m.start()])
        env = m.group(1)
        cur = m.end()
        opt = None
        if cur < len(body) and body[cur] == "[":
            opt, cur = extract_bracketed(body, cur)
        end_tag = f"\\end{{{env}}}"
        end_idx = body.index(end_tag, cur)
        inner = body[cur:end_idx]
        pos = end_idx + len(end_tag)

        thm_idx[env] += 1
        num = str(thm_idx[env])
        lm = re.search(r"\\label\{([^}]+)\}", inner)
        if lm:
            label_map[lm.group(1)] = num
            inner = inner.replace(lm.group(0), "")
        head = f"{thm_titles[env]} {num}"
        if opt:
            head += f" ({opt})"
        out.append(
            f'<div class="thm-box"><div class="thm-head">{head}.</div>'
            f'<div class="thm-body">{inner.strip()}</div></div>'
        )
    body = "".join(out)

    # 3. Proof environments (bracket-balanced optional heading!)
    out = []
    pos = 0
    pat_pf = re.compile(r"\\begin\{proof\}")
    while True:
        m = pat_pf.search(body, pos)
        if not m:
            out.append(body[pos:])
            break
        out.append(body[pos : m.start()])
        cur = m.end()
        opt = "Proof"
        if cur < len(body) and body[cur] == "[":
            opt, cur = extract_bracketed(body, cur)
        end_tag = "\\end{proof}"
        end_idx = body.index(end_tag, cur)
        inner = body[cur:end_idx].strip()
        pos = end_idx + len(end_tag)
        out.append(f'<div class="proof"><span class="proof-head">{opt}.</span> {inner} <span class="qed">&#9633;</span></div>')
    body = "".join(out)

    # 4. Abstract
    body = re.sub(
        r"\\begin\{abstract\}(.*?)\\end\{abstract\}",
        lambda m: f'<div class="abstract"><div class="abstract-title">Abstract</div>{m.group(1).strip()}</div>',
        body,
        flags=re.S,
    )

    # 5. Single-pass sequential numbering of BOTH equation and align environments!
    eq_num = 0
    out = []
    pos = 0
    pat_eq = re.compile(r"\\begin\{(equation|align)(\*?)\}")
    while True:
        m = pat_eq.search(body, pos)
        if not m:
            out.append(body[pos:])
            break
        out.append(body[pos : m.start()])
        env, star = m.group(1), m.group(2)
        end_tag = f"\\end{{{env}{star}}}"
        end_idx = body.index(end_tag, m.end())
        inner = body[m.end() : end_idx].strip()
        pos = end_idx + len(end_tag)

        if env == "equation":
            if star == "*":
                out.append(f"\\[{inner}\\]")
            else:
                eq_num += 1
                lm = re.search(r"\\label\{([^}]+)\}", inner)
                if lm:
                    label_map[lm.group(1)] = str(eq_num)
                    inner = inner.replace(lm.group(0), "").strip()
                out.append(f'<div class="eq-row"><div class="eq-math">\\[{inner}\\]</div><div class="eq-num">({eq_num})</div></div>')
        else:  # align
            if star == "*":
                out.append(f"\\[\\begin{{aligned}}{inner}\\end{{aligned}}\\]")
            else:
                lines = re.split(r"\\\\", inner)
                tagged = []
                for ln in lines:
                    lm = re.search(r"\\label\{([^}]+)\}", ln)
                    if lm:
                        eq_num += 1
                        label_map[lm.group(1)] = str(eq_num)
                        ln = ln.replace(lm.group(0), "").strip()
                        tagged.append(f"{ln} \\tag{{{eq_num}}}")
                    else:
                        tagged.append(ln.strip())
                out.append("\\[\\begin{align}" + " \\\\ ".join(tagged) + "\\end{align}\\]")
    body = "".join(out)

    # 6. Figures (brace-balanced caption!)
    fig_num = 0
    out = []
    pos = 0
    pat_fig = re.compile(r"\\begin\{figure\}(?:\[[^\]]*\])?")
    while True:
        m = pat_fig.search(body, pos)
        if not m:
            out.append(body[pos:])
            break
        out.append(body[pos : m.start()])
        end_tag = "\\end{figure}"
        end_idx = body.index(end_tag, m.end())
        inner = body[m.end() : end_idx]
        pos = end_idx + len(end_tag)

        fig_num += 1
        lm = re.search(r"\\label\{([^}]+)\}", inner)
        if lm:
            label_map[lm.group(1)] = str(fig_num)
        fm = re.search(r"\\includegraphics(?:\[[^\]]*\])?\{([^}]+)\}", inner)
        cap = ""
        ci = inner.find("\\caption{")
        if ci != -1:
            cap, _ = extract_braced(inner, ci + len("\\caption"))
        svg_path = (root / "paper" / fm.group(1)).with_suffix(".svg")
        svg_inline = svg_path.read_text(encoding="utf-8")
        out.append(
            f'<figure class="pub-fig"><div class="svg-wrap">{svg_inline}</div>'
            f"<figcaption><b>Figure {fig_num}.</b> {cap.strip()}</figcaption></figure>"
        )
    body = "".join(out)

    # 7. Tables (brace-balanced caption and tabular column spec!)
    tab_num = 0
    out = []
    pos = 0
    pat_tab = re.compile(r"\\begin\{table\}(?:\[[^\]]*\])?")
    while True:
        m = pat_tab.search(body, pos)
        if not m:
            out.append(body[pos:])
            break
        out.append(body[pos : m.start()])
        end_tag = "\\end{table}"
        end_idx = body.index(end_tag, m.end())
        inner = body[m.end() : end_idx]
        pos = end_idx + len(end_tag)

        tab_num += 1
        lm = re.search(r"\\label\{([^}]+)\}", inner)
        if lm:
            label_map[lm.group(1)] = str(tab_num)
        cap = ""
        ci = inner.find("\\caption{")
        if ci != -1:
            cap, _ = extract_braced(inner, ci + len("\\caption"))
        ti = inner.index("\\begin{tabular}")
        _, spec_end = extract_braced(inner, ti + len("\\begin{tabular}"))
        t_end = inner.index("\\end{tabular}", spec_end)
        trows = inner[spec_end:t_end].replace("\\toprule", "").replace("\\bottomrule", "").strip()
        parts = trows.split("\\midrule")
        head_cells = [c.strip() for c in parts[0].replace("\\\\", "").split("&")]
        thead = "<tr>" + "".join(f"<th>{c}</th>" for c in head_cells) + "</tr>"
        tbody_rows = []
        for raw_r in parts[1].strip().split("\\\\"):
            raw_r = raw_r.strip()
            if not raw_r:
                continue
            cells = [c.strip() for c in raw_r.split("&")]
            tbody_rows.append("<tr>" + "".join(f"<td>{c}</td>" for c in cells) + "</tr>")
        out.append(
            f'<div class="pub-table"><div class="tab-cap"><b>Table {tab_num}.</b> {cap.strip()}</div>'
            f'<table><thead>{thead}</thead><tbody>{"".join(tbody_rows)}</tbody></table></div>'
        )
    body = "".join(out)

    # 8. Lists
    def repl_list(m):
        items = re.split(r"\\item\b", m.group(2))
        lis = []
        for it in items[1:]:
            it = it.strip()
            if it.startswith("["):
                lbl, rest_p = extract_bracketed(it, 0)
                lis.append(f'<li class="custom-li"><span class="li-lbl">{lbl}</span> {it[rest_p:].strip()}</li>')
            else:
                lis.append(f"<li>{it}</li>")
        return f"<ul>{''.join(lis)}</ul>"

    body = re.sub(r"\\begin\{(itemize|enumerate)\}(.*?)\\end\{\1\}", repl_list, body, flags=re.S)

    # 9. Resolve all \ref and \eqref AFTER all labels are collected
    body = re.sub(r"\\eqref\{([^}]+)\}", lambda m: f"({label_map.get(m.group(1), '?')})", body)
    body = re.sub(r"\\ref\{([^}]+)\}", lambda m: label_map.get(m.group(1), "?"), body)

    # 10. Protect math blocks before text replacements
    math_blocks = []

    def protect_math(m):
        # Break overlong display equation in Proof of Theorem 1 cleanly for A4 width
        s = m.group(0)
        if r"\Delta_{\mathbb{H}} \mathcal{F}_s(L_z) = (s\partial_s - 1)" in s:
            s = (
                r"\[\begin{aligned}"
                r"\Delta_{\mathbb{H}} \mathcal{F}_s(L_z) &= (s\partial_s - 1)\!\left(\frac{s(s-2)}{4}\zeta_{L_z}(s)\right) \\"
                r"&= \frac{s^2}{4}\Bigl(\zeta_{L_z}(s) + (s-2)\partial_s\zeta_{L_z}(s)\Bigr) = \frac{s^2}{4}{\sum}'_{p \in L_z} \frac{1 - (s-2)\log|p|}{|p|^s},"
                r"\end{aligned}\]"
            )
        if r"H(15.88472999430674)" in s:
            s = (
                r"\[\begin{aligned}"
                r"H(15.88472999430674) &\in [3.539\times 10^{-15},\, 3.913\times 10^{-15}] > 0, \\"
                r"H(15.88472999430679) &\in [-3.279\times 10^{-15},\, -2.905\times 10^{-15}] < 0,"
                r"\end{aligned}\]"
            )
        math_blocks.append(s)
        return f"@@MATH{len(math_blocks)-1}@@"

    body = re.sub(r"\\\[.*?\\\]", protect_math, body, flags=re.S)
    body = re.sub(r"\$[^$]+\$", protect_math, body)

    # Text-mode formatting (brace-balanced!)
    body = body.replace("\\'e", "é").replace("\\\"o", "ö").replace("\\S", "§")
    body = body.replace("---", "—").replace("--", "–")
    body = body.replace("\\noindent", "").replace("\\medskip", '<div class="vspace"></div>').replace("\\smallskip", '<div class="svspace"></div>')
    body = body.replace("\\,", "\u2009").replace("~", "&nbsp;").replace("\\ ", " ")
    body = body.replace("\\\\", "<br/>")
    body = replace_cmd_with_arg(body, "textbf", lambda a: f"<b>{a}</b>")
    body = replace_cmd_with_arg(body, "emph", lambda a: f"<em>{a}</em>")
    body = replace_cmd_with_arg(body, "texttt", lambda a: f"<code>{a.replace(chr(92) + '_', '_')}</code>")
    body = replace_cmd_with_arg(body, "url", lambda a: f'<a href="{a}">{a}</a>')
    # Handle \href{url}{label}
    while "\\href{" in body:
        hi = body.index("\\href{")
        u, p1 = extract_braced(body, hi + len("\\href"))
        lbl, p2 = extract_braced(body, p1)
        body = body[:hi] + f'<a href="{u}">{lbl}</a>' + body[p2:]

    # Paragraphs
    blocks = re.split(r"\n\s*\n", body.strip())
    html_blocks = []
    for blk in blocks:
        s = blk.strip()
        if not s:
            continue
        if s.startswith(("<h2", "<div", "<figure", "<ul", "<ol", "@@MATH")):
            html_blocks.append(s)
        else:
            html_blocks.append(f"<p>{s}</p>")
    body_html = "\n".join(html_blocks)

    for i, mb in enumerate(math_blocks):
        body_html = body_html.replace(f"@@MATH{i}@@", mb)

    ref_items = []
    for k in cite_order:
        num = cite_map[k]
        ref_items.append(f'<li><span class="ref-num">[{num}]</span> {format_bib_entry(bib[k])}</li>')
    refs_html = f'<h2>References</h2><ol class="refs">{"".join(ref_items)}</ol>'

    title_html = (
        "Disproof of B&eacute;termin&rsquo;s Conjecture on the Derivative Functional of the "
        "Two-Dimensional Epstein Zeta Function and Sharp Breakdown of Triangular Optimality "
        "for Steep Lennard&ndash;Jones Potentials"
    )

    full_html = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8"/>
<title>Disproof of Betermin's Conjecture (2023)</title>
<link rel="stylesheet" href="https://cdn.jsdelivr.net/npm/katex@0.16.11/dist/katex.min.css">
<script defer src="https://cdn.jsdelivr.net/npm/katex@0.16.11/dist/katex.min.js"></script>
<script defer src="https://cdn.jsdelivr.net/npm/katex@0.16.11/dist/contrib/auto-render.min.js"
  onload="renderMathInElement(document.body, {{delimiters:[{{left:'\\\\[',right:'\\\\]',display:true}},{{left:'$',right:'$',display:false}}], throwOnError:false}});"></script>
<style>
  @page {{ size: A4; margin: 19mm 19mm 19mm 19mm; }}
  body {{
    font-family: "Times New Roman", "Liberation Serif", Georgia, serif;
    font-size: 10.3pt;
    line-height: 1.45;
    color: #111;
    max-width: 740px;
    margin: 0 auto;
    padding: 6px 14px 28px 14px;
  }}
  h1.title {{
    font-size: 15pt;
    line-height: 1.25;
    text-align: center;
    margin: 4px 0 8px 0;
    font-weight: 700;
  }}
  .meta {{
    text-align: center;
    font-size: 9.5pt;
    color: #374151;
    margin-bottom: 14px;
  }}
  .abstract {{
    margin: 10px 18px 14px 18px;
    padding: 10px 14px;
    background: #f9fafb;
    border-left: 3px solid #1e3a8a;
    font-size: 9.5pt;
    line-height: 1.42;
  }}
  .abstract-title {{ font-weight: 700; text-align: center; margin-bottom: 5px; font-size: 10pt; }}
  h2 {{
    font-size: 11.8pt;
    border-bottom: 0.75px solid #d1d5db;
    padding-bottom: 2px;
    margin-top: 16px;
    margin-bottom: 8px;
    page-break-after: avoid;
  }}
  p {{ text-align: justify; margin: 5.5px 0; }}
  .thm-box {{
    margin: 10px 0;
    padding: 8px 12px;
    border-left: 2.5px solid #111827;
    background: #fcfcfd;
    page-break-inside: avoid;
  }}
  .thm-head {{ font-weight: 700; margin-bottom: 4px; }}
  .thm-body {{ font-style: italic; }}
  .thm-body .katex {{ font-style: normal; }}
  .proof {{ margin: 8px 0 12px 0; text-align: justify; }}
  .proof-head {{ font-style: italic; font-weight: 600; }}
  .qed {{ float: right; font-size: 11pt; }}
  .eq-row {{
    display: flex;
    align-items: center;
    justify-content: space-between;
    margin: 5px 0;
  }}
  .eq-math {{ flex: 1; text-align: center; }}
  .eq-num {{ width: 40px; text-align: right; font-size: 9.8pt; }}
  .pub-fig {{
    margin: 10px 0;
    text-align: center;
    page-break-inside: avoid;
  }}
  .svg-wrap svg {{ max-width: 95%; height: auto; }}
  figcaption {{ font-size: 9.1pt; text-align: justify; margin-top: 5px; color: #1f2937; }}
  .pub-table {{ margin: 11px 0; page-break-inside: avoid; }}
  .tab-cap {{ font-size: 9.2pt; margin-bottom: 5px; text-align: justify; }}
  table {{
    width: 100%;
    border-collapse: collapse;
    font-size: 9.1pt;
    border-top: 1.4px solid #111;
    border-bottom: 1.4px solid #111;
  }}
  th {{ border-bottom: 0.9px solid #111; padding: 4px 5px; text-align: center; font-weight: 700; }}
  td {{ padding: 3px 5px; text-align: center; }}
  ul {{ margin: 5px 0 6px 20px; padding: 0; }}
  li {{ margin: 3px 0; text-align: justify; }}
  li.custom-li {{ list-style: none; margin-left: -14px; }}
  .li-lbl {{ font-weight: 600; margin-right: 4px; }}
  code {{ font-family: Consolas, "Courier New", monospace; font-size: 8.8pt; background: #f3f4f6; padding: 1px 3px; border-radius: 2px; }}
  .vspace {{ height: 6px; }}
  .svspace {{ height: 3px; }}
  ol.refs {{ list-style: none; padding-left: 0; font-size: 8.9pt; line-height: 1.38; }}
  ol.refs li {{ margin-bottom: 4px; padding-left: 26px; text-indent: -26px; }}
  .ref-num {{ font-weight: 600; margin-right: 4px; }}
  .katex-display {{ margin: 0.4em 0 !important; }}
</style>
</head>
<body>
  <h1 class="title">{title_html}</h1>
  <div class="meta">
    <b>Dajun Sun</b><br/>
    Yangzhou University, Yangzhou, China<br/>
    Email: <a href="mailto:moyu474qwq@163.com"><code>moyu474qwq@163.com</code></a> &nbsp;|&nbsp;
    ORCID: <a href="https://orcid.org/0009-0003-4017-4419"><code>0009-0003-4017-4419</code></a> &nbsp;|&nbsp;
    Zenodo: <a href="https://doi.org/10.5281/zenodo.24585656"><code>10.5281/zenodo.24585656</code></a>
  </div>
  {body_html}
  {refs_html}
</body>
</html>
"""
    preview_dir = root / "preview"
    preview_dir.mkdir(exist_ok=True)
    html_path = preview_dir / "paper_preview.html"
    pdf_path = root / "paper" / "paper_preview.pdf"
    html_path.write_text(full_html, encoding="utf-8")

    chrome = r"C:\Program Files\Google\Chrome\Application\chrome.exe"
    subprocess.run(
        [
            chrome,
            "--headless=new",
            "--disable-gpu",
            "--no-pdf-header-footer",
            "--virtual-time-budget=10000",
            f"--print-to-pdf={pdf_path}",
            html_path.resolve().as_uri(),
        ],
        check=True,
    )
    print(f"Rebuilt HTML preview: {html_path}")
    print(f"Rebuilt PDF preview:  {pdf_path} ({pdf_path.stat().st_size:,} bytes)")


if __name__ == "__main__":
    build_html_and_pdf()
