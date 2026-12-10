"""Stage 9 - report generation (HTML via Jinja2 + JSON)."""
from __future__ import annotations

from pathlib import Path

from jinja2 import Environment, FileSystemLoader, select_autoescape

from ..evidence import Findings
from ..interpretation.matcher import short_name

_env = Environment(loader=FileSystemLoader(Path(__file__).parent / "templates"),
                   autoescape=select_autoescape(["html", "j2"]))
_env.filters["short"] = short_name


def render_html(findings: Findings, out: Path) -> Path:
    out.write_text(_env.get_template("report.html.j2").render(f=findings))
    return out


def write_json(findings: Findings, out: Path) -> Path:
    out.write_text(findings.model_dump_json(indent=2))
    return out
