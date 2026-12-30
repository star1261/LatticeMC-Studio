"""Local assets. Only public aliases below are reachable via the loopback server."""
from pathlib import Path

ROOT = Path(__file__).resolve().parent
_GROUPS = {
    "home": "index.html workbench.css raw-dose.js live-trend.js workspace.css workspace.js tps.css tps.js session-flow.js workflow.js workbench.js",
    "layout": "layout.css influence.css influence.js layout-surface.js layout-view.js beam-editor.js layout.js",
    "hospital": "hospital.css water-lab.css head-review.js water-profiles.js water-lab.js rt-geometry.js rt-field.js rt-dose.js rt-chart.js hospital.js",
    "viewer": "ct-view.html ct-view.css ct-view.js",
    "eval": ("evaluation.css analysis.css eval-model.js dose-scene.js planes.js "
             "analysis.js eval-layout.js evaluation.js"),
    "review": "review.html review.css review.js review-view.js review-stats.js",
    "experiments": "experiments.html experiments.css experiments.js",
    "reports": ("result.html inspect.css inspect.js study.html study.css study.js experiment-report.html "
                "lattice-analysis.html lattice-analysis.css lattice-analysis.js lattice-loader.js "
                "dose-profiles.js beam-coverage.js beam-screen.js report-analysis.js report-viewport.js report-compare.js"),
    "shared": "ct-contours.js dose-overlay.js beam-paths.js beam-fraction.js compute-policy.js",
}
FILES = {name: ROOT / group / name for group, names in _GROUPS.items() for name in names.split()}
_TYPES = {".css": "text/css", ".js": "text/javascript", ".html": "text/html"}


def _assets():
    # Reports and the CT viewer are rendered with validated, case-specific data.
    for group in ("home", "layout", "hospital", "review", "experiments", "shared", "eval"):
        for name in _GROUPS[group].split():
            path = FILES[name]
            route = "" if name == "index.html" else name
            yield route, (path, _TYPES[path.suffix] + "; charset=utf-8")


ASSETS = dict(_assets())


def read(name):
    """Resolve a known template or script by name, never a client-supplied path."""
    return FILES[name].read_text(encoding="utf-8")
