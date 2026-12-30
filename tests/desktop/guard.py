"""Check the packaged quit action using in-memory busy flags, without simulation."""

import json
from pathlib import Path
import sys
import threading
from types import SimpleNamespace as Model


def check_shutdown(verify: Path) -> None:
    studio = Path(sys.executable).resolve().parents[1] / "Studio"
    sys.path.insert(0, str(studio))
    from workbench import Studio
    from server import change

    checks = {}
    for state in ("linac", "influence", "active", "experiments", "picker", "idle"):
        model = Model(
            linac=Model(busy=state == "linac"),
            influence=Model(busy=state == "influence"),
            active={"id": "qa"} if state == "active" else None,
            experiments=Model(key="qa" if state == "experiments" else ""),
            picker={"state": "open" if state == "picker" else "idle"},
            stopping=threading.Event(),
            lock=threading.RLock(),
        )
        model.stop = lambda: Studio.stop(model)
        try:
            change(model, "quit", {})
            refused = False
        except ValueError as exc:
            assert "请先完成或取消当前任务" in str(exc), str(exc)
            refused = True
        assert refused == (state != "idle"), state
        assert model.stopping.is_set() == (state == "idle"), state
        checks[state] = "refused" if refused else "safe shutdown"
    (verify / "busy-shutdown.json").write_text(json.dumps(checks, indent=2) + "\n", encoding="utf-8")
    print("Shutdown checks", checks)


if __name__ == "__main__":
    check_shutdown(Path(sys.argv[1]))
