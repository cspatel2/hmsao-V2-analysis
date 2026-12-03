"""Progress bars and step timing for long-running examples."""

from __future__ import annotations

import threading
import time

from glowrs.examples import Progress
from tqdm import tqdm


def with_progress(description: str, run):
    """Calls `run(progress)` while a tqdm bar follows the `Progress` counter, one bar per stage.

    `run` must release the GIL during its native call for the bar to update live.
    """
    progress = Progress()
    finished = threading.Event()

    def report() -> None:
        stage, bar = None, None
        while True:
            stopping = finished.is_set()
            total = progress.total
            if total:
                done = progress.done()
                if (
                    bar is None
                    or progress.stage != stage
                    or bar.total != total
                    or done < bar.n
                ):
                    if bar is not None:
                        bar.close()
                    stage = progress.stage
                    steps = f"[{progress.step}/{progress.steps}] " if progress.steps else ""
                    bar = tqdm(
                        total=total,
                        desc=f"{steps}{stage or description}",
                        dynamic_ncols=True,
                    )
                bar.n = done
                bar.refresh()
            if stopping:
                break
            finished.wait(0.5)
        if bar is not None:
            bar.close()

    thread = threading.Thread(target=report)
    thread.start()
    try:
        return run(progress)
    finally:
        finished.set()
        thread.join()


class StepTimer:
    """Records wall-clock time per stage of an example."""

    def __init__(self) -> None:
        self._steps: list[tuple[str, float]] = []
        self._start = time.perf_counter()

    def mark(self, label: str) -> None:
        """Records the time since the previous mark under `label`."""
        now = time.perf_counter()
        self._steps.append((label, now - self._start))
        self._start = now

    def report(self) -> None:
        """Prints the recorded step times in seconds and their total."""
        total = sum(elapsed for _, elapsed in self._steps)
        width = max(len(label) for label, _ in self._steps)
        num = len(f"{len(self._steps)}")
        print("\nStep timing:")
        for i, (label, elapsed) in enumerate(self._steps):
            print(f"  {i + 1:0{num}}  {label:<{width}}  {elapsed:8.2f} s")
        print(f"  {'total':<{width}}  {total:8.2f} s")
