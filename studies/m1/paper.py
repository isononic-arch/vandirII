"""Run a headless Paper server on a test world, send console commands, and stop it.

Used by the M1 cloud test (studies/m1/README.md). Paths to the Paper jar and a Java 25 runtime come from the
environment (PAPER_JAR, JAVA) so nothing machine-specific is in git.

    python3 -m studies.m1.paper SERVER_DIR --packs vandir_height,vandir_sea_preset --level-type vandir:open_sea \
        --cmd "forceload add 0 0 511 511" --cmd "..."
"""
from __future__ import annotations

import argparse
import os
import shutil
import subprocess
import threading
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
PACKS = ROOT / "render" / "datapack"


class Paper:
    def __init__(self, server_dir, level_name="world", level_type=None, packs=(), compression="deflate",
                 view_distance=4, memory="6G", extra_props=None):
        self.dir = Path(server_dir)
        self.dir.mkdir(parents=True, exist_ok=True)
        self.level = level_name
        self.log = []
        (self.dir / "eula.txt").write_text("eula=true\n")
        props = {
            "online-mode": "false", "level-name": level_name, "view-distance": str(view_distance),
            "simulation-distance": "4", "spawn-protection": "0", "generate-structures": "false",
            "region-file-compression": compression, "max-tick-time": "-1", "sync-chunk-writes": "false",
            "spawn-monsters": "false", "spawn-animals": "false", "spawn-npcs": "false", "enable-rcon": "false",
        }
        if level_type:
            props["level-type"] = level_type
        props.update(extra_props or {})
        (self.dir / "server.properties").write_text("".join(f"{k}={v}\n" for k, v in props.items()))
        dp = self.dir / level_name / "datapacks"
        dp.mkdir(parents=True, exist_ok=True)
        for p in packs:
            dst = dp / p
            if dst.exists():
                shutil.rmtree(dst)
            shutil.copytree(PACKS / p, dst)
        self.memory = memory
        self.proc = None

    def start(self, timeout=600):
        java = os.environ.get("JAVA", "java")
        jar = os.environ["PAPER_JAR"]
        self.t0 = time.time()
        self.proc = subprocess.Popen([java, f"-Xmx{self.memory}", "-jar", jar, "--nogui"], cwd=self.dir,
                                     stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                     text=True, bufsize=1)
        threading.Thread(target=self._pump, daemon=True).start()
        return self.wait_for("Done (", timeout)

    def _pump(self):
        for line in self.proc.stdout:
            self.log.append(line.rstrip("\n"))

    def wait_for(self, text, timeout=600, start=0):
        t = time.time()
        while time.time() - t < timeout:
            for i in range(start, len(self.log)):
                if text in self.log[i]:
                    return i
            if self.proc.poll() is not None:
                raise RuntimeError("server exited:\n" + "\n".join(self.log[-40:]))
            time.sleep(0.2)
        raise TimeoutError(f"no {text!r} in {timeout} s:\n" + "\n".join(self.log[-40:]))

    def cmd(self, c, wait=None, timeout=600):
        n = len(self.log)
        self.proc.stdin.write(c + "\n")
        self.proc.stdin.flush()
        if wait:
            return self.wait_for(wait, timeout, start=n)
        time.sleep(0.5)
        return n

    def stop(self, timeout=600):
        if self.proc and self.proc.poll() is None:
            self.proc.stdin.write("stop\n")
            self.proc.stdin.flush()
            self.proc.wait(timeout)

    def forceload(self, x0, z0, x1, z1, timeout=900):
        """Force-load a block rectangle in pieces of at most 16 x 16 chunks, waiting for each."""
        for bx in range(x0, x1 + 1, 256):
            for bz in range(z0, z1 + 1, 256):
                self.cmd(f"forceload add {bx} {bz} {min(bx + 255, x1)} {min(bz + 255, z1)}",
                         wait="force load", timeout=timeout)

    def test_block(self, x, y, z, block, timeout=60):
        """True when the server says the block at x y z is `block`."""
        i = self.cmd(f"execute if block {x} {y} {z} {block}", wait="Test", timeout=timeout)
        return "Test passed" in self.log[i]

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        try:
            self.stop(120)
        except Exception:
            pass
        if self.proc and self.proc.poll() is None:
            self.proc.kill()

    def errors(self):
        keys = ("ERROR", "Exception", "WARN")
        return [l for l in self.log if any(k in l for k in keys)]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("server_dir")
    ap.add_argument("--packs", default="vandir_height,vandir_sea_preset")
    ap.add_argument("--level-type")
    ap.add_argument("--cmd", action="append", default=[])
    a = ap.parse_args()
    s = Paper(a.server_dir, level_type=a.level_type, packs=[p for p in a.packs.split(",") if p])
    s.start()
    for c in a.cmd:
        s.cmd(c)
        time.sleep(2)
    s.stop()
    print("\n".join(s.log))


if __name__ == "__main__":
    main()
