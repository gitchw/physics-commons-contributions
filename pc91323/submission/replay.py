"""Compile, regenerate, verify and compare the full transcript. No downloads."""
import os
from pathlib import Path
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent


def replay():
    # All outputs, including compiler temporary files, stay under the current
    # directory. The temporary directory is removed after the replay.
    with tempfile.TemporaryDirectory(prefix="pc91323-", dir=Path.cwd()) as tmp:
        env = os.environ.copy()
        for key in ("TEMP", "TMP", "TMPDIR", "XDG_CACHE_HOME", "PYTHONPYCACHEPREFIX",
                    "PIP_CACHE_DIR", "UV_CACHE_DIR", "HF_HOME", "CCACHE_DIR"):
            env[key] = tmp
        exe = Path(tmp) / ("enumerate.exe" if os.name == "nt" else "enumerate")
        rows = Path(tmp) / "filters.txt"
        flags = ["-O3", "-std=c++11", "-Wall", "-Wextra", "-pedantic"]
        if os.name == "nt":
            flags.append("-static")
        subprocess.run([env.get("CXX", "g++"), *flags, str(HERE/"enumerate.cpp"),
                        "-o", str(exe)], check=True, env=env)
        with rows.open("wb") as fp:
            generator = subprocess.run([str(exe)], check=True, env=env, stdout=fp,
                                       stderr=subprocess.PIPE, text=True)
        transcript = generator.stderr
        print(transcript, end="", flush=True)
        for args in (["template_check.py"], ["verify.py", str(rows)]):
            cmd = [sys.executable, "-B", str(HERE/args[0]), *args[1:]]
            extra = subprocess.run(cmd, check=True, env=env, stdout=subprocess.PIPE,
                                   text=True).stdout
            transcript += extra
            print(extra, end="", flush=True)
        if transcript != (ROOT/"check_output.txt").read_text(encoding="ascii"):
            raise ValueError("transcript mismatch")
        print("Reproduced check_output.txt")


if __name__ == "__main__":
    replay()
