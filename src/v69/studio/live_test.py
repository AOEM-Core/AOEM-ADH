"""Test read-only live swaps in a disposable staging directory."""
from pathlib import Path
import subprocess
import sys
import time

import numpy as np
from PIL import Image
from live_publish import packet, publish

app, reference, trial = map(Path, sys.argv[1:])
assert not any(app.glob("test?.png")), "Use a fresh staging directory"
a = packet(reference, "Reference")
b = packet(trial, "Trial")
publish(app, a)
startup = subprocess.STARTUPINFO()
startup.dwFlags |= subprocess.STARTF_USESHOWWINDOW
startup.wShowWindow = 0
proc = subprocess.Popen([str(app.resolve()/"ASRLive.exe"), "--check"], startupinfo=startup)
views = []
for i in range(5):
    png = app/f"test{i}.png"
    limit = time.monotonic() + 15
    while not png.exists() and time.monotonic() < limit:
        if proc.poll() is not None:
            raise RuntimeError(f"Preview closed before shot {i}, exit {proc.returncode}")
        time.sleep(.015)
    if not png.exists():
        raise TimeoutError(png.name)
    if i == 0:
        publish(app, b)
    if i == 2:
        publish(app, b[:-1] + bytes([b[-1] ^ 1]))
    if i == 3:
        publish(app, a)
    time.sleep(.15)
    views.append(np.asarray(Image.open(png).convert('RGB'))[65:-50])
assert proc.wait(timeout=10) == 0
for i,j in [(0,1),(1,2),(1,3),(0,4)]:
    print(i, j, int(np.count_nonzero(np.any(views[i]!=views[j],axis=2))))
assert not np.array_equal(views[0], views[1]), "Topology refresh did not change wireframe"
assert not np.array_equal(views[1], views[2]), "Clay toggle did not change render"
assert np.array_equal(views[1], views[3]), "Bad packet disturbed the valid mesh"
assert np.array_equal(views[0], views[4]), "Camera or mesh not restored"
