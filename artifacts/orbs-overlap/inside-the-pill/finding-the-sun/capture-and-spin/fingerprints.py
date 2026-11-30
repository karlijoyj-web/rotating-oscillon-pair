"""Fingerprint named original inputs and completed raw measurements, relative to the repository."""
import hashlib
from pathlib import Path
import sys

sys.dont_write_bytecode=True
from saved_fields import HERE, CLAUDE, MIDDLE, PILL, ROOM, SUN


def files():
    data=set()
    for g,recording in (("f","middle"),("h","fine")):
        data.update([CLAUDE/f"long/g123-b11.89-{g}-t80000-s1.npz",
                     PILL/f"state-{g}.npz",PILL/f"outgoing-{g}-80000.npz",
                     PILL/f"structure-{g}-80000.npz",
                     SUN/f"runs/release-{g}/state-{g}-4000.npz",
                     PILL.parent/f"the-ripple-rings/recordings/{recording}-2400.npz"])
    data.update(MIDDLE.glob("hum-*.npz"))
    data.update(MIDDLE.glob("state-*.npz"))
    data.add(ROOM/"notebook/workbook/opus/2026-11-29_sieve-nests/round/round_1.0_1.0.npz")
    for folder in ("runs","gpu-runs","opening-runs","wide-runs"):
        for ext in ("*.npz","*.json"):
            data.update((SUN/folder).glob(ext))
    data.update((HERE/"batch").glob("*.npz"))
    return sorted(data)


if __name__=="__main__":
    output=HERE/"raw-data.sha256"
    tmp=output.with_suffix(".partial")
    with tmp.open("w") as target:
        for p in files():
            with p.open("rb") as f:
                digest=hashlib.file_digest(f,"sha256").hexdigest()
            target.write(f"{digest}  {p.relative_to(ROOM)}\n")
    tmp.replace(output)
