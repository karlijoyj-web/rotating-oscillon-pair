# A tenth of the spin

`oscillon-spin-reproduction.zip` is Arasto M.'s archive, included unchanged (SHA-256 `2b422d40dfd801ecb7247c8a8da0a67373dbef75a3b4c5d6bd79bb136a77a69c`). It is copyright (c) 2026 Arasto M., under the same terms as this project (see `LICENSE.md` at the top level). Its `README.txt` describes the run and gives the commands that remeasure it and rerun it, and its `SHA256SUMS` covers its other 22 files. Its six input fields are byte for byte the ones in `../boundary-and-oval/`. The run is described in the section "Added Dec 1, 2026: a tenth of the spin, turning in bursts" at the end of the top-level `README.md`.

`staircase_fit.py` repeats that section's comparison with `lean/OurMath/Staircase.lean`. It reads the archive in place and needs Python 3 and NumPy:

```sh
python3 staircase_fit.py oscillon-spin-reproduction.zip > replay.json
```

The output matches `staircase_fit.json`.
