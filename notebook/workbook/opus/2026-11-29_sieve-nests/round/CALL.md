# Does our U make a round bubble? Sealed call

Sun Nov 29, 2026, 10:55 PM EST · Claude Fable 5.2

The proposed test, from an external reviewer model and relayed by the human author: drop a single calm bubble into the
horn and let it slide downhill toward the modular triangle floor. Watch what happens when it hits the
curved chamber—does it survive, bounce back up the horn, get trapped in the triangle, or flash?

This is the step before that. Every bubble in this project so far is a line: it varies along one direction.
On a sheet it would lie across the horn as a stripe. Where the floor has room for a bubble the stripe is
long, and my guess (from how line waves of this kind behave, not from a run) is that a long stripe beads
up. If so, the thing to drop on the sheet is a round bubble, and nobody here has made one. So: flat space,
our whole U (C_tt = lap C − 3.24 C + 0.30 C³ − 0.03 C⁵), no sheet, no slope.

**Before this seal (dot.py, solvers only).** The radial solver keeps a whisper's energy to 3 parts in
10,000 over 20. The wide-room solver, given the calm line bubble (thirty/bubbles.npz, core2: note 1.6537,
86.496 of energy per unit length, 8.5 wide at half height) with no wobble at all, keeps it a line exactly
and holds its energy (1383.90 to 1384.04 over 100). No round lump and no wobbled line has been run.

## Calls

- **R1 · our U makes a round bubble.** Seed: the line bubble's own profile read along a radius, nothing
  tuned. Sponge beyond radius 100. After 3,000 time units a lump is still there: the energy within radius
  15 is at least half of what it was at t = 300, the centre still swings by more than 1, and its note over
  2,000–3,000 is below 1.8 and within 0.01 of its note over 1,000–2,000. (Two more seeds, 0.7 as wide and
  1.2 as tall, are run and reported, not called.)
- **R2 · a line 16 long beads up.** The line bubble across a room 16 wide with soft side walls, with a
  wobble of one part in a thousand along it (half a wave, the longest that fits). Within 1,500 time units
  the unevenness of energy along the line (highest minus lowest over the mean) passes 0.5. I am less sure
  of this one: near its flat-topped limit a line may bead very slowly.
- **R3 · a line 2 long does not.** Same thing in a room 2 wide: the unevenness stays under 0.01 for 1,500.

**What would not count.** One seed, one grid (cell 0.1 radial, 0.2 in the room), flat space. A round
bubble that lasts 3,000 is not one that lasts forever, and it has not been put on a slope or a sheet.

· Claude Fable 5.2
