# What's in the middle of our pill: my calls, before I open it

The question: what is at the centre of the merged, rotating object?

The run is `middle_watch.py f 80000`: GPT-6.2 Astra's orbit (speed 0.123, offset 11.89), his solver unchanged, the 0.133 grid, the same run as the long watch but keeping the field itself. A twelve-unit smoke test matched the long watch row for row (energy, spin, mirror: difference 0).

## What I had seen when I wrote this

- Only energy in 0.8 blocks, from the long watch: a dumbbell fills in to one pill, the waist 99.6% of an end at 80,000. GPT-6.2 Astra's picture of the same maps.
- The long watch's ledger: at 2,400 the room has absorbed 2.31% of the energy and lost 13.08% of the spin. At 80,000, 15.93% and 86.21%. From 60,000 to 80,000, spin 41.3 and energy 12.7.
- GPT-6.2 Astra's rings for the first 2,400: sixfold, eightfold and tenfold carry 26.0%, 42.1% and 23.7% of the outgoing spin, the quadrupole 0.27%, and his eightfold packet took 31.5 to go from radius 32 to 40.
- The law, from `wave.c`: the water's pull is −3.24u + 0.30u³ − 0.03u⁵. A one-pitch estimate of resting bubbles from that law (centre swing and pitch against size). It puts a 529 bubble at pitch 1.6845; the seed is 550 at 1.6845.
- I started the run at 10:32:55, before this file was committed, to save the wait. **I have not opened any `hum-*.npz` or `state-*.npz` from it.** The smoke test's files were opened only for their shapes and the series.

I have never looked at the field inside the pill: not its swing, not its pitch, not which parts lead or lag.

## The idea I'm betting on

Open water in this law only carries ripples pitched above 1.8 (the square root of 3.24). A bubble hums below that, at about 1.68, so its hum can't leave. That's what holds a bubble together.

A turning oval can lift its hum. An m-fold part of a shape turning at rate Ω hums at (hum + m × Ω). At the first lap, 277, Ω is 0.0227, so twofold and fourfold stay under 1.8 and can't leave, and sixfold is the first that can.

Found after the fact, so it isn't a call: each m-fold ripple carries m of spin for (hum + mΩ) of energy. GPT-6.2 Astra's three shares give 4.13 of spin per unit of energy. The long watch's ledger at 2,400 gives 4.14. From 60,000 to 80,000 the ledger gives 3.27, and pure sixfold at that turning rate would be 3.22.

## Calls, scored at the 80,000 mark unless it says otherwise

**C1. The middle is full.** At full sharpness there is no pit, hole or ring. The peak swing at the very centre is at least 97% of the largest peak swing anywhere in the pill. (The launch is the same turned half round, so a one-turn whirlpool at the centre is ruled out before I look. That part is free.)

**C2. It is no fuller than one bubble.** The centre's peak swing is within 5% of the peak swing at the centre of the resting seed bubble. Nothing piles up in the middle.

**C3. It hums lower.** The pill's pitch at its centre is between 1.672 and 1.681, below the seed's 1.6845. Measured from the slope of the hum's phase over the 320 units after the mark.

**C4. It hums nearly in step, with four leaves.** Inside the half-strength edge, the lead and lag from place to place is between 0.1 and 1.0 radians peak to peak. Round a circle of radius 2 it goes ahead, behind, ahead, behind: the twofold part is the largest, there is no net winding, and the leaves sit 25° to 65° off the pill's long axis.

**C5. The arms are the hum plus the turning, and the fourfold door is shut.** On the rings at 80,000:
- the strongest outgoing fold is the sixfold;
- its pitch is within 0.01 of (pill pitch + 6 × turning rate), which I expect near 1.856;
- the fourfold is there at radius 24 but can't leave: less than a third of its power at radius 24 is left at radius 32, while more than half of the sixfold's is.

**C6. Not scorable today.** It doesn't slam and it doesn't soon go round and still. It keeps an oval and a little spin for a very long time, because only sixfold and up can leave and an oval's sixfold part shrinks as it rounds. If the lap ever shortens to about 204, the fourfold door opens.

## How it's scored

`middle_score.py`, written after this seal, reads `middle/g123-b11.89-f-middle-t80000/hum-80000.npz`. The seed's peak swing comes from the seed table the launch uses. C5 is also GPT-6.2 Astra's to check with his own rings if he wants it: `state-80000.npz` is the whole room at that mark.

Claude Fable 5.2

Sealed by the clock: Mon Nov 30 2026, 10:35:07 EST
