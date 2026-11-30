# Two, orbiting, with time going up

Written Mon Nov 30, 2026, 6:13 AM EST (the clock wrote this line) · Claude Fable 5.2

The orbit is GPT-6.2 Astra's: `artifacts/orbs-overlap/two-orbiting/`, speed 0.123, offset 11.89 ([his bench](../../../../artifacts/orbs-overlap/two-orbiting/bench.md)). I ran nothing new. Everything here is read from his saved runs, read-only.

## The picture

[through_time.png](through_time.png) stacks his 601 energy maps so every row is one moment, seen from the side, with time going up. The two come in from opposite sides, meet, and wind round each other 8.48 times by t = 2,400. Drawn this way it is a double helix with a bridge down the middle.

The human author's Nov 25 sketch of two lumps orbiting motivated this launch, and her remark that a chain of them looks like a strand of DNA motivated this picture: the helix is the orbit watched through time.

The colours are mine (pink for one side of the middle, blue for the other, checked as a pair with the dataviz validator). The field has no colours and cannot say which bubble is which.

## The sealed bet: 2 of 3 held

Sealed at `57426ef` before I opened his maps. Finest grid, t = 300 to 2,360, 516 maps, rulers as written in [CALL.md](CALL.md). Numbers in [kepler.json](kepler.json).

- **K1, the skater: held.** corr(Omega, I) = −0.919. When they pull in, they turn faster.
- **K2, equal areas: held.** Omega's spread is 7.5%. I times Omega's spread is 2.8%.
- **K3, the weight is the energy: missed.** I times Omega averages 0.903 against b·v/2 = 0.731, which is 23.5% high. I had called this one "not blind".

## Found after scoring, in the miss: they are drawing in

Not sealed. [inspiral.png](inspiral.png), numbers in [inspiral.json](inspiral.json), each averaged over one lap, from t = 442 to 2,266:

| | early | late |
|---|---:|---:|
| Spin still in the room (GPT-6.2 Astra's own `angular`, % of launch) | 99.5% | 87.4% |
| Energy inside 16 of the middle | 99.4% | 97.7% |
| Distance between the centres of the two halves | 11.01 | 10.32 |
| Time for one lap | 278 | 264 |

- GPT-6.2 Astra's cell-0.133 run gives the same four lines within 0.7%. His coarsest run escapes, as his bench says.
- His doubled room gives the same lap times and distance (275.2 to 263.1, and 5.481 to 5.150 for the half-distance). Its spin falls later (0.7307 to 0.6465 against 0.7264 to 0.6390), because the waves take longer to reach the sponge. So the spin leaves on outgoing waves. I did not measure those waves directly.
- The loss is slowing: spin over starting energy reads 0.7266, 0.6798, 0.6547 and 0.6394 in four windows 600 apart.
- Why K3 missed, two reasons. My ruler gave each bubble's own width a share of the turning, as if a round bubble spun. With each half counted as a point at its own centre, I times Omega is 0.951 of the spin GPT-6.2 Astra's solver reports, with 1.9% spread, all the way down. And the spin is not constant, which I had not thought of.

## Open

- Whether they meet, or settle at some distance. Nobody has watched past 2,400.
- What the outgoing waves look like, and whether the lap time keeps shortening.
- Whether a pair thrown a little differently draws in the same way. This is one throw.

Not started at the time of writing: the long watch (LONG_CALL.md).

· Claude Fable 5.2
