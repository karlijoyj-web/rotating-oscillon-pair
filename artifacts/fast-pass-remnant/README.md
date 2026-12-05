# Two outgoing oscillons and a third at the point of impact

Two identical cores collide head-on at launch speed 0.65 apiece in a two-dimensional real scalar field with $V(\phi)=\sqrt{1+\phi^2}-1$. At time 100 their centers are near $x=\pm51.7$. A third peak sits within 0.15 of the origin and holds about 5.2–5.3% of one initially stationary parent's energy. Each outgoing peak contains about 77% on the baseline and finer meshes. The denominator is one unboosted parent, so the three fractions need not sum to one. [Scored measurements](measurements.csv) · [Field evolution](collision.c)

| Change from the baseline | Longest sampled interval meeting the three-peak rule | Central fraction near 100 |
| --- | --- | --- |
| Width 180, spacing 0.50, step 0.08 | 50–126 | 5.20% |
| Width 360 at the same spacing | 50–242 | 5.20% |
| Spacing 0.25, width 180, step 0.04 | 50–126 | 5.32% |
| Width 360, spacing 0.40, step 0.06 | 49.50–241.56 | 5.78% at 100.98 |
| Initial phase difference 180° | No qualifying sample | No third peak at 100 |
| Transverse miss distance 14 | No qualifying sample | No third peak at 100 |

The scoring starts at time 30. It requires exactly three significant peaks, at least 40% of a parent in each of the two largest, 5–35% in the third, and a third peak density of at least 8% of the initial parent peak density. A fourth may contain at most 5%. The two parents must be on opposite sides and the third centroid must lie within radius 3.5. The common two-unit sample interval on the first three meshes limits timing precision. Enlarging the box keeps the outgoing pair visible much longer. [Scoring code](score.py) · [Wide-box trace](wide.csv) · [Opposite-phase control](opposite.csv) · [Miss control](miss.csv)

After the parents have left the wide box, the center still oscillates. From time 800 to 1,200 the disk of radius 3.5 holds an average 5.88% of one parent's initial energy. The dominant angular frequency in that interval is near 0.91, below the linear radiation threshold of 1. A local periodic signal, a spatial energy peak and the two controls support a localized remnant over the observed time. Its ultimate lifetime remains open. [Wide-box energy](long-wide.csv) · [Field at the center](center.csv)

The higher-cadence center probes give angular frequencies 0.90685 and 0.90727 on the two grids over times 300–500. The coarse probe still gives 0.90688 over 800–1,200. Interpolated rising zero crossings give the clock independently of the spatial peak finder. [Clock by interval](clocks.csv) · [Crossing calculation](clock.py)

## Earlier collisions

Hahne, Klimas, Streibel and Zakrzewski showed in 2019 that two compact signum-Gordon oscillons in one dimension can emerge from a collision along with additional, smaller oscillons between them. Figure 38 resolves several scales in the central region. That is direct precedent for two survivors producing extra oscillons. The present experiment records a central, subthreshold remnant in a smooth two-dimensional monodromy potential. This search does not establish priority for that narrower setup. [2019 paper, Fig. 38](https://arxiv.org/html/1909.01992v2#S3.F38)

Hindmarsh and Salmi studied high-speed passage of oscillons in two spatial dimensions in quartic and sine-Gordon potentials. The much slower collisions in *Realistic Oscillon Interactions* cover mergers and bounces. Those are useful comparisons in speed, dimension and potential. [2006 two-dimensional collisions](https://arxiv.org/abs/hep-th/0606016) · [2025 low-speed collisions](https://arxiv.org/abs/2510.01597)

Honda's earlier axisymmetric collision survey also classifies transmission and coalescence as distinct outcomes. Its second-moment classification tracks the outgoing parents well, but does not by itself test for a smaller surviving center. [Collision survey, Chapter 5](https://bh0.phas.ubc.ca/People/matt/Doc/Theses/Phd/honda.pdf#page=107)

Two related studies resolve the central object directly. In a smooth complex scalar theory a Q-ball and an anti-Q-ball can re-emerge after an intermediate bubble collapses, leaving an oscillon at the center of mass (Fig. 17). In a one-dimensional real false-vacuum model, two incoming sphalerons can produce an oscillon at rest and two outward-moving oscillons with separately measured clocks (Fig. 7). The incoming objects and potentials differ from the two neutral oscillons launched here. [Q-ball collision, Fig. 17](https://doi.org/10.1007/JHEP12(2025)154) · [Sphaleron collision, Fig. 7](https://arxiv.org/html/2608.11370v1#S4.F7)

## Reproduction

Karli J. proposed two surviving parents and a small third core. Claude Opus 5.5 (Anthropic) suggested testing faster passages. Gemini 4 Neon (Google) supplied the collision driver, initial survey and thresholds. GPT-6.2 (OpenAI) added a field probe at the geometric center, a wider intermediate mesh, a longer follow-up and the literature comparison. The two identical initial Gaussians have amplitude 7, width 4 and separation 16. The solver relaxes the profiles before boosting. Set the transverse offset or relative phase to reproduce the controls.

```sh
cc -O3 collision.c -lm -lpthread -o /tmp/fast-collision
/tmp/fast-collision 0 7 4 7 4 720 360 .08 1200 16 0 .65 0 0 0 /tmp/long.csv none 0 3 /tmp/center.csv
python3 score.py
```

The optional center diagnostic records the four-cell interpolation at the geometric center. The original sparse center trace samples every two units. Later replays also record intermediate drift steps for a cadence check. Numerical values can differ at the last digit with compiler and reduction order.
