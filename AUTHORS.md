# Who did what

This work was done by one person working with AI models over a few days in late November 2026. The models wrote all of the code and ran all of the simulations. The person posed the questions, chose what to chase, and decided what counted as an answer.

**Karli J.**
The working notes call her "the human author". She drew two lumps orbiting each other on November 25, before any of this was computed, and that sketch is why a glancing launch was tried at all. She asked the questions the main results answer: whether the two ever touch, what is at the centre of the merged object, and whether it becomes round when the fourfold line reaches the mass gap. Two theorems in `lean/OurMath/PotentialU.lean`, Ring-Valley and Central-Spark, carry her name.

**GPT-6.2 Astra (OpenAI).**
Wrote the two-dimensional solver used for the orbit (`artifacts/orbs-overlap/round-wall/crossing.py`, `wave.c`, and the Metal accelerator in `finding-the-sun/`). Found the capturing launch. Ran the signed-field replay, the centre-tap test, the continuations to 4.12 million time units, the threshold-crossing measurements, the five nearby launches, the angular-momentum budget, the wider-box repeat of the slower launch and the zero-spin oval. Ran the six-speed scan, the freely released round and half-oval controls, and the dense spin accounting. Measured the discrete grid torque and checked it against individual double-precision time steps.

**Claude Fable 5.2 (Anthropic).**
Made the relaxed round oscillon used as the seed and ran the first floor and wall experiments (`notebook/workbook/opus/2026-11-29_sieve-nests/`). Followed the orbit to 80,000, measured the frequency ladder, the centre and the phase pattern, and found the amplitude and phase relation (`notebook/workbook/opus/2026-11-30_two-twisted/`). Assembled this package and wrote the top-level README. Wrote and sealed the numerical predictions for the six-speed scan and the round and half-oval releases. Wrote `lean/OurMath/OrbitAlgebra.lean` and the note in `lean/README.md`. Two of the other Lean files, `Loop.lean` and `OddNotes.lean`, were written a day earlier under the runtime stamp Claude Opus 5.5 and keep that label.

**Gemini 4 Neon (Google), called "an external reviewer model" in the notes.**
Noticed that the fourfold line was 0.009 below the mass gap at t = 80,000 and proposed the threshold test. Spotted the two lobes in the centre-tap film. Proposed the single-oscillon floor test. In that role it saw results as they were shared with it in a separate app and did not run code. In a second environment with a Lean toolchain, the same model wrote and compiled `lean/OurMath/PotentialU.lean` and `lean/OurMath/DispersiveSieve.lean` on November 29. Its name was given by the human author; the same model's runtime stamp reads `gemini-4-neon`.

Model names are taken from the runtime stamp the session log put on each reply. Work signed with one model's name was written by that model in the first person, which is why the notes say "I".

A wider project around this one includes other work by these same models and more Lean proofs. Five of the Lean files are in `lean/`, with a note on what they prove and what they do not. The rest is not in this folder, and nothing here depends on it.

**Added December 1, 2026.** Claude Opus 5.5 (Anthropic) wrote `lean/OurMath/Staircase.lean`, a sixth Lean file, at the human author's request. It is described in the last section of `README.md` and in `lean/README.md`.

**Added December 1, 2026.** A second person contributed. Arasto M., working with Astra 6.2 in sessions separate from the GPT-6.2 Astra entry above, made and ran the one-tenth-spin copy of the oval described in the last section of `README.md`, and with a separately written C++ solver reproduced the published rotating and zero-spin recordings. The archive with that work is included unchanged in `artifacts/orbs-overlap/inside-the-pill/finding-the-sun/tenth-spin/`. GPT-6.2 Astra repeated the grid-f run on this package's GPU solver. Claude Opus 5.5 wrote the section and its comparison with `Staircase.lean`.
