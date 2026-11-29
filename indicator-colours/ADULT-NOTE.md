# Why do indicators change colour? — adult note

**Open it:** double-click `indicator-colours.html`. It's one self-contained file (about 1.8 MB) that works offline in any modern browser with 3D graphics (WebGL). No accounts and no tracking: nothing your child does leaves the browser. It takes about an hour with both side quests, so it's best spread over a few sittings. Back steps you back one screen, and tapping the onion icon next to the title jumps to any layer.

## How it's built: peel the onion
It starts from the question and peels back one assumption at a time:

1. **The colour change.** Tapping the acid and base bottles turns a glass of phenolphthalein pink and back. Zooming into the solution shows one molecule changing shape (a ring opens and closes). A short tour explains the symbols: atoms, bonds and yellow electron dots. The Key button brings this back any time.
2. **Acids and bases.**
   - Hydrogen chloride hands its almost-bare H⁺ to a water molecule's spare pair, shown in four beats: approach, stretch, snap, drift apart.
   - Ammonia's spare pair grabs an H⁺; your child taps the electrons that will do the grabbing.
   - Vinegar versus ammonia: nitrogen is the better grabber, and the leftover charge hops between vinegar's two oxygens.
   - Baking soda falls apart into CO₂ and water.
   - Back to phenolphthalein's oxygens.
   - **Side quest, how atoms join:** water, ammonia and methane are built by sharing electrons; it ends with covalent and ionic bonds.
3. **Why things have colour.**
   - Taking colours out of white light, in a liquid (the rest passes through) and in a solid (the rest bounces back). This includes black, white and see-through solids, and why glass is clear.
   - A light-packet catcher: an electron with fixed energy steps catches only matching packets, and whatever gets through mixes on a screen.
   - A highway builder: adding double bonds to a chain, with a vibrating string, a moving gap in the spectrum and a chart your child builds, up to the 11 double bonds of lycopene.
   - **Side quest, colours all around us:** carrot, tomato, leaf, turmeric, blueberry, copper sulfate, rust, gold and a butterfly wing.
4. **The indicator's highway.**
   - The rule: every atom on a highway needs a spare lane, and a carbon with four single bonds is a **roadblock**.
   - Phenolphthalein can be watched step by step: the base takes H⁺, a spare pair pushes through the ring like dominoes, and the roadblock goes flat. The highway joins up, absorbs green, and the glass turns pink.
   - Methyl orange is a push-pull: an H⁺ on the bridge lets electrons slosh the full length, so it turns red.

Then comes the **final check**, followed by the **red cabbage** capstone: one anthocyanin molecule that starts neutral (purple) and goes towards acid (red) or base (blue, green, yellow).

## Evidence of understanding
Seven first-attempt answers on new examples, with no hints and answers hidden until committed:

| Item | What it separates |
|---|---|
| Where lemon's H⁺ lands on methylamine (the fishy-smell molecule) | "a spare pair grabs H⁺" vs. "any atom" |
| A solid absorbing every colour looks black | reflection vs. transmission |
| Thymolphthalein's roadblock carbon | finding a highway break without the glow |
| Clear or coloured in acid | short highway → UV only |
| Which two H a base removes (O–H among many C–H) | "a base takes any H" |
| Absorbs orange (about 595 nm) → which colour? (wheel hidden) | "you see the absorbed colour" |
| Which chain absorbs nearer red (smaller molecule, longer highway) | "bigger molecule = deeper colour" |

If all seven are right first time, the result is "strong evidence from today". Otherwise it names the gaps and offers to revisit the right layer. This is one session's evidence, not lasting mastery. A good follow-up is asking your child to explain the whole onion out loud.

## Topic and assumptions
- **os-taxonomy:** `mt_AN2kJE6I0s` (Acids, Alkalis & pH, ages 12–13), from the os-taxonomy repository at commit `acac33d2`. Layers 3–4 go well beyond it, into conjugation and absorption (usually taught from age 16). Alignment is partial.
- **Assumed knowledge:** atoms, H⁺, acids and bases. Every technical term has tap- or hover-for-meaning help.

## Simplifications worth knowing
- **"Electron highway"** stands for a conjugated π-system. "Longer string, lower note" is the particle-in-a-box intuition, not real molecular orbitals.
- **Yellow dots and the tug-of-war** are a Lewis-structure picture, with pair positions taken from electronegativity values.
- **"Nitrogen is the better grabber"** compares basicity informally (ammonia is a stronger base than acetate). Acetate's stability is shown as resonance (the hopping double bond).
- **Chain absorption values:** 1–4 double bonds use textbook figures (171, 217, 258, 290 nm). 5–11 are approximate, from the roughly 30 nm per bond trend and carotenoid data. Real lycopene's band is broad (about 444–502 nm).
- **The packet catcher** uses sharp energy steps and simple additive colour mixing. Real molecules absorb broad bands, and the electron drops back almost immediately, mostly as heat.
- **Methyl orange's** push-pull is a qualitative charge-transfer picture. Peak values (about 465 and 505 nm) vary by source.
- **Phenolphthalein's** step-by-step mechanism is a simplified arrow-pushing story, and the monoanion step is skipped. Thymolphthalein's value (about 595 nm) wasn't checked against a primary source.
- **The red cabbage forms** (flavylium, quinoidal base, anionic base, chalcone) are simplified: real juice holds several anthocyanins, and green is a mixture of forms.
- **Gallery explanations** are short, general-knowledge summaries.

## Try at home (with an adult)
- **Red cabbage juice indicator:** boil chopped cabbage and strain it, then test lemon juice, vinegar, baking soda solution and soap.
- **Baking soda + vinegar:** the fizz from layer 2.
- **Milk + lemon juice:** acid changes the shape of milk proteins, so they clump.

## What was tested
- **Where:** in a Chromium browser pane at laptop (1280×800) and phone (375×812) sizes, via a local server. Every step ran end to end without errors, and the key screens were inspected by eye and revised.
- **Not tested:** Safari or Firefox, real touch devices, screen readers, opening the file straight from disk, and use by other children. Children's observations are the best guide for the next revision.

## Credits and rebuilding
- **Font:** Baloo 2 (SIL OFL 1.1).
- **3D:** Three.js r159 (MIT); licence texts are kept in the HTML source.
- **Shared helpers:** the opening screen and word-help helpers are adapted from the Marble Builder skill.
- **Rebuild:** `python3 build.py` rebuilds the HTML from `src/`. It reads the font and helpers from an installed copy of the Marble Builder skill.
- **Sources consulted:** OpenStax/LibreTexts (conjugation and λmax), University of Toronto UV tutorial, Bristol "Molecule of the Month" (lycopene), *Nutrients* (2019) carotenoid table, RSC Education (acid–base indicators), Wikipedia/Sigma-Aldrich (phenolphthalein, methyl orange), UCL and Wolfram (anthocyanins).
