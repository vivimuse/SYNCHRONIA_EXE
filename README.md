# SYNCHRONIA

**Seven Kuramoto oscillators compose a piece in A minor pentatonic.**
One Julia file computes the music, the sound and the video.

![Seven dots pull each other into sync while they play](preview.gif)

[01 - INITIAL ENGINE](./SYNCHRONIA_1.jl)<br>
[02 - IS RUNNING](./SYNCHRONIA_2.jl)<br>
**[03 - THE A - FINAL CODE](./SYNCHRONIA_3.jl)**

By VIVIMUSE

## How it works

Seven dots run around a circle. Each dot is a voice: piano, two pads, bells, arpeggio, bass and cello.
When a dot passes 0°, it plays a note. At first the dots move independently. Then the coupling K grows,
they pull each other together, and by the end all seven strike the last chord almost at once.

**1. The pull of the group on dot i**

$$p_i = \frac{1}{7}\sum_{j=1}^{7}\sin(\theta_j - \theta_i)$$

**2. The motion of the dot (Kuramoto model)**

$$\frac{d\theta_i}{dt} = \omega_i + K(t)\,p_i$$

This decides *when* a note sounds: at the moment θᵢ passes 0°.

**3. The pitch**

$$m_i = c_i + s_i\,\sin\left(\frac{\theta_i}{q_i} + \pi p_i\right)$$

This decides *which* note sounds: the note of A C D E G nearest to m. Pitch is counted in semitones, with C4 = 60.

**Example, the first piano note**

$$m = 63.25 + 5.125\,\sin\left(\frac{75.398}{12.875} + \pi\cdot(-0.3455)\right) = 58.13 \;\rightarrow\; \text{A3}$$

## Run it

Install [Julia](https://julialang.org/downloads/), then:

```
julia SYNCHRONIA_horizontal.jl
```

The first run downloads two packages, Cairo and FFMPEG, so it needs an internet connection.
No sample library is needed: all sounds are generated in the code.

The results appear in `SYNCHRONIA_horizontal_output`:

| File | Content |
|---|---|
| `SYNCHRONIA_horizontal.mp4` | video, 1920×1080, 30 fps, 1:32 |
| `SYNCHRONIA_horizontal.wav` | sound, 48 kHz, 24 bit |
| `SYNCHRONIA_horizontal.mid` | all notes as MIDI |
| `SYNCHRONIA_horizontal_notes.csv` | every note with its time, θ/q, p and m |

Faster options:

```
julia SYNCHRONIA_horizontal.jl --check    # only check the mathematics
julia SYNCHRONIA_horizontal.jl --midi     # MIDI and the table of notes
julia SYNCHRONIA_horizontal.jl --audio    # sound without video
```

## What you see

- **K Coupling**: how strongly the dots pull each other. It grows from 0 to 0.72.
- **R Coherence**: how close together the dots are. 0 is scattered, 1 is full sync.
- **Entry gap**: the time between the first and the last entry of the bass and the two pads in each chord. It shrinks from about 430 ms to 28 ms.
- **Harmony**: the interval or chord, read from the notes that are sounding. Mixtures shorter than 0.6 s are skipped.

## What is computed and what is chosen

**Computed:** the time and the pitch of all 112 notes. No note is written in the code.
Without coupling, 56 of the 99 pitches after the first 16 seconds would be different.

**Chosen:** the scale, the tempo, the curve of K(t), the constants below, and the turns on which each voice speaks.
The constants were found by a search, so that the formula leads through the chords C, D–A, C, Am, G–D, C, Am, G–D, Am.

| Dot | Voice | c | s | q | θ at start | Speaks on turns | Also, once R ≥ 0.5 |
|---|---|---|---|---|---|---|---|
| 1 | Piano | 63.25 | 5.125 | 12.875 | 68.9404 | 1, 4, 6 | 3 |
| 2 | Pad | 56.75 | 6.5 | 7.25 | 18.4 | 1 | |
| 3 | Pad | 64 | 3.5 | 17.25 | 34.31 | 1 | |
| 4 | Bells | 72 | 4.125 | 14 | 11.8632 | 7 | 3 |
| 5 | Arp | 67.875 | 5.25 | 28.3125 | 75.6519 | 2, 6 | 7 |
| 6 | Bass | 37 | 4.75 | 13.25 | 11.04 | 1 | |
| 7 | Cello | 52.25 | 4.25 | 32.75 | 80.23 | 1 | 5 |

A chord lasts eight turns. In the opening each dot only makes its entrance, and in the last chord every dot plays once.

## Credits

Concept, music and visuals: VIVIMUSE.

The piano timbre is derived from the Fluid (R3) GM SoundFont by Frank Wen, used under the MIT License:

> Copyright © 2000-2002, 2008 Frank Wen<br>
> Copyright © 2008 Toby Smithe
>
> Permission is hereby granted, free of charge, to any person obtaining a copy of this software and associated
> documentation files (the "Software"), to deal in the Software without restriction, including without limitation
> the rights to use, copy, modify, merge, publish, distribute, sublicense, and/or sell copies of the Software, and
> to permit persons to whom the Software is furnished to do so, subject to the following conditions:
>
> The above copyright notice and this permission notice shall be included in all copies or substantial portions of
> the Software.
>
> THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO
> THE WARRANTIES OF MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
> AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF
> CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS
> IN THE SOFTWARE.
