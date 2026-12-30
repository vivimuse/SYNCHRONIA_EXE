# The end of a year.
# The beginning of another.

# The Muse made her entrance on 18.09 ;>

# From the perspective of a periodic system,
# the distinction is rather arbitrary.

# 0 ≡ 2π (mod 2π)

# The Muse has therefore decided
# to end the year with a beginning.

# Her third experiment.
# Seven oscillators.
# One emerging rhythm.

# Yes, this one took me a little longer.
# I was the last to synchronise. ;>

# // initialising_synchronia ;>

using Printf, Random

if !any(arg -> arg in ("--audio","--midi","--check"), ARGS)
    if any(isnothing ∘ Base.find_package, ("Cairo","FFMPEG"))
        import Pkg
        Pkg.activate("synchronia"; shared=true, io=devnull)
        Pkg.add([Pkg.PackageSpec(name="Cairo",version="1.1.1"), Pkg.PackageSpec(name="FFMPEG",version="0.4.6")])
    end
    using Cairo, FFMPEG
end

# A standard piano has 88 keys.
# 36 black.
# 52 white.

# At 52 BPM, playing every white key
# for exactly one beat would take
# precisely one minute.

# The lowest key?

# A.

const SCORE = (
    bpm=52., seconds=92., beats_per_bar=4, prelude_turns=11, chord_turns=8, chords=10,
    coupling_max=.75*52/54, coupling_start=13.6, coupling_end=70., open_voicing=.50,
    frequency_spread=.020, dt=1/240,
    reverb_wet=.28, master_peak=.81, fade_in=.01, fade_out=2.,
    sample_rate=48000, fps=30
)

# In 1665, Christiaan Huygens observed
# a curious sympathy between two pendulum clocks
# suspended from a common support.

# Their pendulums swung in opposite directions.
# Yet they shared a rhythm.

# The Muse wondered what would happen
# if there were seven of them.

# And if they could play music. ;>

const DOTS = (
    (name="Piano", role=:piano, turns=(1,4,6), more=(3,), intro=2, enter=0.7, center=63.25, span=5.125, gear=12.875, detune= 2/3, phase=68.9404, pan=-.08, level=.47, gate=2.4),
    (name="Pad",   role=:pad,   turns=(1,),    more=(),   intro=1, enter=2.8, center=56.75, span=6.5, gear=7.25, detune=-3/3, phase=18.4, pan=-.40, level=.30, gate=12.),
    (name="Pad",   role=:pad,   turns=(1,),    more=(),   intro=1, enter=4.3, center=64.0, span=3.5, gear=17.25, detune=-1/3, phase=34.31, pan= .40, level=.25, gate=12.),
    (name="Bells", role=:bell,  turns=(7,),    more=(3,), intro=1, enter=8.9, center=72.0, span=4.125, gear=14.0, detune=-2/3, phase=11.8632, pan=-.32, level=.135, gate=1.9),
    (name="Arp",   role=:arp,   turns=(2,6),   more=(7,), intro=1, enter=7.5, center=67.875, span=5.25, gear=28.3125, detune= 3/3, phase=75.6519, pan= .42, level=.18, gate=1.0),
    (name="Bass",  role=:bass,  turns=(1,),    more=(),   intro=1, enter=5.9, center=37.0, span=4.75, gear=13.25, detune= 0/3, phase=11.04, pan= .00, level=.25, gate=12.),
    (name="Cello", role=:cello, turns=(1,),    more=(5,), intro=0, enter=0.0, center=52.25, span=4.25, gear=32.75, detune= 1/3, phase=80.23, pan= .18, level=.18, gate=12.),
)
const N = length(DOTS)
const BASS = findfirst(d->d.role==:bass,DOTS)

beat_duration(c) = 60 / c.bpm
duration(c) = c.seconds
coupling_opens(c) = c.coupling_start * beat_duration(c)
smoothstep(x) = (u = clamp(x, 0.0, 1.0); u * u * (3 - 2u))

coupling(t, c) = c.coupling_max * smoothstep((t/beat_duration(c) - c.coupling_start) / (c.coupling_end - c.coupling_start))
order_parameter(theta) = abs(sum(cis, theta)) / length(theta)
pull(theta, i) = sum(sin(x - theta[i]) for x in theta) / length(theta)
alignment(theta, i) = sum(cos(x - theta[i]) for x in theta) / length(theta)

# [ KURAMOTO ]

# Each oscillator has its own natural frequency.
# Each is influenced by the others.

# θ̇ᵢ = ωᵢ + (K/N) Σⱼ sin(θⱼ − θᵢ)

# Huygens called it sympathy.
# Here, we call it K. ;>

function kuramoto_rhs(theta, omega, K)
    z = sum(cis, theta) / length(theta)
    [omega[i] + K * imag(z * cis(-theta[i])) for i in eachindex(theta)]
end

function rk4_step(theta, omega, t, h, c)
    k1 = kuramoto_rhs(theta, omega, coupling(t, c))
    k2 = kuramoto_rhs(theta .+ (h / 2) .* k1, omega, coupling(t + h / 2, c))
    k3 = kuramoto_rhs(theta .+ (h / 2) .* k2, omega, coupling(t + h / 2, c))
    k4 = kuramoto_rhs(theta .+ h .* k3, omega, coupling(t + h, c))
    theta .+ (h / 6) .* (k1 .+ 2 .* k2 .+ 2 .* k3 .+ k4)
end

# Seven oscillators.
# Seven initial phases.
# One shared time coordinate.

# Newton would have approved.
# Einstein might have requested clarification. ;>

function simulate(c; dots=DOTS)
    t = collect(0.0:c.dt:duration(c))
    theta = Matrix{Float64}(undef, length(t), length(dots))
    theta[1,:] = [d.phase for d in dots]
    omega = [2pi*c.bpm/60*(1 + c.frequency_spread*d.detune) for d in dots]
    for j in 2:length(t)
        theta[j, :] = rk4_step(theta[j - 1, :], omega, t[j - 1], t[j] - t[j - 1], c)
    end
    (; t, theta, K=coupling.(t, Ref(c)), R=[order_parameter(view(theta, j, :)) for j in eachindex(t)], omega)
end

function simulation_state(sim, t::Real)
    j = clamp(searchsortedlast(sim.t, t), 1, length(sim.t) - 1)
    f = clamp((t - sim.t[j]) / (sim.t[j + 1] - sim.t[j]), 0.0, 1.0)
    theta = (1-f) .* sim.theta[j, :] .+ f .* sim.theta[j+1, :]
    (theta=theta, K=(1-f)*sim.K[j]+f*sim.K[j+1], R=order_parameter(theta))
end

function time_of_phase(sim, i, target)

# Ipsa quoque adsiduo labuntur tempora motu,
# non secus ac flumen.

# — Ovid, Metamorphoses, XV.179–180

# Time itself flows in perpetual motion,
# like a river.

    phase = view(sim.theta,:,i)
    first(phase) < target <= last(phase) || return nothing
    j = searchsortedfirst(phase,target)
    sim.t[j-1] + (target-phase[j-1])/(phase[j]-phase[j-1])*(sim.t[j]-sim.t[j-1])
end

function phase_crossings(sim, i)
    turns = (floor(Int,sim.theta[1,i]/2pi)+1):floor(Int,sim.theta[end,i]/2pi)
    [time_of_phase(sim,i,2pi*k) for k in turns]
end

# [ PENTATONIC SCALES ] — FIVE NOTES ACROSS CIVILISATIONS

# The term pentatonic derives from the Greek words
# pente (five) and tonos (tone).

# Pentatonic organisation is among the oldest known
# forms of musical pitch organisation.

# Bone flutes discovered at Jiahu, China, dating from
# approximately 7000–5700 BCE, provide evidence of
# sophisticated prehistoric musical pitch systems.

# In ancient Chinese musical theory, five principal
# scale degrees were identified:

#     Gong  (宮)
#     Shang (商)
#     Jue   (角)
#     Zhi   (徵)
#     Yu    (羽)

# These tones were associated with cosmological,
# philosophical and political systems, including
# the five phases of Wu Xing:

#     Wood, Fire, Earth, Metal and Water.

# Pentatonic structures also appear in numerous
# African, Celtic, Japanese and Indigenous American
# musical traditions.

# Their precise historical origins remain unknown.
# No single civilisation can conclusively be credited
# with the invention of pentatonic music.

# From a mathematical perspective, the anhemitonic
# major pentatonic scale can be generated through
# four successive perfect fifths:

#     C → G → D → A → E

# Each pure fifth corresponds to the frequency
# ratio 3:2.

# After octave reduction and pitch ordering:

#     C — D — E — G — A

#     1 : 9/8 : 81/64 : 3/2 : 27/16

# In twelve-tone equal temperament, the corresponding
# pitch-class representation is:

#     P = {0, 2, 4, 7, 9}

# with the cyclic interval structure:

#     ΔP = (2, 2, 3, 2, 3)

#     ΣΔP = 12

# Five pitch classes.
# Twelve semitones.
# One octave.

# The recurrence of pentatonic structures across
# geographically distant cultures raises a question:
#
# Is musical organisation primarily a cultural
# invention, or does it emerge partly from shared
# acoustic and perceptual constraints?

# Mathematics does not eliminate cultural diversity.
# It reveals structural relationships within it.

# //;>

const PENTATONIC = (9,0,2,4,7)
const PITCH_NAMES = ("C","C♯","D","D♯","E","F","F♯","G","G♯","A","A♯","B")
pitch_label(m) = PITCH_NAMES[mod(m,12)+1]*string(div(m,12)-1)

const NOTE_RANGE = 24:96
const LADDER = filter(m->m%12 in PENTATONIC,collect(NOTE_RANGE))
nearest(target) = argmin(m->abs(m-target),LADDER)

function note_formula(theta, i; dots=DOTS)
    d = dots[i]
    p = pull(theta,i)
    (; p, wave=sin(theta[i]/d.gear + pi*p), target=d.center + d.span*sin(theta[i]/d.gear + pi*p))
end

function harmony(c, sim; dots=DOTS)
    first_turn = floor(Int,sim.theta[1,BASS]/2pi)+1
    map(1:c.chords) do w
        turn = first_turn+c.prelude_turns+c.chord_turns*(w-2)
        opens = w==1 ? 0.0 : time_of_phase(sim,BASS,2pi*turn-pi)
        onset = w==1 ? first(t for t in phase_crossings(sim,BASS) if t>=dots[BASS].enter*beat_duration(c)) : time_of_phase(sim,BASS,2pi*turn)
        target = note_formula(simulation_state(sim,onset).theta,BASS;dots).target
        (;opens,onset,bass=nearest(target))
    end
end
chord_number(t, chords) = max(1,searchsortedlast(chords,t;by=x->x isa Real ? x : x.opens))

struct NoteEvent
    time::Float64
    duration::Float64
    midi::Int
    velocity::Float64
    pan::Float64
    instrument::Symbol
    oscillator::Int
end

function release_limit(e,events)
    idx = findfirst(f->f.time>e.time && e.instrument==f.instrument && (e.midi==f.midi || (e.instrument!=:pad && mod(e.midi-f.midi,12) in (2,10))),events)
    isnothing(idx) ? Inf : events[idx].time-e.time-.04
end

# A clock counts oscillations.
# A pianist organises them.

# Every revolution offers an opportunity
# to produce a sound.

# The pianist reserves the right
# to remain silent. ;>


# A clockmaker spends years trying
# to eliminate fluctuations in frequency.

# A cellist spends years learning
# to control them.

function sequence(c, sim, chords; dots=DOTS, crossings=[phase_crossings(sim,i) for i in eachindex(dots)])
    beat = beat_duration(c)
    decisions = NamedTuple[]
    for (i,d) in enumerate(dots)
        w, turn, played = 0, 0, 0
        for t in crossings[i]
            now = chord_number(t,chords)
            now==w ? (turn += 1) : (w=now; turn=1)
            st = simulation_state(sim,t)
            if w==1
                t>=d.enter*beat && played<d.intro || continue
            elseif w==length(chords)
                turn==1 || continue
            else
                turn in d.turns || (turn in d.more && st.R>=c.open_voicing) || continue
            end
            played += 1
            f = note_formula(st.theta,i;dots)
            midi = nearest(f.target)
            loud = d.level*(.80+.20alignment(st.theta,i))
            push!(decisions,(;time=t,dot=i,chord=w,midi,loud,theta=st.theta,f...))
        end
    end
    sort!(decisions;by=d->(d.time,d.dot))
    events = NoteEvent[]
    for (n,a) in enumerate(decisions)
        d = dots[a.dot]
        later = findnext(b->b.dot==a.dot,decisions,n+1)
        gate = isnothing(later) ? duration(c)-a.time :
               d.role==:piano && a.chord==1 ? 2.5d.gate*beat :
               d.role==:piano && decisions[later].chord==a.chord ? d.gate*beat : min(d.gate*beat,decisions[later].time-a.time-.02)
        push!(events,NoteEvent(a.time,gate,a.midi,a.loud,d.pan,d.role,a.dot))
    end
    for (n,e) in pairs(events)
        events[n] = NoteEvent(e.time,min(e.duration,release_limit(e,events)),e.midi,e.velocity,e.pan,e.instrument,e.oscillator)
    end
    events, decisions
end

const CHORD_FORMS = (
    ("",(0,4,7)), ("m",(0,3,7)), ("sus4",(0,5,7)), ("sus2",(0,2,7)), ("m7",(0,3,7,10)), ("6",(0,4,7,9)), ("add9",(0,2,4,7)),
    ("7sus4",(0,5,7,10)), ("m(add4)",(0,3,5,7)), ("m11",(0,3,5,7,10)), ("6/9",(0,2,4,7,9)), ("9sus4",(0,2,5,7,10)),
    ("sus4(add9)",(0,2,5,7)), ("9(no3)",(0,2,7,10)), ("6/9(no3)",(0,2,7,9)), ("m7(no5)",(0,3,10)), ("7(no3)",(0,7,10)),
    ("6(no3)",(0,7,9)), ("add9(no5)",(0,2,4)))

sounding(events, t) = sort!(unique(e.midi for e in events if e.time<=t<e.time+e.duration))

function name_harmony(notes)
    isempty(notes) && return ""
    notes = sort(unique(notes))
    length(notes)<3 && return join(pitch_label.(notes),"–")
    classes = Set(mod.(notes,12))
    bass = mod(notes[1],12)
    letter(n) = PITCH_NAMES[n+1]
    length(classes)<3 && return join(letter.([bass;collect(setdiff(classes,bass))]),"–")
    for root in [bass;sort!(collect(classes))], (suffix,steps) in CHORD_FORMS
        Set(mod.(root .+ steps,12))==classes && return letter(root)*suffix*(root==bass ? "" : "/"*letter(bass))
    end
    join(letter.(sort!(collect(classes);by=n->mod(n-bass,12)))," ")
end

lasts(e, c) = e.duration>=3beat_duration(c) || e.time+e.duration>duration(c)-.01

function harmony_track(c, events, decisions; shortest=.6)
    bass = [(chord=a.chord,time=a.time) for a in decisions if a.dot==BASS]
    track = NamedTuple[]
    add(name,fade,enter,full) = (isempty(track) || last(track).name!=name) && push!(track,(;name,fade,enter,full))
    for e in events
        e.time<bass[1].time && add(name_harmony(sounding(events,e.time)),e.time-.18,e.time,e.time+.30)
    end
    for (j,b) in enumerate(bass)
        held = [e for (e,a) in zip(events,decisions) if a.chord==b.chord && lasts(e,c) && e.time+e.duration>b.time]
        entries = b.chord==1 ? [b.time] : [minimum(e.time for e in held if e.oscillator==i) for i in unique(e.oscillator for e in held)]
        main = [e.midi for e in held]
        add(name_harmony(main),min(minimum(entries),b.time-.18),b.time,max(maximum(entries),b.time+.30))
        until = j<length(bass) ? bass[j+1].time : Inf
        edges = sort!(unique([b.time;[t for e in events for t in (e.time,e.time+e.duration) if b.time<t<until]]))
        runs = NamedTuple[]
        for (from,to) in zip(edges,[edges[2:end];min(until,edges[end])])
            extra = sort!(collect(setdiff(Set(mod.(sounding(events,(from+to)/2),12)),Set(mod.(main,12)))))
            !isempty(runs) && last(runs).extra==extra ? (runs[end]=(;extra,from=last(runs).from,to)) : push!(runs,(;extra,from,to))
        end
        current = Int[]
        for r in runs
            r.to-r.from<shortest && continue
            r.extra==current && continue
            if isempty(r.extra)
                until-r.from<1.05 && continue
                add(name_harmony(main),r.from,r.from+.20,r.from+.50)
            else
                name = name_harmony([main;96 .+ r.extra])
                if r.from<last(track).full+.30
                    track[end] = merge(last(track),(;name))
                else
                    add(name,r.from-.18,r.from,r.from+.40)
                end
            end
            current = r.extra
        end
    end
    track
end

# At midnight, some open their windows
# to let the old year out
# and the new year in.

# I left mine open a little longer.

# The last chord was still resonating. 

function harmony_at(track, t)
    k = findlast(h->h.fade<=t,track)
    k===nothing && return nothing
    new = track[k]
    old = k==1 ? "" : track[k-1].name
    (;old,new=new.name,leaving=1-smoothstep((t-new.fade)/(new.enter-new.fade)),arriving=smoothstep((t-new.enter)/(new.full-new.enter)),
      opening=smoothstep((t-new.fade)/(new.enter-new.fade+.10)),closing=smoothstep((t-new.enter+.05)/(new.full-new.enter+.05)))
end

# A = 440 Hz
# Another A ? ;>

midi_frequency(note::Integer) = 440exp2((note-69)/12)

const PIANO_TIMES = (0,0.015,0.03,0.05,0.08,0.12,0.18,0.26,0.36,0.5,0.68,0.9,1.2,1.6,2.1,2.7,3.4,4.2,5)
const PIANO_TONE = Dict(
    57 => ((1.0,-1.8,"A2322333568AEHJKMLe"),
           (1.9983,0.74,"MEA777889ABCEGIMLLg"),
           (3.0006,-1.65,"MFDDFFGHIKMPRUaXahp"),
           (4.0017,-2.9,"SMKJKJJJKLOPRTYXcap"),
           (5.0091,1.01,"LFHIIIJJKMORSVZYcbr"),
           (6.0199,1.06,"VOQSQRQRTUZinllxqny"),
           (7.0352,0.97,"SMMMLLLLMOQTVaaedfw"),),
    60 => ((0.999,-1.83,"C54333334569CFFMMTk"),
           (1.9995,-2.51,"KA9877899BDGJMRTXVm"),
           (3.0019,-2.35,"OGGGGGGHIKOQRXYifjy"),
           (4.0081,-2.7,"SGFFGGFGGHKMMSTWXbr"),
           (5.0162,-3.11,"NIMLMOOPQRSTgWYcfhw"),
           (6.0325,0.86,"VONOPQOPRWXbldmoywy"),
           (7.0521,0.6,"aPOQSRSTUYZYYiisqpy"),),
    62 => ((0.999,-2.08,"C53223334579DEHUONf"),
           (1.9997,-3.04,"KA977789ABEHJOVRUZp"),
           (3.0021,3.04,"OGGGGGGHJMPQRdaimgx"),
           (4.008,2.45,"THGGHHGHIJMNOVUZZaq"),
           (5.0163,1.83,"PLOOOQQRTTUXdcafghy"),
           (6.0328,-0.79,"YRQRSTQTVZahkhstrxy"),),
    64 => ((0.9989,2.87,"D983544567AEIJMONPi"),
           (1.9996,-1.8,"ROA87789BEJKIMPUXYm"),
           (3.0026,3.02,"HBFEGHJKKLLMRNOVVXn"),
           (4.0125,-2.39,"KBBCEHKMPQRQNSbcafy"),
           (5.022,0.54,"SGFHIJKMNMObVbegmpy"),),
    67 => ((1.0,3.05,"J41212334579BHNORVp"),
           (2.0003,-2.51,"SIHGGGIJKMPUVYdgjly"),
           (3.0071,-3.11,"NIKLPNLKLMNTSaZcfhy"),
           (4.0163,-0.09,"OHJLNPRRQQTUUXfhkoy"),),
    69 => ((1.0003,-2.89,"H3112234467ADINPSVo"),
           (2.0003,-1.65,"SIGGGHIJLORaVehkmqy"),
           (3.0071,-2.25,"OKMPQOMMNNQTVcontoy"),
           (4.0165,1.86,"QKMORRVTTUXWZcgkloy"),),
    72 => ((1.0,-2.82,"H7645678ADKGFNRQTWr"),
           (2.0026,-3.08,"QEDCCCDGJJJSYTSVaew"),
           (3.0148,1.1,"NDDEFHNPNPWOPgaabex"),),
    74 => ((1.0001,2.96,"H6544678BFIFGNMPTUq"),
           (2.0023,2.23,"QFDDCDEILJMVUVTVYcv"),
           (3.0147,-0.26,"PGGHIKRQQSUWRXdbfiy"),),
)

function piano_note(midi::Int, gate::Real, fs::Int)
    key = argmin(k->abs(k-midi),keys(PIANO_TONE))
    f0 = midi_frequency(midi)
    decibels(ch) = -1.5*(findfirst(ch,"0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz")-1)
    x = zeros(ceil(Int,min(gate+3.3,4.9)*fs))
    for (ratio,phase,shape) in PIANO_TONE[key]
        level = [decibels(ch) for ch in shape]
        w = 2pi*f0*ratio/fs
        for s in 1:length(PIANO_TIMES)-1
            a,b = PIANO_TIMES[s],PIANO_TIMES[s+1]
            first_k,last_k = floor(Int,a*fs)+1,min(length(x),floor(Int,b*fs))
            slope = (level[s+1]-level[s])/(b-a)
            @inbounds for k in first_k:last_k
                x[k] += exp10((level[s]+slope*((k-1)/fs-a))/20)*cos(w*(k-1)+phase)
            end
        end
    end
    @inbounds for k in eachindex(x)
        t = (k-1)/fs
        touch = sinpi(.5min(1,t/.043))^2
        release = cospi(.5clamp((t-gate)/3.3,0,1))^2
        x[k] *= touch*(1+.32smoothstep((t-.27)/1.55))*release*sinpi(.5min(1,(length(x)-k)/(.60fs)))^2
    end
    x .*= .258/maximum(abs,x)
end

# In 1689, Domenico Gabrielli composed
# seven Ricercari for unaccompanied cello.

# Seven.

# A rather familiar number.

# The Italian verb "ricercare" means
# "to search", "to seek".

# Centuries later, the Muse is still searching.

# For absolute time.
# For synchronisation.
# For something she has yet to define.

# Meanwhile, the cello has become
# the seventh oscillator.

# Coincidence? ;>

function cello_note(midi::Int, gate::Real, fs::Int)
    hz = 440exp2((midi-69)/12)
    body = midi <= 51 ? (42,32,24,9,4,4,3,1,1,1,1,1) :
           midi <= 56 ? (51,23,13,5,7,3,1,1,1,1,1,1) :
                        (46,33,2,12,1,3,6,3,5,2,1,1)
    partials = min(length(body),floor(Int,.43fs/hz))
    attack, release = min(midi<=51 ? .60 : midi>=57 ? .70 : .665,gate*.35), 1.3
    x = zeros(Float32,ceil(Int,(gate+release)*fs))
    rng = MersenneTwister(1349+midi)
    accent = midi<=51 ? .065 : .195
    phase = bow = air = grain = 0.0
    @inbounds for i in eachindex(x)
        t = (i-1)/fs
        bow += (1-exp(-2pi*1300/fs))*(randn(rng)-bow)
        air += (1-exp(-2pi*1100/fs))*(bow-air)
        grain += (1-exp(-2pi*350/fs))*(air-grain)
        bloom = sinpi(.5min(t/.95,1))^2
        vibrato = (3.4+1.25sinpi(.81t))*bloom*sinpi(9.82t+.11sinpi(1.15t)+.026hz)
        phase += hz/fs * exp2((vibrato+.75sinpi(.73t)-3exp(-t/.14))/1200)
        pressure = .88+.12sinpi(min(1.,t/gate))+.022sinpi(.96t+.11midi)
        pressure += accent*exp(-((t-.74)/.23)^2)
        tone = .45*(air-grain)
        for k in 1:partials
            warmth = 1+.065sinpi(.77t+.39k)+.005k*air
            tone += body[k]*warmth*sinpi(2k*phase+.062k^2+.013k*sinpi(1.25t+.4k))
        end
        onset = sinpi(.5min(1.,t/attack))^2
        tail = sinpi(.5min(1.,(length(x)-i)/(fs*release)))^2
        x[i] = tone*pressure*onset*tail
    end
    sustain = view(x,clamp(round(Int,attack*fs),1,length(x)):clamp(round(Int,gate*fs),1,length(x)))
    x .*= min(.085/sqrt(sum(abs2,sustain)/length(sustain)),.29/maximum(abs,x))
end

function adsr(t::Real, gate::Real, attack::Real, decay::Real, sustain::Real, release::Real)
    t < 0 && return 0.0
    level(u) = u < attack ? sinpi(0.5u / max(attack, eps()))^2 :
               u < attack + decay ? sustain + (1-sustain)*(exp(-4(u-attack)/max(decay,eps()))-exp(-4))/(1-exp(-4)) : sustain
    t <= gate && return level(t)
    t >= gate + release && return 0.0
    level(gate) * cospi(0.5(t-gate)/max(release,eps()))^2
end

# [ ACOUSTICA // HELMHOLTZ ]

# What makes a sound recognisable?

# A piano and a cello may share
# the same fundamental frequency.

# Yet we rarely confuse the two.

# In the nineteenth century,
# Hermann von Helmholtz investigated
# the relationship between harmonic partials
# and the perception of timbre.

# An apparatus based on his design,
# preserved at the University of Cambridge,
# contains seven tuning forks.

# Seven. Again.

# Each harmonic contribution could be
# controlled independently.

# By varying their relative intensities,
# different qualities of sound emerged.

# Even the vowels of human speech
# could be synthesised.

# A.

# Once a letter.
# Once a musical note.
# Now a vowel.

# The Muse is beginning to question
# the statistical independence
# of these coincidences.

# // investigating_the_identity_of_sound ;>

function voice_spec(instrument::Symbol)
    if instrument == :pad
        return (ratios=Float64.(1:7), amps=[1.0,.29,.19,.085,.051,.027,.011],
                attack=1.15, decay=1.3, sustain=.76, release=2.25, lifetime=25.0,
                inharmonicity=0.0, cents=1.85, gain=.165, cutoff=1720.0)
    elseif instrument == :bell

    # [ INHARMONICITY ]

    # Consider A4 = 440 Hz.

    # An ideal harmonic series would contain:

    # 4 × 440 = 1760 Hz
    # 5 × 440 = 2200 Hz
    # 6 × 440 = 2640 Hz

    # The nominal partials of this bell are:

    # 4.01 × 440 = 1764.4 Hz
    # 5.02 × 440 = 2208.8 Hz
    # 6.01 × 440 = 2644.4 Hz

    # A small deviation from perfection.
    # A contribution to identity.

    # The Muse has always been interested
    # in what happens when precision
    # becomes insufficient to explain beauty.

        return (ratios=[1.,2.0,3.0,4.01,5.02,6.0], amps=[1.,.235,.092,.023,.007,.002],
                attack=.093, decay=1.10, sustain=.65, release=2.55, lifetime=2.48,
                inharmonicity=0.0, cents=.24, gain=.15, cutoff=2850.0)
    elseif instrument == :arp
        return (ratios=Float64.(1:8), amps=[1.,.35,.16,.068,.032,.016,.007,.002],
                attack=.045, decay=.44, sustain=.51, release=1.48, lifetime=1.52,
                inharmonicity=.00006, cents=.58, gain=.20, cutoff=1920.0)
    elseif instrument == :bass
        return (ratios=[1.,2.,3.,4.,5.], amps=[1.,.22,.12,.033,.012],
                attack=.061, decay=.70, sustain=.68, release=1.3, lifetime=4.5,
                inharmonicity=0.0, cents=0.0, gain=.426, cutoff=620.0)
    end
    error("Unknown instrument: $instrument")
end

function synth_note(instrument::Symbol, midi::Int, gate::Real, fs::Int)
    instrument == :piano && return piano_note(midi,gate,fs)
    instrument == :cello && return cello_note(midi,gate,fs)
    spec = voice_spec(instrument)
    n = ceil(Int, (gate + spec.release) * fs)
    tone = zeros(Float64,n)
    f0 = midi_frequency(midi)
    strings = instrument == :pad ? ((-spec.cents,.15),(0.0,.70),(spec.cents,.15)) : spec.cents == 0 ? ((0.0,1.0),) : ((-spec.cents,.43),(0.0,.26),(spec.cents,.31))
    for (partial, (ratio, amp)) in enumerate(zip(spec.ratios,spec.amps))
        base_frequency = f0 * ratio * sqrt(1 + spec.inharmonicity*ratio^2)
        base_frequency > .44fs && continue

        tau = spec.lifetime / (1 + .22*(partial-1)) * (220 / max(f0,110))^.14
        damping = exp(-1/(tau*fs))
        for (cents,weight) in strings
            w = 2pi*base_frequency*exp2(cents/1200)/fs
            co,si = cos(w)*damping,sin(w)*damping

            phase = instrument == :pad ? .31partial : .075partial
            re,im = cos(phase)*amp*weight,sin(phase)*amp*weight
            @inbounds for k in 1:n
                tone[k] += im
                re,im = re*co-im*si, re*si+im*co
            end
        end
    end

    a = 1-exp(-2pi*spec.cutoff/fs)
    z1=0.0; z2=0.0
    result=zeros(Float32,n)
    normgain=spec.gain / sqrt(sum(abs2,spec.amps))
    @inbounds for k in 1:n
        t=(k-1)/fs
        z1 += a*(tone[k]-z1)
        z2 += a*(z1-z2)
        result[k] = z2 * adsr(t,gate,spec.attack,spec.decay,spec.sustain,spec.release) * normgain
    end
    result
end

function room_reverb!(audio::Matrix{Float32}, fs::Int; wet=.22, decay_seconds=2.5)
    n=size(audio,1)
    lengths=round.(Int,[1493,1601,1867,2111,2381,2677,3011,3433].*(fs/48000))
    buffers=[zeros(Float64,max(1,d)) for d in lengths]
    heads=ones(Int,8); damp=zeros(8); out=zeros(8)
    feedback=10.0 .^ (-3 .* lengths ./ (fs*decay_seconds))
    earlyL=round.(Int,[.023,.047,.073,.101].*fs)
    earlyR=round.(Int,[.031,.059,.083,.113].*fs)
    inputL=copy(@view audio[:,1]); inputR=copy(@view audio[:,2])
    lastsend=0.0; hp=0.0
    @inbounds for k in 1:n
        send=.5*(Float64(inputL[k])+Float64(inputR[k]))

        hp=.9825*hp+send-lastsend; lastsend=send
        for j in 1:8
            raw=buffers[j][heads[j]]
            damp[j] += .27*(raw-damp[j])
            out[j]=damp[j]
        end
        avg=.25sum(out)
        for j in 1:8
            buffers[j][heads[j]] = .24hp + feedback[j]*(out[j]-avg)
            heads[j]=heads[j] == lengths[j] ? 1 : heads[j]+1
        end
        l=.5*(out[1]-out[2]+out[3]-out[4])
        r=.5*(out[5]-out[6]+out[7]-out[8])
        for j in 1:4
            k>earlyL[j] && (l += (.19/j)*inputL[k-earlyL[j]])
            k>earlyR[j] && (r += (.19/j)*inputR[k-earlyR[j]])
        end
        audio[k,1] += wet*l
        audio[k,2] += wet*r
    end
    audio
end

function master_audio!(audio::Matrix{Float32}, fs::Int; target_peak_db=-1.5,
                       fade_in_seconds=1.8, fade_out_seconds=9.0)
    n=size(audio,1)

    pole=exp(-2pi*15/fs)
    previous=zeros(2); state=zeros(2)
    env=0.0; attack=exp(-1/(.012fs)); release=exp(-1/(.22fs))
    for k in 1:n
        @inbounds for ch in 1:2
            x=Float64(audio[k,ch]); state[ch]=x-previous[ch]+pole*state[ch]; previous[ch]=x
            audio[k,ch]=state[ch]
        end
        peak=max(abs(state[1]),abs(state[2]))
        coeff=peak>env ? attack : release
        env=coeff*env+(1-coeff)*peak

        gain=env>.30 ? (.30/env)^.375 : 1.0
        @inbounds audio[k,1]*=gain
        @inbounds audio[k,2]*=gain
    end
    peak=maximum(abs,audio)
    gain=peak>0 ? 10.0^(target_peak_db/20)/peak : 1.0
    fadein=min(fade_in_seconds,n/(4fs)); fadeout=min(fade_out_seconds,n/(2fs))
    @inbounds for k in 1:n
        t=(k-1)/fs; remaining=(n-k)/fs
        fade=(t<fadein ? sinpi(.5t/fadein)^2 : 1.0)*(remaining<fadeout ? sinpi(.5remaining/fadeout)^2 : 1.0)
        audio[k,1]*=gain*fade; audio[k,2]*=gain*fade
    end
    audio
end

# In Book III of his Metamorphoses,
# Ovid tells the story of a nymph
# condemned to repeat the words of others.

# In my third experiment,
# I gave her a piano.

# ( maybe even Steinway // ;> ) 

# An echo is a reflection of sound.

# At 20°C, sound travels through dry air
# at approximately 343 metres per second.

# Δt = 2d / v
# d  = vΔt / 2

# Distance becomes delay.
# Geometry becomes rhythm.

# Curious how often a question about time
# turns out to be a question about space.

function piano_echo!(mix,note,e,offset,stop,c,final)
    fs = c.sample_rate
    repeats = final ? (.148,.072,.035,.017) : (.091,.038,.016)
    for (j,level) in pairs(repeats)
        delay = round(Int,(j*(final ? .50 : .375)+.009isodd(j))*beat_duration(c)*fs)
        n = min(length(note),size(mix,1)-offset-delay)
        isfinite(stop) && (n=min(n,floor(Int,stop*fs)-delay))
        n>.20fs || continue
        pan = isodd(j) ? .38 : -.34
        gain = e.velocity*level
        l,r = gain*cospi((1+pan)/4),gain*sinpi((1+pan)/4)
        fade = min(floor(Int,.54fs),n÷2)
        smooth = 1-exp(-2pi*(1950/j)/fs)
        z = 0.
        @inbounds for k in 1:n
            z += smooth*(note[k]-z)
            v = z*(k>n-fade ? sinpi(.5(n-k)/fade)^2 : 1.)
            mix[offset+delay+k,1] += l*v
            mix[offset+delay+k,2] += r*v
        end
    end
end

function render_audio(c,events,chords)
    fs = c.sample_rate
    audio = zeros(Float32,round(Int,duration(c)*fs),2)
    cache = Dict{Tuple{Symbol,Int,Float64},Vector{Float32}}()
    for e in events
        note = get!(cache,(e.instrument,e.midi,e.duration)) do
            synth_note(e.instrument,e.midi,e.duration,fs)
        end
        offset = round(Int,e.time*fs)
        left,right = cospi((e.pan+1)/4)*e.velocity, sinpi((e.pan+1)/4)*e.velocity
        stop = release_limit(e,events)+.30
        e.instrument==:piano && piano_echo!(audio,note,e,offset,stop,c,e.time>=last(chords).opens)
        n = min(length(note),size(audio,1)-offset)
        cut = stop < n/fs
        cut && (n=floor(Int,stop*fs))
        fade = min(round(Int,(e.instrument==:piano ? .92 : .75)*fs),n÷2)
        @inbounds for k in 1:n
            tail = cut && k>n-fade ? sinpi(.5(n-k)/fade)^2 : 1.
            audio[offset+k,1] += left*note[k]*tail
            audio[offset+k,2] += right*note[k]*tail
        end
    end
    room_reverb!(audio,fs; wet=c.reverb_wet,decay_seconds=3.55)
    master_audio!(audio,fs; target_peak_db=20log10(c.master_peak),fade_in_seconds=c.fade_in,fade_out_seconds=c.fade_out)
end

function write_audio(path,audio,c)
    all(isfinite,audio) && 0<maximum(abs,audio)<1 || error("Invalid audio samples")
    pcm = Vector{UInt8}(undef,3length(audio))
    @inbounds for i in axes(audio,1), ch in 1:2
        sample = round(Int,8388607audio[i,ch])
        index = 6(i-1)+3(ch-1)
        for byte in 0:2
            pcm[index+byte+1] = (sample >> (8byte)) & 255
        end
    end
    open(path,"w") do io
        write(io,"RIFF",htol(UInt32(36+length(pcm))),"WAVEfmt ")
        write(io,htol.(UInt32[16,0x00020001,c.sample_rate,6c.sample_rate]))
        write(io,htol.(UInt16[6,24]),"data",htol(UInt32(length(pcm))),pcm)
    end
end

function midi_vlq(x::Integer)
    x>=0 || error("Negative MIDI delta")
    bytes=UInt8[x&0x7f]
    while (x >>= 7)>0
        pushfirst!(bytes,UInt8((x&0x7f)|0x80))
    end
    bytes
end
midi_be16(io,x)=write(io,hton(UInt16(x)))
midi_be32(io,x)=write(io,hton(UInt32(x)))
function midi_chunk(io,name,data)
    write(io,name);midi_be32(io,length(data));write(io,data)
end

function write_midi(path::AbstractString, events,c; ticks_per_quarter=960)
    programs=Dict(:piano=>0,:pad=>89,:bass=>33,:arp=>10,:bell=>14,:cello=>42)
    tracks=Vector{Vector{UInt8}}()
    conductor=IOBuffer();tempo=round(Int,60_000_000/c.bpm)
    write(conductor,UInt8[0,0xff,0x51,3,(tempo>>16)&255,(tempo>>8)&255,tempo&255])
    write(conductor,UInt8[0,0xff,0x58,4,4,2,24,8])
    name=collect(codeunits("VIVIMUSE // SYNCHRONIA"))
    write(conductor,UInt8[0,0xff,0x03]);write(conductor,midi_vlq(length(name)));write(conductor,name)
    end_tick=round(Int,duration(c)*c.bpm/60*ticks_per_quarter)
    write(conductor,midi_vlq(end_tick));write(conductor,UInt8[0xff,0x2f,0])
    push!(tracks,take!(conductor))
    for (j,d) in enumerate(DOTS)
        own=filter(e->e.oscillator==j,events)
        isempty(own) && continue
        channel=j-1
        msgs=Tuple{Int,Int,Vector{UInt8}}[]
        push!(msgs,(0,-3,UInt8[0xc0+channel,programs[d.role]]))
        title=collect(codeunits("$j $(d.name)"))
        push!(msgs,(0,-4,vcat(UInt8[0xff,0x03],midi_vlq(length(title)),title)))

        push!(msgs,(0,-2,UInt8[0xb0+channel,91,38]))
        for e in own
            on=round(Int,e.time*c.bpm/60*ticks_per_quarter)
            off=max(on+1,round(Int,(e.time+e.duration)*c.bpm/60*ticks_per_quarter))
            velocity=clamp(round(Int,e.velocity*110),1,127)
            pan=clamp(round(Int,64+63e.pan),0,127)
            push!(msgs,(on,0,UInt8[0xb0+channel,10,pan]))
            push!(msgs,(on,1,UInt8[0x90+channel,e.midi,velocity]))
            push!(msgs,(off,-1,UInt8[0x80+channel,e.midi,0]))
        end
        sort!(msgs;by=x->(x[1],x[2]));buf=IOBuffer();previous=0
        for (tick,priority,msg) in msgs
            write(buf,midi_vlq(tick-previous));write(buf,msg);previous=tick
        end
        write(buf,midi_vlq(max(0,end_tick-previous)));write(buf,UInt8[0xff,0x2f,0])
        push!(tracks,take!(buf))
    end
    open(path,"w") do io
        write(io,"MThd");midi_be32(io,6);midi_be16(io,1);midi_be16(io,length(tracks));midi_be16(io,ticks_per_quarter)
        for track in tracks
            midi_chunk(io,"MTrk",track)
        end
    end
    path
end

# A.Scriabin.
# Prometheus, The Poem of Fire, Op. 60.

# At the very top of the orchestral score,
# Scriabin placed a part for light.

# Luce.

# Two independent lines of colour,
# unfolding at different temporal scales.

# A visual counterpoint.

# More than a century later,
# the Muse encountered an interesting
# coincidence while writing a MIDI file.

# FF 2F 00

# In the Standard MIDI File format,
# these three bytes indicate the end of a track.

# In hexadecimal RGB notation,
# the same three bytes become #FF2F00.

# Red   = 255
# Green = 47
# Blue  = 0

# A rather convincing shade of fire.

# The same three bytes.
# Two entirely different interpretations.

# In one system, the music ends.
# In another, a colour appears.

# Somewhere between sound and light
# lies the question of representation.

# The Muse suspects that Scriabin
# would have enjoyed this particular accident.
# //;>

const INK = (0.043,0.044,0.066)
const MILK = (0.992,0.989,1.0)
const FOG = (0.69,0.675,0.757)
const MAUVE = (0.762,0.687,1.0)
const GOLD = (1.0,0.817,0.326)
const MONO = Sys.isapple() ? "Menlo" : Sys.iswindows() ? "Consolas" : "DejaVu Sans Mono"
const TYPE = Sys.isapple() ? "Helvetica Neue" : Sys.iswindows() ? "Arial" : "Inter"
const MATH_FACE = Sys.islinux() ? "Latin Modern Math" : "Georgia"
const TITLE_FACE = Sys.islinux() ? "FreeSerif" : "Georgia"
const MATH_ITALIC = Dict('p'=>"𝑝",'d'=>"𝑑",'t'=>"𝑡",'K'=>"𝐾",'m'=>"𝑚",'c'=>"𝑐",'s'=>"𝑠",'q'=>"𝑞",'j'=>"𝑗",'θ'=>"𝜃",'ω'=>"𝜔",'π'=>"𝜋")
const LAYOUT = (
    w=1920, h=1080, left=793., right=1856.,
    brand=(64,70,19.8), title=(60,126,44), scale=880, tempo=1330, small=(70,18.7), big=(123,31), harmony=(124,40), top_rule=(64,154),
    caption=(64,708,198,20.9), cx=386., cy=474., orbits=range(116.,276.;length=N), ticks=(282,285,290), hub=100, zero=(297,20.9), core=(17.6,40,23.1,50), halo=1.15,
    math=(x=64,right=708,y=(832,904,972),size=34,limits=(440,380,480),value=27,rule=1003,last=1043,note=24.2),
    k=(793.,1294.), r=(1355.,1856.), chart=(214,24,31), plot=(252.,344.,92.), rules=((793.,1856.,377.),(793.,1856.,596.)),
    gap=(421,23,117,20.9,28), bars=(547.,75.,19.,576,18.7,17.6),
    prelude=((762,159,1120,434),),
    intro=(pulses=(793,214,20.9),coupling=(1856,214,20.9),name=(793,340,76),first=(1510,282,17.6),note=(1510,340,44),align=:left,dot=(1856,282,17.6,340,40)),
    order=(416,18.7,839.,1809.,472,531,24.2,565,18.7,1.1),
    axis=905., now=1334., px=122., lanes=672., row=55., lane=(12.,34,24.2,17.6,6.5,12.), now_label=(624,16.5))
const LEAD = 1

mix(a,b,x) = a .+ (b .- a) .* clamp(x,0.,1.)
dot_color(i) = i==LEAD ? GOLD : DOTS[i].role in (:bass,:cello) ? MILK : MAUVE

tint(pen, tone, opacity=1.) = Cairo.set_source_rgba(pen,tone...,clamp(opacity,0.,1.))
function label(pen, message, left, baseline, size; tone=MILK, opacity=1., face=TYPE, align=:left, italic=false, bold=false)
    Cairo.select_font_face(pen,face,italic ? Cairo.FONT_SLANT_ITALIC : Cairo.FONT_SLANT_NORMAL,
                           bold ? Cairo.FONT_WEIGHT_BOLD : Cairo.FONT_WEIGHT_NORMAL)
    Cairo.set_font_size(pen,size)
    content = string(message)
    if align != :left
        left -= Cairo.text_extents(pen,content)[5] * (align == :right ? 1 : 0.5)
    end
    tint(pen,tone,opacity)
    Cairo.move_to(pen,left,baseline)
    Cairo.show_text(pen,content)
end

# Euclid, Elements, Book I, Definition 2.

# "A line is a breadthless length."

# Approximately 2,300 years later,
# the Muse encountered a minor inconvenience.

# Cairo requires a line width.

# width = 1.0

# My apologies, Euclid. ;>

function segment(pen, left, top, right, bottom; tone=FOG, opacity=.4, width=1.)
    tint(pen,tone,opacity)
    Cairo.set_line_width(pen,width)
    Cairo.move_to(pen,left,top)
    Cairo.line_to(pen,right,bottom)
    Cairo.stroke(pen)
end


# [ GEOMETRIA EUCLIDEA ]

# Alexandria, circa 300 BC.

# Euclid, Elements, Book III.
# Propositions 5 and 6.

# Two distinct circles sharing a common centre
# can neither intersect nor touch.

# Consider seven concentric circles
# with a common centre O
# and distinct radii r₁, r₂, ..., r₇.

# Suppose two of them meet at a point P.

# Then:

# OP = rᵢ
# OP = rⱼ

# Consequently,

# rᵢ = rⱼ

# But we initially assumed that rᵢ ≠ rⱼ.

# A contradiction.

# Quod erat demonstrandum.

# The Muse has therefore constructed
# seven trajectories mathematically incapable
# of meeting in space.

# And then she gave them time.

function disc(pen, horizontal, vertical, radius; tone=MAUVE, opacity=1., outline=0.)
    tint(pen,tone,opacity)
    Cairo.new_sub_path(pen)
    Cairo.arc(pen,horizontal,vertical,radius,0.,2pi)
    if outline>0
        Cairo.set_line_width(pen,outline)
        Cairo.stroke(pen)
    else
        Cairo.fill(pen)
    end
end

function block(pen, left, top, width, height; tone=MAUVE, opacity=1.)
    tint(pen,tone,opacity)
    Cairo.rectangle(pen,left,top,width,height)
    Cairo.fill(pen)
end

# [ V / MNEMOSYNE ]
# Nine translucent circles create this glow.
# Nine Muses were born to Memory.
# I suppose I should acknowledge
# the contribution of my eight sisters. ;>

function glow(pen,left,top,radius,tone,opacity)
    for step in 1:9
        disc(pen,left,top,radius*step/9;tone,opacity=.065opacity*(1-step/11))
    end
end

struct ChordGap
    chord::String
    starts::NTuple{3,Float64}
end

gap_start(g::ChordGap) = minimum(g.starts)
gap_end(g::ChordGap) = maximum(g.starts)
gap_ms(g::ChordGap) = 1000*(gap_end(g)-gap_start(g))
gap_label(g::ChordGap) = round(Int,gap_ms(g))

function math_text(pen,text,x,baseline,size;italic=true,tone=MILK,align=:left)
    native = Sys.islinux()
    shown = italic && native ? join(get(MATH_ITALIC,ch,string(ch)) for ch in text) : text
    label(pen,shown,x,baseline,size;face=MATH_FACE,italic=italic && !native,tone,align)
    Cairo.text_extents(pen,shown)[5]
end

function formula(pen,x,baseline,size,parts)
    for (text,kind) in parts
        if kind==:frac
            top,bottom = text
            s = .70size
            width(line) = sum(line) do (word,k)
                Cairo.select_font_face(pen,MATH_FACE,Cairo.FONT_SLANT_NORMAL,Cairo.FONT_WEIGHT_NORMAL)
                Cairo.set_font_size(pen,k==:sub ? .66s : s)
                Cairo.text_extents(pen,k==:rm || !Sys.islinux() ? word : join(get(MATH_ITALIC,ch,string(ch)) for ch in word))[5]
            end
            w = max(width(top),width(bottom))
            formula(pen,x+3+(w-width(top))/2,baseline-.62size,s,top)
            formula(pen,x+3+(w-width(bottom))/2,baseline+.34size,s,bottom)
            segment(pen,x,baseline-.27size,x+w+6,baseline-.27size;tone=MILK,opacity=.95,width=1.4)
            x += w+6
        elseif kind==:sub
            x += math_text(pen,text,x+.5,baseline+.20size,.66size;italic=!all(isdigit,text))+1.5
        elseif kind==:gap
            x += text*size
        elseif kind==:sum
            x += math_text(pen,text,x,baseline+.10size,1.18size;italic=false)
        else
            x += math_text(pen,text,x,baseline,size;italic=kind==:it)
        end
    end
    x
end

function fitted(pen,x,baseline,size,limit,parts)
    wide = formula(pen,x,-900.,size,parts)-x
    formula(pen,x,baseline,size*min(1,limit/wide),parts)
end

function backdrop(pen, c, l)
    tint(pen,INK)
    Cairo.paint(pen)
    label(pen,"V I V I M U S E",l.brand...;tone=MAUVE,face=MONO)
    label(pen,"[ SYNCHRONIA ]",l.title...;face=MONO)
    label(pen,"SCALE",l.scale,l.small...;tone=FOG,face=MONO)
    label(pen,"A minor pentatonic",l.scale,l.big...)
    label(pen,"TEMPO",l.tempo,l.small...;tone=FOG,face=MONO)
    label(pen,@sprintf("%.0f BPM",c.bpm),l.tempo,l.big...)
    segment(pen,l.top_rule[1],l.top_rule[2],l.right,l.top_rule[2];opacity=.30)
    label(pen,"KURAMOTO",l.caption[1],l.caption[3],l.caption[4];face=MONO,tone=MAUVE)
    label(pen,"N = $N",l.caption[2],l.caption[3],l.caption[4];face=MONO,tone=FOG,align=:right)
    for tick in 0:71
        angle = tick*pi/36
        major = tick%6==0
        a,b = l.ticks[1],major ? l.ticks[3] : l.ticks[2]
        segment(pen,l.cx+a*cos(angle),l.cy-a*sin(angle),l.cx+b*cos(angle),l.cy-b*sin(angle);opacity=major ? .6 : .22,width=1.2)
    end
    segment(pen,l.cx+l.hub+6,l.cy,l.cx+l.ticks[3]-2,l.cy;tone=GOLD,opacity=.50,width=1.4)
    label(pen,"0°",l.cx+l.zero[1],l.cy+6,l.zero[2];face=MONO,tone=GOLD)

    f = l.math
    fitted(pen,f.x,f.y[1],f.size,f.limits[1],(("p",:it),("1",:sub),(.28,:gap),("=",:rm),(.28,:gap),(((("1",:rm),),(("7",:rm),)),:frac),(.18,:gap),("∑",:sum),("j",:sub),(.12,:gap),("sin(",:rm),("θ",:it),("j",:sub),(.2,:gap),("−",:rm),(.2,:gap),("θ",:it),("1",:sub),(")",:rm)))
    speed = ((("d",:it),("θ",:it),("1",:sub)),(("d",:it),("t",:it)))
    fitted(pen,f.x,f.y[2],f.size,f.limits[2],((speed,:frac),(.28,:gap),("=",:rm),(.28,:gap),("ω",:it),("1",:sub),(.22,:gap),("+",:rm),(.22,:gap),("K",:it),("p",:it),("1",:sub)))
    fitted(pen,f.x,f.y[3],f.size,f.limits[3],(("m",:it),("1",:sub),(.28,:gap),("=",:rm),(.28,:gap),("c",:it),("1",:sub),(.22,:gap),("+",:rm),(.22,:gap),("s",:it),("1",:sub),(.14,:gap),("sin(",:rm),("θ",:it),("1",:sub),("/",:rm),("q",:it),("1",:sub),(.2,:gap),("+",:rm),(.2,:gap),("π",:it),("p",:it),("1",:sub),(")",:rm)))
    segment(pen,f.x,f.rule,f.right,f.rule;opacity=.30,width=1.2)
    label(pen,"Last trigger · 0°",f.x,f.last,f.note;tone=FOG)

    top,bottom,_ = l.plot
    for ((a,b),caption,tone) in ((l.k,"K  Coupling",MAUVE),(l.r,"R  Coherence",MILK))
        label(pen,caption,a,l.chart[1],l.chart[2];tone)
        for y in (top,(top+bottom)/2,bottom)
            segment(pen,a,y,b,y;opacity=top<y<bottom ? .085 : .2)
        end
    end
    for (x1,x2,y) in l.rules
        segment(pen,x1,y,x2,y;opacity=.28)
    end
    label(pen,"NOW",l.now,l.now_label...;face=MONO,tone=GOLD,align=:center)
    for i in 1:N
        segment(pen,l.axis,l.lanes+l.row*(i-1),l.right,l.lanes+l.row*(i-1);opacity=.14)
    end
end

latest(list,t) = (k = searchsortedlast(list,t;by=x->x isa Real ? x : x.time); k==0 ? nothing : list[k])

function chord_gaps(chords,decisions)
    map(2:length(chords)) do w
        entry(dot) = first(d for d in decisions if d.dot==dot && d.chord==w)
        ChordGap(name_harmony([entry(i).midi for i in 1:N if DOTS[i].role in (:bass,:pad,:cello)]),map(i->entry(i).time,(6,2,3)))
    end
end

function visual_state(c, l, sim, chords, events, decisions)
    background = Cairo.CairoRGBSurface(l.w,l.h)
    pen = Cairo.CairoContext(background)
    backdrop(pen,c,l)
    Cairo.destroy(pen)
    surface = Cairo.CairoRGBSurface(l.w,l.h)
    bydot = [filter(d->d.dot==i,decisions) for i in 1:N]
    (; surface,background,ctx=Cairo.CairoContext(surface),l,c,sim,chords,events,decisions,bydot,harmony=harmony_track(c,events,decisions),
       entered=[first(b).time for b in bydot],entries=sort([first(b) for b in bydot];by=d->d.time),
       gaps=chord_gaps(chords,decisions))
end

# [ ASTROPHYSICA // TRAPPIST-1 ]

# Somewhere in the constellation of Aquarius,
# approximately 40 light-years from Earth,
# seven planets orbit an ultracool dwarf star.

# Seven.

# The Muse has encountered this number before.

# In 2017, astronomers described a remarkable
# chain of orbital resonances within the
# TRAPPIST-1 planetary system.

# Seven planets.
# One star.
# Five three-body resonance relations.

# Their orbital periods are interconnected
# through gravitational interactions.

# For three consecutive planets,
# a Laplace-type resonance may be expressed as:

# p/P₁ - (p + q)/P₂ + q/P₃ ≈ 0

# where P denotes the orbital period
# and p and q are positive integers.

# The corresponding resonant angle is:

# Φ = pλ₁ - (p + q)λ₂ + qλ₃

# where λ denotes the mean longitude.

# For the three outermost planets,
# TRAPPIST-1f, TRAPPIST-1g and TRAPPIST-1h:

# 1/Pf - 2/Pg + 1/Ph ≈ 0

# Φ = λf - 2λg + λh

# An interesting observation.

# A quantity approaching zero
# does not necessarily imply that
# the individual phases coincide.

# During the observations reported in 2017,
# this resonant angle remained between
# approximately 176.5° and 177.5°.

# Almost π radians.

# The orbital architecture allowed astronomers
# to predict the period of the seventh planet
# before its confirmation by Kepler observations.

# Predicted orbital period: 18.766 days.
# Measured orbital period:  18.767 days.

# Luger et al. (2017)
# A seven-planet resonant chain in TRAPPIST-1.
# Nature Astronomy.
# arXiv:1703.04166

# The Muse finds this particularly fascinating.

# How much can we learn about one body
# by observing its relationship with the others?

# Gravitationally interacting planets
# and coupled Kuramoto oscillators
# obey different equations of motion.

# The analogy has its limits.

# The curiosity does not.

# Seven planets.
# Five resonance relations.

# Seven oscillators.
# Five notes of the A minor pentatonic scale.

# A, C, D, E, G.

# Another A.

# The Muse would like to clarify
# that she did not consult NASA
# before selecting the pentatonic scale.

# Their seventh planet is called TRAPPIST-1h.

# My seventh voice is the cello.

# // celestial_counterpoint ;>

function orbits!(pen, s, live, t)
    l = s.l
    cx,cy,orbits = l.cx,l.cy,l.orbits
    theta = live.theta
    here = [(cx+orbits[i]*cos(theta[i]),cy-orbits[i]*sin(theta[i])) for i in 1:N]
    awake = [clamp((t-s.entered[i])/.25,0.,1.) for i in 1:N]
    for i in 1:N
        awake[i]==0 && continue
        fresh = exp(-max(0,t-s.entered[i])/.51)
        disc(pen,cx,cy,orbits[i];tone=dot_color(i),opacity=awake[i]*((i==LEAD ? .61 : .33)+.35fresh),outline=i==LEAD ? 1.6 : 1.1)
    end
    if live.K>0
        connected = smoothstep((t-coupling_opens(s.c))/2)
        for i in 1:N, j in i+1:N
            weight = (1+cos(theta[i]-theta[j]))/2
            segment(pen,here[i]...,here[j]...;tone=MAUVE,opacity=connected*(.02+.10weight))
        end
    end
    disc(pen,cx,cy,l.hub;tone=INK)
    index = searchsortedlast(s.sim.t,t)
    for i in N:-1:1
        awake[i]==0 && continue
        x,y = here[i]
        tone = dot_color(i)
        hit = latest(s.bydot[i],t)
        age = hit===nothing ? Inf : t-hit.time
        pulse = exp(-age/.26)
        for k in 1:min(10,index-1)
            past = s.sim.theta[index-k,i]
            disc(pen,cx+orbits[i]*cos(past),cy-orbits[i]*sin(past),3.0-.17k;tone,opacity=.46*(1-k/11))
        end
        glow(pen,x,y,(21+17pulse)*l.halo,tone,1.0+live.R+pulse)
        disc(pen,x,y,(i==LEAD ? 11. : 10.)+1.2pulse;tone)
        label(pen,i,x,y+4.9,14;face=MONO,tone=INK,align=:center,bold=true)
        if age<.7
            disc(pen,x,y,12+27age;tone,opacity=.8pulse,outline=1.6)
            disc(pen,cx+orbits[i],cy,2.5+7pulse;tone,opacity=.8pulse)
        end
    end
    if t<coupling_opens(s.c)-.2
        count_in = count(<=(t),s.entered)
        label(pen,"PULSES",cx,cy-.92l.core[2],l.core[1];face=MONO,tone=MAUVE,align=:center)
        label(pen,"$count_in / $N",cx,cy+.38l.core[2],l.core[2];align=:center)
        count_in>0 && label(pen,DOTS[s.entries[count_in].dot].name,cx,cy+1.3l.core[2],l.core[3];tone=GOLD,align=:center)
        return
    end
    hit = latest(s.bydot[LEAD],t)
    label(pen,"PIANO",cx,cy-.62l.core[4],l.core[1];face=MONO,tone=GOLD,align=:center)
    label(pen,pitch_label(hit.midi),cx,cy+.55l.core[4],l.core[4];tone=GOLD,align=:center)
end

function arrow!(pen, from, to, y, tone)
    head = .30(to-from)
    segment(pen,from,y,to,y;tone,width=2.2,opacity=1.)
    segment(pen,to-head,y-head,to,y;tone,width=2.2,opacity=1.)
    segment(pen,to-head,y+head,to,y;tone,width=2.2,opacity=1.)
end

function numbers!(pen,s,t)
    now = floor(4t)/4
    live = simulation_state(s.sim,now)

    # -0.004 and +0.004
    # appear identical on this display.

    # 0.00

    # For a moment, the Muse believed
    # she had achieved absolute agreement.

    # Then she requested another decimal place.

    minus(x) = replace(x,"-0.00"=>"0.00","+0.00"=>"0.00","-"=>"−")
    f = note_formula(live.theta,LEAD)
    g = s.l.math
    value(y,text,tone) = label(pen,minus(text),g.right,y,g.value;tone,align=:right)
    value(g.y[1]-2,@sprintf("%+.2f",f.p),MAUVE)
    value(g.y[2]-1,@sprintf("%.2f rad/s",s.sim.omega[LEAD]+live.K*f.p),MAUVE)
    value(g.y[3]-2,@sprintf("%.1f",f.target),GOLD)
    struck = latest(s.bydot[LEAD],t)
    struck===nothing && return
    value(g.last,pitch_label(struck.midi),GOLD)
    x = g.right-Cairo.text_extents(pen,pitch_label(struck.midi))[5]-.42g.value
    arrow!(pen,x-.80g.value,x,g.last-.34g.value,GOLD)
    label(pen,@sprintf("%.1f",struck.target),x-1.22g.value,g.last,g.value;tone=GOLD,align=:right)
end

# In 628 AD, Brahmagupta described
# positive numbers as fortunes
# and negative numbers as debts.

# A debt subtracted from zero
# becomes a fortune.

# 0 - (-1) = 1

# The Muse would like to discuss
# this particular theorem with her bank. 

# //;>

extent(pen,text,size) = (label(pen,"",0,0,size); isempty(text) ? 0. : Cairo.text_extents(pen,text)[5])

function harmony_label!(pen,s,t)
    l = s.l
    label(pen,"HARMONY",l.right,l.small...;tone=FOG,face=MONO,align=:right)
    shown = harmony_at(s.harmony,t)
    shown===nothing && return
    old,new = shown.old,shown.new
    y,size = l.harmony
    before,after = extent(pen,old,size),extent(pen,new,size)
    stem = first(new,count(_->true,Iterators.takewhile(x->x[1]==x[2],zip(old,new))))
    if !isempty(stem)
        before = after = before+(after-before)*(after>before ? shown.opening : shown.closing)
        label(pen,stem,l.right-before,y,size;tone=MAUVE)
    end
    rest(name) = chop(name;head=length(stem),tail=0)
    root = extent(pen,stem,size)
    shown.leaving>0 && label(pen,rest(old),l.right-before+root,y,size;tone=MAUVE,opacity=shown.leaving)
    shown.arriving>0 && label(pen,rest(new),l.right-after+root,y,size;tone=MAUVE,opacity=shown.arriving)
end

# Some 4,000 years ago, the Babylonians
# celebrated the New Year in spring
# with a festival called Akitu.

# In 153 BC, Roman consuls began taking
# office on 1 January.

# January was named after Janus,
# the Roman god of beginnings and transitions.

# One face looked into the past.
# The other looked into the future.

# Two directions.
# One moment.

# The Muse calls it t = 0. ;>

function history!(pen,s,t,values,span,limit,tone)
    left,right = span
    _,bottom,height = s.l.plot
    extent = clamp(t/s.sim.t[end],0,1)*(right-left)
    columns = max(1,ceil(Int,extent))
    tint(pen,tone,.95)
    Cairo.set_line_width(pen,2.3)
    y = bottom
    for k in 0:columns
        index = clamp(searchsortedlast(s.sim.t,t*k/columns),1,length(values))
        y = bottom-height*values[index]/limit
        x = left+extent*k/columns
        k==0 ? Cairo.move_to(pen,x,y) : Cairo.line_to(pen,x,y)
    end
    Cairo.stroke(pen)
    disc(pen,left+extent,y,3.8;tone)
end

function charts!(pen,s,live,t)
    l = s.l
    label(pen,@sprintf("%.2f",live.K),l.k[2],l.chart[1]+1,l.chart[3];face=MONO,tone=MAUVE,align=:right)
    label(pen,@sprintf("%.2f",live.R),l.r[2],l.chart[1]+1,l.chart[3];face=MONO,align=:right)
    history!(pen,s,t,s.sim.K,l.k,s.c.coupling_max,MAUVE)
    history!(pen,s,t,s.sim.R,l.r,1.,MILK)
end

# In England, the year 1751 lasted only 282 days.

# It began on 25 March
# and ended on 31 December.

# Parliament changed the beginning of the year.

# The Earth was not consulted. ;>

function gap_history!(pen,s,t)
    l = s.l
    gaps = s.gaps
    y,size,shift,words,value = l.gap
    base,height,half,names,name_size,number = l.bars
    n = count(g->gap_end(g)<=t,gaps)
    limit = maximum(gap_ms,gaps)
    label(pen,"Entry gap",l.left,y,size)
    label(pen,"Bass + two pads",l.left+shift,y,words;tone=FOG)
    n>0 && label(pen,"$(gap_label(gaps[n])) ms",l.right,y+1,value;face=MONO,align=:right,tone=GOLD)
    step = (l.right-l.left)/length(gaps)
    segment(pen,l.left,base,l.right,base;opacity=.4)
    for (i,g) in enumerate(gaps)
        x = l.left+(i-.5)*step
        tone = i==n ? GOLD : i<n ? MILK : FOG
        label(pen,g.chord,x,names,name_size;tone,align=:center,opacity=i<=n ? 1. : .5)
        i<=n || continue
        grow = smoothstep((t-gap_end(g))/.35)
        h = height*gap_ms(g)/limit*grow
        block(pen,x-half,base-h,2half,h;tone=i==n ? GOLD : MAUVE,opacity=i==n ? .96 : .65)
        label(pen,string(gap_label(g)),x,base-6-h,number;tone,face=MONO,align=:center,opacity=grow)
    end
end

function prelude!(pen,s,t)
    l = s.l
    after = t-coupling_opens(s.c)
    after>=.8 && return
    for area in l.prelude
        block(pen,area...;tone=INK,opacity=1-smoothstep((after-.1)/.6))
    end
    a = 1-smoothstep((after+.4)/.4)
    a<=0 && return
    entries = s.entries
    current = count(d->d.time<=t,entries)
    p = l.intro
    label(pen,"INDEPENDENT PULSES",p.pulses...;face=MONO,tone=MAUVE,opacity=a)
    label(pen,"K = 0",p.coupling...;face=MONO,tone=FOG,align=:right,opacity=a)
    label(pen,current==0 ? "Seven voices" : DOTS[entries[current].dot].name,p.name...;face=TITLE_FACE,opacity=a)
    if current>0
        d = entries[current]
        label(pen,"FIRST NOTE",p.first...;face=MONO,tone=FOG,align=p.align,opacity=a)
        label(pen,pitch_label(d.midi),p.note...;face=TITLE_FACE,tone=GOLD,align=p.align,opacity=a)
        x,y,size,number_y,number_size = p.dot
        label(pen,"NEW DOT",x,y,size;face=MONO,tone=FOG,align=:right,opacity=a)
        label(pen,@sprintf("%02d",d.dot),x,number_y,number_size;face=MONO,align=:right,opacity=a)
    end
    title_y,title_size,x1,x2,line_y,names_y,names_size,times_y,times_size,z = l.order
    label(pen,"ORDER OF ENTRY",l.left,title_y,title_size;tone=FOG,face=MONO,opacity=a)
    xpos(k) = x1+(x2-x1)*(k-1)/(N-1)
    segment(pen,x1,line_y,x2,line_y;opacity=.28a,width=1.4)
    if current>1
        reach = smoothstep((t-entries[current].time)/.35)
        segment(pen,x1,line_y,xpos(current-1)+(xpos(current)-xpos(current-1))*reach,line_y;tone=MAUVE,opacity=.78a,width=2.)
    end
    for (k,d) in enumerate(entries)
        x = xpos(k)
        color = k==current ? GOLD : k<current ? MAUVE : FOG
        strength = k<=current ? a : .57a
        if k==current
            glow(pen,x,line_y,32z,color,2a)
            disc(pen,x,line_y,z*(17+5exp(-4(t-d.time)));tone=color,opacity=.68a,outline=1.4)
        end
        if k<=current
            disc(pen,x,line_y,11.5z;tone=color,opacity=a)
            label(pen,d.dot,x,line_y+5z,14z;tone=INK,bold=true,face=MONO,align=:center,opacity=a)
        else
            segment(pen,x,line_y-5,x,line_y+5;opacity=.5a,width=1.4)
        end
        label(pen,DOTS[d.dot].name,x,names_y,names_size;tone=color,align=:center,opacity=strength)
        label(pen,@sprintf("%.1f s",d.time),x,times_y,times_size;tone=FOG,face=MONO,align=:center,opacity=strength)
    end
end

# [ AEGYPTUS // THE OPENING OF THE YEAR ]

# Long before mechanical clocks,
# the ancient Egyptians looked towards the sky.

# Wepet-Renpet.
# The Opening of the Year.

# After approximately seventy days of invisibility,
# Sirius appeared once again before sunrise.

# The Egyptians called her Sopdet.

# Her return was associated with the annual
# inundation of the Nile.

# A star.
# A river.
# A civilisation measuring time.

# The Egyptian civil calendar consisted
# of twelve months of thirty days each,
# followed by five additional days.

# 12 × 30 + 5 = 365

# A remarkably elegant construction.

# Unfortunately, the astronomical year
# had slightly different plans.

# A discrepancy of approximately
# one day every four years.

# Gradually, the calendar and the star
# drifted out of synchronisation.

# According to the traditional Sothic cycle,
# their reunion would take approximately
# 1,460 years.

# Imagine waiting that long
# for two periodic systems to meet again.

# The Muse has given hers 92 seconds. ;>

function roll!(pen,s,t)
    l = s.l
    radius,shift,size,note_size,thick,travel = l.lane
    time_x(moment) = l.now+(moment-t)*l.px
    bottom = l.lanes+l.row*(N-.65)
    for i in 1:N
        y = l.lanes+l.row*(i-1)
        tone = dot_color(i)
        a = smoothstep((t-s.entered[i])/.3)
        a<1 && disc(pen,l.left+radius+1,y,radius;tone=FOG,opacity=.5(1-a),outline=1.3)
        disc(pen,l.left+radius+1,y,radius;tone,opacity=a)
        label(pen,i,l.left+radius+1,y+.42radius,1.2radius;face=MONO,tone=mix(FOG,INK,a),align=:center,bold=a>.5)
        label(pen,DOTS[i].name,l.left+shift,y+.33size,size;tone=mix(FOG,tone,a),opacity=.55+.45a)
    end
    Cairo.save(pen)
    Cairo.rectangle(pen,l.axis,l.now_label[1]+4,l.right-l.axis,bottom+8-l.now_label[1])
    Cairo.clip(pen)
    for h in s.chords[2:end]
        x = time_x(h.opens)
        l.axis<x<l.right && segment(pen,x,l.lanes-.37l.row,x,bottom;tone=MAUVE,opacity=.20,width=1.2)
    end
    for e in s.events
        x = time_x(e.time)
        x>l.right && break
        x+l.px*e.duration<l.axis && continue
        i = e.oscillator
        d = DOTS[i]
        y = l.lanes+l.row*(i-1)+4-clamp((e.midi-d.center)/(d.span+1),-1,1)*travel
        on = smoothstep((t-e.time)/.08)*(1-smoothstep((t-e.time-e.duration)/.3))
        tone = dot_color(i)
        edge = smoothstep((x-l.axis)/16)*smoothstep((l.right-x-1.4note_size)/16)
        block(pen,x,y-thick/2,l.px*e.duration-2,thick;tone,opacity=(e.time>t ? .34 : .20)*(1-on)+.95on)
        label(pen,pitch_label(e.midi),x+3,y-thick-1,note_size;face=MONO,tone,opacity=edge*((e.time>t ? .55 : .32)*(1-on)+on))
        0<=t-e.time<.32 && disc(pen,l.now,y,5.5;tone,opacity=1-(t-e.time)/.32)
    end
    Cairo.restore(pen)
    segment(pen,l.now,l.now_label[1]+9,l.now,bottom;tone=GOLD,width=1.4,opacity=.75)
end

function draw_frame!(s, t)
    pen = s.ctx

    # At the temple of Dendera,
    # the statue of Hathor was carried
    # to the temple roof on New Year's Day
    # to receive the rays of the sun.

    # Hathor was the goddess of music,
    # dance and joy.

    # Thousands of years later,
    # a pianist is still searching for time
    # through music and mathematics.

    # Somehow, she ended up in Cairo.

    Cairo.save(pen)
    Cairo.set_source_surface(pen,s.background,0,0)
    Cairo.paint(pen)
    live = simulation_state(s.sim,t)
    charts!(pen,s,live,t)
    gap_history!(pen,s,t)
    prelude!(pen,s,t)
    orbits!(pen,s,live,t)
    numbers!(pen,s,t)
    roll!(pen,s,t)
    harmony_label!(pen,s,t)
    dark = 1-smoothstep((duration(s.c)-t)/s.c.fade_out)
    dark>0 && block(pen,0,0,s.l.w,s.l.h;tone=INK,opacity=dark)
    Cairo.restore(pen)
    Cairo.flush(s.surface)
    s.surface
end

function render_video(path, wav, c, l, sim, chords, events, decisions)
    state = visual_state(c,l,sim,chords,events,decisions)
    partial = replace(path,".mp4"=>".part.mp4")
    input = `-f rawvideo -pixel_format bgra -video_size $(l.w)x$(l.h) -framerate $(c.fps) -i pipe:0 -i $wav`
    codec = `-map 0:v:0 -map 1:a:0 -vf scale=out_color_matrix=bt709:out_range=tv,setsar=1 -c:v libx264 -preset medium -profile:v high -b:v 8M -maxrate 12M -bufsize 16M -g $(2c.fps) -pix_fmt yuv420p -colorspace bt709 -color_primaries bt709 -color_trc bt709 -c:a aac -b:a 256k`
    command = `$(FFMPEG.ffmpeg()) -v error -y $input $codec -movflags +faststart -metadata title=SYNCHRONIA -metadata artist=VIVIMUSE -t $(duration(c)) $partial`
    frames = round(Int,duration(c)*c.fps)
    try
        open(command,"w") do pipe
            for frame in 0:frames-1
                surface = draw_frame!(state,frame/c.fps)
                GC.@preserve surface unsafe_write(pipe,Ptr{UInt8}(Cairo.image_surface_get_data(surface)),UInt(l.w*l.h*4))
                if frame % (10c.fps)==0
                    println("Frame ",frame+1," / ",frames)
                    flush(stdout)
                end
            end
        end
    finally
        Cairo.destroy(state.ctx)
        Cairo.destroy(state.surface)
        Cairo.destroy(state.background)
    end
    mv(partial,path;force=true)
end

function harmony_letters(name)
    '–' in name && return [findfirst(==(filter(isletter,x)),PITCH_NAMES)-1 for x in split(name,"–")]
    root = findfirst(==(name[1:1]),PITCH_NAMES)-1
    ending = replace(name[2:end],r"/[A-G]$"=>"")
    k = findfirst(f->f[1]==ending,CHORD_FORMS)
    k===nothing ? [root] : mod.(root .+ CHORD_FORMS[k][2],12)
end

function check_math(c,sim,chords,events,decisions)
    for j in 1:97:length(sim.t)
        phase = sim.theta[j,:]
        direct = [sim.omega[i] + sim.K[j]/N*sum(sin(phase[k]-phase[i]) for k in 1:N) for i in 1:N]
        @assert maximum(abs,direct .- kuramoto_rhs(phase,sim.omega,sim.K[j])) < 1e-10
    end
    @assert all(diff(sim.theta;dims=1) .> 0)
    margin = Inf
    for a in decisions
        d = DOTS[a.dot]
        i = a.dot
        @assert abs(angle(cis(a.theta[i]))) < 1e-8
        p = sum(sin(a.theta[j]-a.theta[i]) for j in 1:N)/N
        m = d.center + d.span*sin(a.theta[i]/d.gear + pi*p)
        distance = sort([abs(n-m) for n in NOTE_RANGE if n%12 in PENTATONIC])
        @assert a.midi%12 in PENTATONIC && abs(a.midi-m)==distance[1]
        margin = min(margin,(distance[2]-distance[1])/2)
    end
    @assert Set(e.midi%12 for e in events)==Set(PENTATONIC) && length(events)==length(decisions)
    @assert all(0<e.duration<=duration(c)-e.time+1e-9 for e in events)
    @assert issorted(getfield.(events,:time)) && length(unique(e.oscillator for e in events))==N
    finale = [a for a in decisions if a.chord==length(chords)]
    @assert length(finale)==N && last(finale).time-first(finale).time<.1
    @assert all(any(e.oscillator==i && e.time+e.duration>duration(c)-.01 for e in events) for i in 1:N)
    @assert all(e.time==a.time && e.oscillator==a.dot for (e,a) in zip(events,decisions))
    track = harmony_track(c,events,decisions)
    @assert all(track[k].fade<track[k].enter<track[k].full<=track[k+1].fade for k in 1:length(track)-1)
    missed = zeros(12)
    for frame in 0:round(Int,duration(c)*c.fps)-1
        t = frame/c.fps
        shown = harmony_at(track,t)
        shown===nothing && continue
        now = Set(mod.(sounding(events,t),12))
        letters = harmony_letters(shown.new)
        chord = maximum((a.chord for a in decisions if a.dot==BASS && a.time<=t);init=1)
        long = Set(mod(e.midi,12) for (e,a) in zip(events,decisions) if lasts(e,c) && a.chord==chord || e.time<=t<e.time+e.duration+.75)
        @assert shown.arriving==0 || issubset(letters,union(now,long))
        for n in 0:11
            missed[n+1] = n in now && !(n in letters) ? missed[n+1]+1/c.fps : 0.
        end
        @assert maximum(missed)<1.
    end
    @assert all(a.midi!=b.midi || !(.05<b.time-a.time<1.0) for a in decisions for b in decisions if a.dot!=b.dot && a.dot in (1,4,5) && b.dot in (1,4,5))
    fine = simulate(merge(c,(dt=c.dt/2,)))
    again = first(sequence(c,fine,harmony(c,fine)))
    @assert [(e.oscillator,e.midi) for e in again]==[(e.oscillator,e.midi) for e in events]
    free = simulate(merge(c,(coupling_max=0.,)))
    late = [a for a in decisions if a.time>coupling_opens(c)]
    moved = count(late) do a
        t = time_of_phase(free,a.dot,2pi*round(a.theta[a.dot]/2pi))
        t===nothing && return false
        m = note_formula(simulation_state(free,t).theta,a.dot).target
        nearest(m)!=a.midi
    end
    println("Harmony ",join([h.name for h in track]," | "))
    println(length(events) ," notes, every one the scale note nearest to m = c + s sin(θ/q + πp); closest to a tie by ",round(margin,digits=3)," semitones")
    println("Without coupling ",moved," of ",length(late)," pitches after ",round(Int,coupling_opens(c))," s would be different")
end

function write_notes(path,decisions)
    open(path,"w") do io
        println(io,"time_s,dot,voice,turn,theta_over_q,group_pull_p,formula_m,note,midi")
        for a in decisions
            d = DOTS[a.dot]
            @printf(io,"%.4f,%d,%s,%d,%.4f,%.5f,%.4f,%s,%s\n",a.time,a.dot,d.name,round(Int,a.theta[a.dot]/2pi),
                    a.theta[a.dot]/d.gear,a.p,a.target,pitch_label(a.midi),string(a.midi))
        end
    end
end

function main(args=ARGS)
    c = SCORE
    sim = simulate(c)
    chords = harmony(c,sim)
    events, decisions = sequence(c,sim,chords)
    check_math(c,sim,chords,events,decisions)
    "--check" in args && return
    out = mkpath(joinpath(@__DIR__,"SYNCHRONIA_output"))
    write_midi(joinpath(out,"SYNCHRONIA.mid"),events,c)
    write_notes(joinpath(out,"SYNCHRONIA_notes.csv"),decisions)
    "--midi" in args && return
    wav = joinpath(out,"SYNCHRONIA.wav")
    write_audio(wav,render_audio(c,events,chords),c)
    "--audio" in args && return println("Finished ",out)
    render_video(joinpath(out,"SYNCHRONIA.mp4"),wav,c,LAYOUT,sim,chords,events,decisions)
    println("Finished ",out)
end

main()

# [ CODA // ABSOLUTE_INIT ]

# There is no absolute silence.
# No absolute certainty.
# No absolute precision.
# No absolute prediction.
# No absolute knowledge.

# And absolute synchronisation?

# Seven oscillators.
# Seven natural frequencies.
# One emerging rhythm.

# If all their phases were identical,
# their mutual influence would vanish.

# An interesting paradox.

# Perhaps the very difference that remains
# is what keeps them together.

# I began this journey searching for the Absolute.

# I am still searching.

# The year ends.
# The experiment continues.

# 0 ≡ 2π (mod 2π)

# Happy New Year.

# 31.12.2026
# London
# VIVIMUSE

# // searching_the_A ;> 18.09