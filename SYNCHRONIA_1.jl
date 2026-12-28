import Pkg
using Printf, Random
Pkg.activate("synchronia"; shared=true, io=devnull)
let missing_packages=filter(p->!haskey(Pkg.project().dependencies,p), ["Cairo","FFMPEG"])
    isempty(missing_packages) || Pkg.add(missing_packages)
end
using Cairo, FFMPEG

Base.@kwdef struct Config
    bpm::Float64 = 60.0
    bars::Int = 23
    beats_per_bar::Int = 4
    tail_seconds::Float64 = 0.0
    cello_threshold::Float64 = 0.40
    cello_level::Float64 = 0.175
    full_entry::Float64 = 48.0
    thinning::Float64 = 72.0
    sample_rate::Int = 48000
    dt::Float64 = 1 / 240
    seed::Int = 18473
    width::Int = 1920
    height::Int = 1080
    fps::Int = 60
    n_oscillators::Int = 8
    coupling_min::Float64 = 0.0
    coupling_max::Float64 = 0.65
    coupling_start::Float64 = 12.0
    coupling_end::Float64 = 76.0
    frequency_spread::Float64 = 0.009
    master_peak::Float64 = 0.84
    reverb_wet::Float64 = 0.29
    fade_in::Float64 = 0.40
    fade_out::Float64 = 8.0
end

duration(c::Config) = c.bars * c.beats_per_bar * 60 / c.bpm + c.tail_seconds
beat_duration(c::Config) = 60 / c.bpm
bar_duration(c::Config) = c.beats_per_bar * beat_duration(c)
harmony_length(c::Config) = 2bar_duration(c)
harmony_count(c::Config) = cld(c.bars,2)
smoothstep(x) = (u = clamp(x, 0.0, 1.0); u * u * (3 - 2u))

function validate_config(c::Config)
    c.bpm > 0 && c.bars > 0 && c.sample_rate > 0 && c.dt > 0 || error("Positive tempo, duration, sampling rate and integration step required")
    c.beats_per_bar == 4 || error("The original score uses 4/4")
    c.n_oscillators == 8 || error("The eight instrumental roles require exactly eight oscillators")
    c.coupling_end > c.coupling_start || error("Coupling ramp must have positive duration")
    0 <= c.cello_threshold <= 1 && 0 < c.cello_level <= 1 || error("Invalid cello settings")
    0 < c.master_peak < 1 || error("master_peak must leave headroom")
    c.width > 0 && c.height > 0 && c.fps > 0 || error("Positive render dimensions and frame rate required")
    c
end

struct Simulation
    t::Vector{Float64}
    theta::Matrix{Float64}
    K::Vector{Float64}
    R::Vector{Float64}
    omega::Vector{Float64}
end

coupling(t, c::Config) = c.coupling_min + (c.coupling_max - c.coupling_min) * smoothstep((t - c.coupling_start) / (c.coupling_end - c.coupling_start))
order_parameter(theta) = abs(sum(cis, theta) / length(theta))

function kuramoto_rhs(theta, omega, K)
    z = sum(cis, theta) / length(theta)
    [omega[i] + K * imag(z * cis(-theta[i])) for i in eachindex(theta)]
end

function rk4_step(theta, omega, t, h, c::Config)
    k1 = kuramoto_rhs(theta, omega, coupling(t, c))
    k2 = kuramoto_rhs(theta .+ (h / 2) .* k1, omega, coupling(t + h / 2, c))
    k3 = kuramoto_rhs(theta .+ (h / 2) .* k2, omega, coupling(t + h / 2, c))
    k4 = kuramoto_rhs(theta .+ h .* k3, omega, coupling(t + h, c))
    theta .+ (h / 6) .* (k1 .+ 2 .* k2 .+ 2 .* k3 .+ k4)
end

function simulate(c::Config)
    validate_config(c)
    n = c.n_oscillators
    t = collect(0.0:c.dt:duration(c))
    t[end] < duration(c) - eps(duration(c)) && push!(t, duration(c))
    theta = Matrix{Float64}(undef, length(t), n)
    theta[1, :] = [3.973598, 3.203413, 2.431835, 1.530663, 0.688921, 0.051748, 5.500475, 4.718171]
    omega = (2pi * c.bpm / 60) .* (1 .+ c.frequency_spread .* [0.714286, -0.428571, 0.142857, 1.0, -0.142857, -0.714286, 0.428571, -1.0])
    K = coupling.(t, Ref(c))
    R = zeros(length(t))
    R[1] = order_parameter(view(theta, 1, :))
    for j in 2:length(t)
        theta[j, :] = rk4_step(view(theta, j - 1, :), omega, t[j - 1], t[j] - t[j - 1], c)
        R[j] = order_parameter(view(theta, j, :))
    end
    Simulation(t, theta, K, R, omega)
end

function simulation_state(sim::Simulation, t::Real)
    j = clamp(searchsortedlast(sim.t, t), 1, length(sim.t) - 1)
    f = clamp((t - sim.t[j]) / (sim.t[j + 1] - sim.t[j]), 0.0, 1.0)
    theta = (1-f) .* sim.theta[j, :] .+ f .* sim.theta[j+1, :]
    (theta=theta, K=(1-f)*sim.K[j]+f*sim.K[j+1], R=order_parameter(theta))
end

function phase_crossings(sim::Simulation, oscillator::Int; subdivisions::Int=1)
    subdivisions > 0 || error("Positive subdivisions required")
    step = 2pi / subdivisions
    result = NamedTuple{(:time, :cycle), Tuple{Float64, Int}}[]
    for j in 2:length(sim.t)
        a, b = sim.theta[j-1, oscillator], sim.theta[j, oscillator]
        b > a || continue
        for cycle in (floor(Int, a / step) + 1):floor(Int, b / step)
            f = (cycle * step - a) / (b - a)
            push!(result, (time=sim.t[j-1] + f*(sim.t[j]-sim.t[j-1]), cycle=cycle))
        end
    end
    result
end

const CHORD_NAMES = ("Dm7", "Fadd9", "Csus2", "G7sus4")
const PENTATONIC = (0, 2, 5, 7, 9)
const CELLO_LINE = (
    (window=4,  midi=57, weight=0.82, breath=0.20),
    (window=5,  midi=53, weight=0.91, breath=0.75),
    (window=6,  midi=55, weight=1.00, breath=0.97),
    (window=7,  midi=50, weight=1.07, breath=0.56),
    (window=8,  midi=57, weight=0.94, breath=1.28),
    (window=9,  midi=53, weight=0.85, breath=0.72),
    (window=10, midi=50, weight=0.72, breath=3.1)
)
const BASS_ROOTS = (38, 41, 36, 43)
const PAD_VOICINGS = ([50, 57, 65, 72], [53, 57, 60, 67], [48, 55, 62, 67], [55, 60, 65, 74])
const ARP_VOICINGS = ([57,62,65,69,72], [57,60,65,67,72], [55,60,62,67,72], [55,60,62,65,74])
const PIANO_PHRASES = (
    (62,65), (67,65), (62,67,72), (67,65,62,60),
    (62,69,72,69), (65,67,69,65), (67,72,74,72), (67,65,62,60),
    (65,69,74,69), (67,65), (69,62)
)

chord_number(time, config::Config) = min(cld(config.bars,2)-1, floor(Int, max(time,0) / (2bar_duration(config))))
chord_index(time, config::Config) = chord_number(time,config)==cld(config.bars,2)-1 ? 1 : mod(chord_number(time,config),4)+1
chord_at(time, config::Config) = CHORD_NAMES[chord_index(time,config)]
chord_voicing(time, config::Config) = PAD_VOICINGS[chord_index(time,config)]

function pitch_label(midi)
    names = ("C","C♯","D","D♯","E","F","F♯","G","G♯","A","A♯","B")
    string(names[mod(midi,12)+1], div(midi,12)-1)
end

struct NoteEvent
    time::Float64
    duration::Float64
    midi::Int
    velocity::Float64
    pan::Float64
    instrument::Symbol
    oscillator::Int
end

function sequence(c::Config, sim::Simulation)
    events = NoteEvent[]
    beat = beat_duration(c)
    total = duration(c)
    final_attack = c.bars * bar_duration(c) - 1.5beat
    function add(t, gate, pitch, velocity, pan, instrument, osc)
        t < final_attack || return
        shape = 1 - 0.42smoothstep((t-c.thinning) / max(final_attack-c.thinning,1))
        human = 1 + 0.12(mod(0.6180339887*(length(events)+1), 1) - 0.5)
        v = clamp(velocity * shape * human, 0.05, 0.88)
        push!(events, NoteEvent(t, min(gate, total - t - 0.02), pitch, v, pan, instrument, osc))
    end
    function entrance(oscillator, after; halves=false)
        crossings = phase_crossings(sim,oscillator;subdivisions=halves ? 2 : 1)
        first(crossing.time for crossing in crossings if crossing.time >= after*beat && (!halves || isodd(crossing.cycle)))
    end
    add(entrance(1,0.15),1.5beat,62,0.44,-0.08,:piano,1)
    add(entrance(1,1.15),1.5beat,65,0.38,-0.08,:piano,1)
    add(entrance(2,2),5.3beat,57,0.34,-0.39,:pad,2)
    add(entrance(3,2),5.0beat,65,0.26,0.39,:pad,3)
    add(entrance(6,4),3.0beat,38,0.19,0.0,:bass,6)
    add(entrance(7,6;halves=true),.70beat,57,0.23,0.39,:arp,7)
    add(entrance(5,6.6),.70beat,62,0.21,-0.39,:arp,5)
    add(entrance(7,7;halves=true),.72beat,65,0.19,0.39,:arp,7)
    add(entrance(4,8),1.75beat,72,0.205,-0.32,:bell,4)
    add(entrance(8,10),5.1beat,57,0.153,0.18,:cello,8)
    phrase_positions = zeros(Int,cld(c.bars,2))
    for x in phase_crossings(sim, 1)
        t, cycle = x.time, x.cycle
        r = simulation_state(sim, t).R
        beat_slot = mod(cycle, 8)
        t >= c.coupling_start || continue
        keep = beat_slot in (0,3,5) || (r > 0.50 && beat_slot == 2)
        t > c.thinning && !(beat_slot in (2,5)) && continue
        keep || continue
        window = chord_number(t,c)+1
        phrase = window > length(PIANO_PHRASES) ? (62,) : PIANO_PHRASES[window]
        position = phrase_positions[window] += 1
        position > length(phrase) && continue
        pitch = phrase[position]
        phrasing = 0.89 + 0.11sinpi((position-0.5)/length(phrase))
        gate = window == length(phrase_positions) ? 2.2 : beat * (position == length(phrase) ? 1.65 : 1.25)
        add(t,gate,pitch,(0.49+0.055r)*phrasing*(pitch >=74 ? 0.86 : 1.0),-0.08,:piano,1)
    end
    for oscillator in (2,3)
        previous_chord = -1
        for crossing in phase_crossings(sim,oscillator)
            time = crossing.time
            time >= c.coupling_start || continue
            window = chord_number(time,c)
            window==previous_chord && continue
            previous_chord = window
            coherence = simulation_state(sim,time).R
            voicing = chord_voicing(time,c)
            voices = oscillator==2 ? [2] : [4]
            if time < c.thinning && coherence > (oscillator==2 ? .23 : .75)
                push!(voices,oscillator==2 ? 1 : 3)
            elseif window==cld(c.bars,2)-1 && oscillator==3
                push!(voices,3)
            end
            gate = (window+1)*2bar_duration(c)-time-0.4
            for voice in voices
                add(time,gate,voicing[voice],.235+.065coherence,(-.18,-.49,.21,.47)[voice],:pad,oscillator)
            end
        end
    end

    count = 0
    for x in phase_crossings(sim, 4)
        t, cycle = x.time, x.cycle
        c.coupling_start+2 <= t < c.thinning+1 || continue
        mod(cycle,8)==6 || continue
        count += 1
        ci = chord_index(t, c)
        pitch = ((74,77),(72,77),(74,79),(72,74))[ci][isodd(count) ? 1 : 2]
        add(t,1.3beat,pitch,0.155+0.04simulation_state(sim,t).R,isodd(count) ? -0.54 : 0.54,:bell,4)
    end

    arp_pattern = [1, 3, 4, 2, 5, 3, 2, 4]
    for osc in (5, 7)
        count = 0
        previous_pitch = -1
        for x in phase_crossings(sim, osc; subdivisions=2)
            t, cycle = x.time, x.cycle
            c.coupling_start+beat <= t < c.thinning+4beat || continue
            mod(cycle, 2) == (osc == 5 ? 0 : 1) || continue
            st = simulation_state(sim, t)
            slot = mod(fld(cycle,2),8)
            allowed = t < c.full_entry ? (1,3,5) : (0,1,3,4,6)
            slot in allowed || continue
            count += 1
            separation = abs(angle(cis(st.theta[5] - st.theta[7])))
            rotation = round(Int, 2separation/pi)
            ordinal = arp_pattern[mod1(count + rotation + (osc == 7 ? 2 : 0), length(arp_pattern))]
            pool = ARP_VOICINGS[chord_index(t, c)]
            pitch = pool[ordinal]
            pitch == previous_pitch && (pitch = pool[mod1(ordinal + 1, length(pool))])
            previous_pitch = pitch
            any(note->note.instrument==:arp && abs(note.time-t)<.23,events) && continue
            add(t,0.58beat,pitch,(0.18+0.045st.R)*(isodd(count) ? 1.0 : 0.79),osc == 5 ? -0.46 : 0.46,:arp,osc)
        end
    end

    previous_chord = -1
    for x in phase_crossings(sim, 6)
        t, cycle = x.time, x.cycle
        c.coupling_start <= t < final_attack || continue
        cn = chord_number(t, c)
        new_chord = cn != previous_chord
        fifth = c.full_entry <= t < c.thinning && mod(cycle, 8) == 4
        new_chord || fifth || continue
        previous_chord = cn
        pitch = BASS_ROOTS[chord_index(t, c)] + (new_chord ? 0 : 7)
        add(t,new_chord ? 3.1beat : 1.5beat,pitch,new_chord ? 0.256 : 0.18,0.0,:bass,6)
    end
    principal = [event for event in events if event.oscillator == 1]
    filter!(events) do event
        event.oscillator in (4,5,7) || return true
        !any(lead -> abs(lead.time-event.time)<0.24 && abs(lead.midi-event.midi) <= 2,principal)
    end
    bow_crossings = phase_crossings(sim,8)
    for phrase in CELLO_LINE
        onset = findfirst(bow_crossings) do crossing
            chord_number(crossing.time,c)==phrase.window &&
                simulation_state(sim,crossing.time).R >= c.cello_threshold
        end
        isnothing(onset) && continue
        start = bow_crossings[onset].time
        window_end = (phrase.window+1)*2bar_duration(c)
        length_s = window_end - start - phrase.breath
        length_s > beat || continue
        coherence = simulation_state(sim,start).R
        velocity = c.cello_level * phrase.weight * (0.85 + 0.15coherence)
        add(start,length_s,phrase.midi,velocity,0.18,:cello,8)
    end
    harmonize(c, events)
end

clashes(a::NoteEvent, b::NoteEvent) = abs(a.midi-b.midi) in (1,2,13) &&
    a.time < b.time+b.duration+0.3 && b.time < a.time+a.duration+0.3

function harmonize(c, events)
    rank = Dict(:pad=>1, :bass=>2, :piano=>3, :cello=>4, :arp=>5, :bell=>6)
    accepted = NoteEvent[]
    for e in sort(events; by=x->(rank[x.instrument], x.time))
        note(m) = NoteEvent(e.time,e.duration,m,e.velocity,e.pan,e.instrument,e.oscillator)
        free(m) = !any(f->clashes(note(m),f), accepted)
        pool = [m+shift for m in ARP_VOICINGS[chord_index(e.time,c)] for shift in (-24,-12,0,12)]
        options = filter(m->abs(m-e.midi)<=7 && free(m), pool)
        if free(e.midi)
            push!(accepted, e)
        elseif !isempty(options)
            push!(accepted, note(options[argmin(abs.(options .- e.midi))]))
        end
    end
    sort!(accepted; by=x->(x.time,x.oscillator,x.midi))
end

function cello_vibrato(elapsed,frequency)
    phase = 4.91elapsed+0.055sinpi(1.15elapsed)+0.013frequency
    depth = (4.0+1.75sinpi(.81elapsed))*sinpi(.5min(elapsed/.95,1))^2
    exp2((depth*sinpi(2phase)+1.35sinpi(.73elapsed)-4exp(-elapsed/.14))/1200)
end

function cello_bow!(output,frequency,sample_rate)
    weights = [1.0, .89, .52, .46, .41, .28, .18, .105, .086, .082, .057, .04, .05, .024, .023]
    for partial in eachindex(weights)
        hz = partial*frequency
        weights[partial] *= 1+.58exp(-((hz-280)/63)^2)+.39exp(-((hz-510)/81)^2)
    end
    rng = MersenneTwister(9600+round(Int,frequency))
    phase = 0.0
    friction = 0.0
    for index in eachindex(output)
        elapsed = (index-1)/sample_rate
        phase += frequency*cello_vibrato(elapsed,frequency)/sample_rate
        friction += .44*(randn(rng)-friction)
        sample = .022friction
        for partial in eachindex(weights)
            sample += weights[partial]*sinpi(2partial*phase+.061partial^2+.017friction)
        end
        output[index] = sample
    end
end

function cello_note(midi::Int,gate::Real,sample_rate::Int)
    gate>0 && sample_rate>0 || error("Positive cello gate and sample rate required")
    release = 1.3
    output = zeros(Float32,ceil(Int,(gate+release)*sample_rate))
    frequency = 440exp2((midi-69)/12)
    cello_bow!(output,frequency,sample_rate)
    warmth = 1-exp(-2pi*2100/sample_rate)
    air = 1-exp(-2pi*5200/sample_rate)
    low = body = 0.0
    attack = min(.54,gate*.35)
    @inbounds for index in eachindex(output)
        elapsed = (index-1)/sample_rate
        low += warmth*(output[index]-low)
        body += air*(low-body)
        pressure = .87+.13sinpi(min(1.,elapsed/gate))+.024sinpi(.96elapsed+.11midi)
        opening = sinpi(.5min(1.,elapsed/attack))^2
        ending = sinpi(.5min(1.,(length(output)-index)/(sample_rate*release)))^2
        output[index] = body*pressure*opening*ending
    end
    steady = view(output,max(1,round(Int,attack*sample_rate)):max(1,round(Int,gate*sample_rate)))
    level = sqrt(sum(abs2,steady)/length(steady))
    level>0 || error("Silent cello zone for MIDI $midi")
    output .*= min(.085/level,.29/maximum(abs,output))
end

midi_frequency(note::Integer) = 440.0 * exp2((note - 69) / 12)

function adsr(t::Real, gate::Real, attack::Real, decay::Real, sustain::Real, release::Real)
    t < 0 && return 0.0
    level(u) = u < attack ? sinpi(0.5u / max(attack, eps()))^2 :
               u < attack + decay ? sustain + (1-sustain)*(exp(-4(u-attack)/max(decay,eps()))-exp(-4))/(1-exp(-4)) : sustain
    t <= gate && return level(t)
    t >= gate + release && return 0.0
    level(gate) * cospi(0.5(t-gate)/max(release,eps()))^2
end

function voice_spec(instrument::Symbol)
    if instrument == :piano
        return (ratios=Float64.(1:10), amps=[1.0,.36,.135,.060,.027,.013,.006,.003,.0015,.0007],
                attack=.039, decay=.72, sustain=.71, release=3.05, lifetime=3.3,
                inharmonicity=.00008, cents=.78, gain=.335, cutoff=2150.0)
    elseif instrument == :pad
        return (ratios=Float64.(1:7), amps=[1.0,.29,.19,.085,.051,.027,.011],
                attack=1.15, decay=1.3, sustain=.76, release=2.25, lifetime=25.0,
                inharmonicity=0.0, cents=2.3, gain=.098, cutoff=1720.0)
    elseif instrument == :bell
        return (ratios=[1.,2.0,3.0,4.01,5.02,6.0], amps=[1.,.34,.19,.052,.018,.005],
                attack=.042, decay=.9, sustain=.68, release=2.25, lifetime=2.4,
                inharmonicity=0.0, cents=.24, gain=.16, cutoff=6000.0)
    elseif instrument == :arp
        return (ratios=Float64.(1:8), amps=[1.,.37,.19,.082,.044,.025,.010,.003],
                attack=.024, decay=.38, sustain=.51, release=1.22, lifetime=1.35,
                inharmonicity=.00006, cents=.6, gain=.21, cutoff=2350.0)
    elseif instrument == :bass
        return (ratios=[1.,2.,3.,4.,5.], amps=[1.,.22,.12,.033,.012],
                attack=.037, decay=.65, sustain=.68, release=1.3, lifetime=4.5,
                inharmonicity=0.0, cents=0.0, gain=.45, cutoff=620.0)
    end
    error("Unknown instrument: $instrument")
end

function synth_note(instrument::Symbol, midi::Int, gate::Real, fs::Int)
    instrument == :cello && return cello_note(midi,gate,fs)
    spec = voice_spec(instrument)
    n = ceil(Int, (gate + spec.release) * fs)
    tone = zeros(Float64,n)
    f0 = midi_frequency(midi)
    strings = spec.cents == 0 ? ((0.0,1.0),) : ((-spec.cents,.43),(0.0,.26),(spec.cents,.31))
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

function render_audio(c, events; duration_seconds=duration(c), reverb_wet=c.reverb_wet,
                      reverb_decay=2.5, target_peak_db=20log10(c.master_peak),
                      fade_in_seconds=c.fade_in, fade_out_seconds=c.fade_out)
    fs=c.sample_rate
    audio=zeros(Float32,round(Int,duration_seconds*fs),2)
    cache=Dict{Tuple{Symbol,Int,Float64},Vector{Float32}}()
    for e in events
        e.time >= duration_seconds && continue
        e.time < 0 && error("Negative note time")

        key=(e.instrument,e.midi,Float64(e.duration))
        note=get!(cache,key) do
            synth_note(e.instrument,e.midi,e.duration,fs)
        end
        start=round(Int,e.time*fs)+1
        count=min(length(note),size(audio,1)-start+1)
        count<=0 && continue
        pan=clamp(e.pan,-1.0,1.0)
        gl=cospi((pan+1)/4)*e.velocity
        gr=sinpi((pan+1)/4)*e.velocity
        @inbounds for k in 1:count
            audio[start+k-1,1]+=gl*note[k]
            audio[start+k-1,2]+=gr*note[k]
        end

        length(cache)>160 && empty!(cache)
    end
    room_reverb!(audio,fs;wet=reverb_wet,decay_seconds=reverb_decay)
    master_audio!(audio,fs;target_peak_db,fade_in_seconds,fade_out_seconds)
end

function write_audio(path, audio, c)
    frames = Float32.(permutedims(audio))
    open(`$(FFMPEG.ffmpeg()) -v error -y -f f32le -ar $(c.sample_rate) -ac 2 -i pipe:0 -c:a pcm_s24le $path`, "w") do pipe
        write(pipe, frames)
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
    instruments=[:piano,:pad,:bass,:arp,:bell,:cello]
    programs=[0,89,33,10,14,42]
    track_names=["Piano","Pad","Bass","Arpeggio","Bells","Cello"]
    tracks=Vector{Vector{UInt8}}()
    conductor=IOBuffer();tempo=round(Int,60_000_000/c.bpm)
    write(conductor,UInt8[0,0xff,0x51,3,(tempo>>16)&255,(tempo>>8)&255,tempo&255])
    write(conductor,UInt8[0,0xff,0x58,4,4,2,24,8])
    name=collect(codeunits("VIVIMUSE // SYNCHRONIA"))
    write(conductor,UInt8[0,0xff,0x03]);write(conductor,midi_vlq(length(name)));write(conductor,name)
    end_tick=round(Int,duration(c)*c.bpm/60*ticks_per_quarter)
    write(conductor,midi_vlq(end_tick));write(conductor,UInt8[0xff,0x2f,0])
    push!(tracks,take!(conductor))
    for (j,inst) in enumerate(instruments)
        own=filter(e->e.instrument==inst,events)
        isempty(own) && continue
        channel=j-1
        msgs=Tuple{Int,Int,Vector{UInt8}}[]
        push!(msgs,(0,-3,UInt8[0xc0+channel,programs[j]]))
        title=collect(codeunits(track_names[j]))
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

const INK = (0.043,0.044,0.066)
const MILK = (0.992,0.989,1.0)
const FOG = (0.69,0.675,0.757)
const MAUVE = (0.762,0.687,1.0)
const GOLD = (1.0,0.817,0.326)
const MONO = "monospace"
const TYPE = "sans-serif"
const MATH_FACE = "serif"
const VOICE_IDS = (:piano,:pad,:bass,:arp,:bell,:cello)
const VOICE_TEXT = ("Piano","Pad","Bass","Arpeggio","Bells","Cello")
const ROW_CENTERS = (69,62,40,62,74,54)
row_center(row) = 641+39(row-1)
dot_color(index) = index==1 ? GOLD : index in (6,8) ? MILK : MAUVE
const ORIGIN = (389.,477.)
const ORBITS = range(124.,300.;length=8)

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

function segment(pen, left, top, right, bottom; tone=FOG, opacity=.4, width=1.)
    tint(pen,tone,opacity)
    Cairo.set_line_width(pen,width)
    Cairo.move_to(pen,left,top)
    Cairo.line_to(pen,right,bottom)
    Cairo.stroke(pen)
end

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

function glow(pen,left,top,radius,tone,opacity)
    for step in 1:9
        disc(pen,left,top,radius*step/9;tone,opacity=.065opacity*(1-step/11))
    end
end

function term(pen, symbol, subscript, left, baseline; size=46, tone=MILK)
    label(pen,symbol,left,baseline,size;face=MATH_FACE,italic=true,tone)
    advance = Cairo.text_extents(pen,symbol)[5]
    label(pen,subscript,left+advance+1,baseline+9,0.55size;face=MATH_FACE,italic=true,tone)
end

function equation(pen)
    term(pen,"dθ","i",885,225;size=43,tone=GOLD)
    segment(pen,874,241,961,241;tone=GOLD,opacity=.92,width=2)
    label(pen,"dt",916,282,41;face=MATH_FACE,italic=true,tone=GOLD,align=:center)
    label(pen,"=",1006,256,42;face=MATH_FACE,align=:center)
    term(pen,"ω","i",1061,256;size=54)
    label(pen,"+",1185,256,43;face=MATH_FACE,align=:center)
    label(pen,"K(t)",1286,225,40;face=MATH_FACE,tone=MAUVE,italic=true,align=:center)
    segment(pen,1236,241,1336,241;tone=MAUVE,opacity=.92,width=2)
    label(pen,string(length(ORBITS)),1286,281,40;face=MATH_FACE,tone=MAUVE,align=:center)
    label(pen,"∑",1416,260,62;face=TYPE,align=:center)
    label(pen,string(length(ORBITS)),1416,204,22;face=MATH_FACE,align=:center)
    label(pen,"j = 1",1416,296,21;face=MATH_FACE,italic=true,align=:center)
    label(pen,"sin",1488,256,45;face=MATH_FACE)
    label(pen,"(",1572,256,46;face=MATH_FACE)
    term(pen,"θ","j",1597,256)
    label(pen,"−",1661,255,43;face=MATH_FACE)
    term(pen,"θ","i",1714,256)
    label(pen,")",1763,256,46;face=MATH_FACE)
end

function field_grid(pen)
    center_x,center_y = ORIGIN
    for tick in 0:71
        angle = tick*pi/36
        radius = tick%36 == 0 ? 311 : tick%6 == 0 ? 318 : 312
        segment(pen,center_x+308cos(angle),center_y-308sin(angle),center_x+radius*cos(angle),center_y-radius*sin(angle);opacity=tick%6==0 ? .7 : .24,width=1.4)
    end
    segment(pen,center_x+108,center_y,center_x+311,center_y;tone=GOLD,opacity=.50,width=1.5)
    label(pen,"0°",center_x+321,center_y+7,19;face=MONO,tone=GOLD)
    label(pen,"180°",center_x-321,center_y+6,15;face=MONO,tone=FOG,align=:right)
end

function roll_transform!(pen)
    Cairo.translate(pen,793.,698.)
    Cairo.scale(pen,1063/1018,1.08)
    Cairo.translate(pen,-837.,-606.)
end

function backdrop(pen, config, voices)
    tint(pen,INK)
    Cairo.paint(pen)
    label(pen,"V I V I M U S E",64,46,18;tone=MAUVE,face=MONO)
    label(pen,"[ SYNCHRONIA ]",60,102,44;face=MONO)
    label(pen,"D MINOR PENTATONIC",1057,46,17;tone=FOG,face=MONO)
    label(pen,@sprintf("%.2f BPM   /   %d/4",config.bpm,config.beats_per_bar),1057,96,24;face=MONO)
    label(pen,"CHORD",1470,46,17;tone=FOG,face=MONO)
    label(pen,"TIME",1856,46,17;tone=FOG,face=MONO,align=:right)
    segment(pen,64,130,1856,130;opacity=.30)
    segment(pen,748,158,748,969;opacity=.23)
    segment(pen,64,997,1856,997;opacity=.30)
    segment(pen,533,73,965,73;opacity=.18)
    field_grid(pen)
    label(pen,"KURAMOTO",64,177,20;face=MONO,tone=MAUVE)
    label(pen,"N = $(config.n_oscillators)",708,177,18;face=MONO,tone=FOG,align=:right)
    Cairo.save(pen)
    Cairo.translate(pen,389.,848.)
    Cairo.scale(pen,.695,.695)
    Cairo.translate(pen,-1327.,-244.)
    equation(pen)
    Cairo.restore(pen)
    for (center,caption,tone) in ((151,"Dot 1 · rad/s",GOLD),(383,"Natural speed",MILK),(611,"Group influence",MAUVE))
        label(pen,caption,center,920,19;align=:center,tone)
    end
    label(pen,"≈",268,960,27;align=:center,tone=FOG)
    for (x,caption,tone) in ((793,"K   Coupling (1/s)",MAUVE),(1355,"R   Phase coherence",MILK))
        label(pen,caption,x,193,24;tone)
        for y in (231,277,323)
            segment(pen,x,y,x+501,y;opacity=y==277 ? .085 : .2)
        end
    end
    segment(pen,793,357,1856,357;opacity=.28)
    segment(pen,793,660,1856,660;opacity=.28)
    Cairo.save(pen)
    roll_transform!(pen)

    label(pen,"DOTS",837,606,16;face=MONO,tone=FOG)
    label(pen,"INSTRUMENT",930,606,16;face=MONO,tone=FOG)
    label(pen,"NOW",1355,606,16;face=MONO,tone=GOLD,align=:center)
    label(pen,"+ 4 s",1855,606,16;face=MONO,tone=FOG,align=:right)
    for (row,role) in enumerate(VOICE_IDS)
        level = row_center(row)
        tone = row==1 ? GOLD : MILK
        label(pen,voices[row],837,level+6,18;tone=role in (:bass,:cello) ? MILK : row==1 ? GOLD : MAUVE,face=MONO)
        label(pen,VOICE_TEXT[row],930,level+7,21;tone)
        segment(pen,1130,level,1855,level;opacity=.155)
    end
    for beat in -1:4
        segment(pen,1355+beat*125,621,1355+beat*125,855;opacity=.095)
    end
    Cairo.restore(pen)
end

struct ChordGap
    chord::String
    starts::NTuple{3,Float64}
end

gap_start(g::ChordGap) = minimum(g.starts)
gap_end(g::ChordGap) = maximum(g.starts)
gap_ms(g::ChordGap) = 1000*(gap_end(g)-gap_start(g))
gap_label(g::ChordGap) = round(Int,gap_ms(g))

function chord_gaps(c,events)
    result = ChordGap[]
    for window in 0:harmony_count(c)-1
        start = max(c.coupling_start,window*harmony_length(c))
        stop = (window+1)*harmony_length(c)
        start < stop || continue
        onsets = map((6,2,3)) do dot
            findfirst(e->e.oscillator==dot && start<=e.time<stop,events)
        end
        any(isnothing,onsets) && continue
        push!(result,ChordGap(chord_at(start+.01,c),map(i->events[i].time,onsets)))
    end
    result
end

completed_gaps(gaps,time) = count(g->gap_end(g)<=time,gaps)

struct VisualState{S,B,C}
    surface::S
    background::B
    ctx::C
    width::Int
    height::Int
    events::Vector{NoteEvent}
    byosc::Vector{Vector{Int}}
    lead_times::Vector{Float64}
    role_rows::Dict{Symbol,Int}
    entries::Vector{NoteEvent}
    first_times::Vector{Float64}
    gaps::Vector{ChordGap}
end

function visual_state(config, events; width=config.width, height=config.height)
    byosc = [findall(event -> event.oscillator==index, events) for index in 1:config.n_oscillators]
    rows = Dict(role=>row for (row,role) in enumerate(VOICE_IDS))
    voices = [join(sort(unique(event.oscillator for event in events if event.instrument==role)),"·") for role in VOICE_IDS]
    background = Cairo.CairoRGBSurface(width,height)
    pen = Cairo.CairoContext(background)
    Cairo.scale(pen,width/1920,height/1080)
    backdrop(pen,config,voices)
    Cairo.destroy(pen)
    surface = Cairo.CairoRGBSurface(width,height)
    entries = sort([events[first(indices)] for indices in byosc];by=e->e.time)
    starts = [events[first(indices)].time for indices in byosc]
    VisualState(surface,background,Cairo.CairoContext(surface),width,height,events,byosc,
                [events[index].time for index in byosc[1]],rows,entries,starts,chord_gaps(config,events))
end

function live_equation(model,time)
    state = simulation_state(model,time)
    intrinsic = model.omega[1]
    group = state.K * sum(sin(phase-state.theta[1]) for phase in state.theta)/length(state.theta)
    (;state...,intrinsic,group,speed=intrinsic+group)
end

function lead_status(state,time)
    last = searchsortedlast(state.lead_times,time)
    last == 0 && return nothing
    event = state.events[state.byosc[1][last]]
    (;event, age=time-event.time, active=time < event.time+event.duration)
end

visible_dots(state,time) = findall(start->start<=time,state.first_times)

function orbits!(pen, state, live, model, time, lead,config)
    center_x,center_y = ORIGIN
    angles = live.theta
    strength = live.R
    current_index = searchsortedlast(model.t,time)
    positions = [(center_x+ORBITS[index]*cos(angles[index]),center_y-ORBITS[index]*sin(angles[index])) for index in eachindex(angles)]
    visible = visible_dots(state,time)
    for index in visible
        age = time-state.first_times[index]
        base = index==1 ? .61 : index in (6,8) ? .38 : .29
        disc(pen,center_x,center_y,ORBITS[index];tone=dot_color(index),
             opacity=base+.38exp(-age/.51),outline=index==1 ? 1.65 : 1.13)
    end
    if live.K>0
        connected = smoothstep((time-config.coupling_start)/2)
        for i in visible, j in visible
            j>i || continue
            weight = (1+cos(angles[i]-angles[j]))/2
            segment(pen,positions[i]...,positions[j]...;tone=MAUVE,opacity=connected*(.015+.074weight))
        end
    end
    for index in Iterators.reverse(visible)
        horizontal,vertical = positions[index]
        tone = dot_color(index)
        angle = angles[index]
        last = findlast(position->state.events[position].time<=time,state.byosc[index])
        age = isnothing(last) ? Inf : time-state.events[state.byosc[index][last]].time
        pulse = exp(-age/.22)
        Cairo.set_dash(pen,[3.,7.])
        segment(pen,center_x+107cos(angle),center_y-107sin(angle),horizontal,vertical;tone,opacity=.17+.13strength)
        Cairo.set_dash(pen,Float64[])
        for step in 1:min(10,current_index-1)
            model.t[current_index-step] < state.first_times[index] && break
            past = model.theta[current_index-step,index]
            disc(pen,center_x+ORBITS[index]*cos(past),center_y-ORBITS[index]*sin(past),3.2-.17step;tone,opacity=.46*(1-step/11))
        end
        arrival = time-state.first_times[index]
        flare = exp(-arrival/.44)
        glow(pen,horizontal,vertical,24+20pulse+24flare,tone,1.0+strength+pulse+flare)
        if arrival<1.1
            disc(pen,horizontal,vertical,16+32(1-flare);tone,opacity=.85flare,outline=1.8)
        end
        disc(pen,horizontal,vertical,(index==1 ? 11.85 : 10.35)+1.6pulse+2flare;tone,opacity=index==1 ? 1. : .79+.17strength)
        label(pen,index,horizontal,vertical+4.8,14;face=MONO,tone=INK,align=:center,bold=true)
        if age<.6
            disc(pen,horizontal,vertical,13+36age;tone,opacity=.82pulse,outline=1.8)
            strike = center_x+ORBITS[index]*(index==7 ? -1 : 1)
            disc(pen,strike,center_y,3+9pulse;tone,opacity=.86pulse)
        end
    end
    disc(pen,center_x,center_y,105;tone=INK)
    if time < config.coupling_start
        label(pen,"PULSES",center_x,center_y-46,17;face=MONO,tone=MAUVE,align=:center)
        label(pen,@sprintf("%d / %d",length(visible),config.n_oscillators),center_x,center_y+13,41;face=TYPE,tone=MILK,align=:center)
        name = isempty(visible) ? "Prelude" : VOICE_TEXT[state.role_rows[state.entries[length(visible)].instrument]]
        label(pen,name,center_x,center_y+57,21;tone=GOLD,align=:center)
        return
    end
    struck = lead!==nothing && lead.active
    note = struck ? pitch_label(lead.event.midi) : "Rest"
    label(pen,"PIANO",center_x,center_y-46,17;face=MONO,tone=GOLD,align=:center)
    label(pen,note,center_x,center_y+15,struck ? 49 : 32;tone=struck ? GOLD : FOG,face=TYPE,align=:center)
    label(pen,@sprintf("θ = %03d°",floor(Int,rad2deg(mod2pi(angles[1])))),center_x,center_y+60,20;tone=FOG,face=MONO,align=:center)
end

function history!(pen,model,time,values,left,limit,tone)
    extent = clamp(time/model.t[end],0,1)
    columns = max(1,ceil(Int,501extent))
    tint(pen,tone,.95)
    Cairo.set_line_width(pen,2.4)
    endpoint = 323.
    for column in 0:columns
        index = clamp(searchsortedlast(model.t,time*column/columns),1,length(values))
        endpoint = 323-92values[index]/limit
        horizontal = left+501extent*column/columns
        column==0 ? Cairo.move_to(pen,horizontal,endpoint) : Cairo.line_to(pen,horizontal,endpoint)
    end
    Cairo.stroke(pen)
    disc(pen,left+501extent,endpoint,4;tone)
end

function readout!(pen,live,model,time)
    for (center,value,tone) in ((151,live.speed,GOLD),(383,live.intrinsic,MILK),(611,abs(live.group),MAUVE))
        label(pen,@sprintf("%.5f",value),center,960,29;face=MONO,tone,align=:center)
    end
    label(pen,live.group<0 ? "−" : "+",496,960,27;tone=MAUVE,align=:center)
    label(pen,@sprintf("%.4f",live.K),1294,193,32;face=MONO,tone=MAUVE,align=:right)
    label(pen,@sprintf("%.3f",live.R),1856,193,32;face=MONO,tone=MILK,align=:right)
    history!(pen,model,time,model.K,793,max(model.K[end],.001),MAUVE)
    history!(pen,model,time,model.R,1355,1.,MILK)
end

function tracks!(pen,state,time)
    Cairo.save(pen)
    Cairo.rectangle(pen,1130,615,725,246)
    Cairo.clip(pen)
    for event in state.events
        event.time > time+4 && break
        event.time+event.duration<time-1.8 && continue
        line = state.role_rows[event.instrument]
        horizontal = 1355+(event.time-time)*125
        vertical = row_center(line)+4-clamp((event.midi-ROW_CENTERS[line])*.8,-9,9)
        tone = dot_color(event.oscillator)
        strength = event.time<=time<event.time+event.duration ? .93 : event.time>time ? .38 : .18
        block(pen,horizontal,vertical-2.4,125event.duration,4.8;tone,opacity=strength)
        if event.instrument in (:piano,:bass,:bell,:cello) && 1128 < horizontal < 1824
            label(pen,pitch_label(event.midi),horizontal+4,vertical-5,14;face=MONO,tone,opacity=min(1.,1.7strength))
        end
        if 0<=time-event.time<.32
            disc(pen,1355,vertical,4.8;tone,opacity=1-(time-event.time)/.32)
        end
    end
    Cairo.restore(pen)
    segment(pen,1355,621,1355,857;tone=GOLD,width=1.8,opacity=.86)
    for index in state.byosc[8]
        event = state.events[index]
        if event.instrument == :cello && event.time<=time<event.time+event.duration
            label(pen,pitch_label(event.midi),1101,row_center(state.role_rows[:cello])+6,18;face=MONO,tone=MILK,align=:right)
        end
    end
end

function waveform!(pen,audio,time,sample_rate)
    center_sample = round(Int,time*sample_rate)+1
    for channel in 1:2
        tint(pen,channel==1 ? MAUVE : MILK,channel==1 ? .95 : .52)
        Cairo.set_line_width(pen,channel==1 ? 1.7 : 1.05)
        for horizontal in 0:432
            index = clamp(center_sample+round(Int,(horizontal/432-.5)*sample_rate*.072),1,size(audio,1))
            vertical = 73-43audio[index,channel]
            horizontal==0 ? Cairo.move_to(pen,533,vertical) : Cairo.line_to(pen,533+horizontal,vertical)
        end
        Cairo.stroke(pen)
    end
end

function gap_history!(pen,gaps,time,alpha)
    (isempty(gaps) || alpha<=0) && return
    n = completed_gaps(gaps,time)
    limit = max(500.,ceil(maximum(gap_ms,gaps)/250)*250)
    label(pen,"Entry gap",793,409,27;tone=MILK,opacity=alpha)
    label(pen,"Bass + two pads",944,409,22;tone=FOG,opacity=alpha)
    label(pen,n==0 ? "— ms" : "$(gap_label(gaps[n])) ms",1856,412,38;face=MONO,align=:right,tone=GOLD,opacity=alpha)
    bottom = 594.
    left = 849.
    right = 1856.
    height = 133.

    step = (right-left)/length(gaps)
    for amount in range(0.,limit;length=5)
        top = bottom-height*amount/limit
        label(pen,string(round(Int,amount)),833,top+5,16;face=MONO,tone=FOG,align=:right,opacity=.92alpha)
        segment(pen,left,top,right,top;opacity=(amount==0 ? .5 : .17)*alpha)
    end
    for (i,gap) in enumerate(gaps)
        x = left+(i-.5)*step
        active = i==n
        tone = active ? GOLD : i<=n ? MILK : FOG
        label(pen,gap.chord,x,630,19;face=MONO,tone,align=:center,opacity=(i<=n ? 1. : .55)*alpha)
        i<=n || continue
        h = height*gap_ms(gap)/limit
        w = step*.47
        block(pen,x-w/2,bottom-h,w,h;tone=active ? GOLD : MAUVE,opacity=alpha*(active ? .96 : .65))
        label(pen,string(gap_label(gap)),x,bottom-h-10,22;tone,face=MONO,align=:center,opacity=alpha)
        pulse = exp(-(time-gap_end(gap))/.52)
        active && segment(pen,x-w/2,bottom-h,x+w/2,bottom-h;tone=MILK,opacity=alpha*pulse,width=3.)
    end
end

function compare_chord!(pen,gaps,c,t)
    length(gaps)>=8 || return
    early,late = gaps[4],gaps[8]
    early.chord==late.chord && gap_ms(early)>0 || return
    start = gap_end(late)
    finish = chapter_starts(c)[17]
    start<=t<finish || return
    alpha = smoothstep((t-start)/.45)*smoothstep((finish-t)/.40)
    block(pen,779,363,1095,290;tone=INK,opacity=min(1.,2alpha))
    a = clamp(2alpha-1,0.,1.)
    a>0 || return
    label(pen,"$(early.chord)    /    Bass + two pads",793,409,26;tone=MILK,opacity=a)
    reduction = 100*(1-gap_ms(late)/gap_ms(early))
    label(pen,@sprintf("%.1f%% shorter gap",reduction),1856,409,28;tone=GOLD,align=:right,opacity=a)
    left = 983.
    right = 1627.
    limit = max(500.,ceil(max(gap_ms(early),gap_ms(late))/250)*250)
    for i in 0:4
        x = left+(right-left)*i/4
        segment(pen,x,443,x,596;opacity=.24a)
        amount = round(Int,i*limit/4)
        label(pen,i==4 ? "$amount ms" : string(amount),x,627,18;face=MONO,tone=FOG,align=:center,opacity=a)
    end
    for (i,gap) in enumerate((early,late))
        y = i==1 ? 479 : 564
        tone = i==1 ? MAUVE : GOLD
        w = (right-left)*gap_ms(gap)/limit
        stamp = gap_end(gap)
        label(pen,i==1 ? "First entry" : "Return",793,y-3,22;tone=MILK,opacity=a)
        label(pen,@sprintf("%02d:%04.1f",floor(Int,stamp/60),mod(stamp,60)),793,y+24,18;face=MONO,tone=FOG,opacity=a)
        block(pen,left,y-13,right-left,26;tone=FOG,opacity=.11a)
        block(pen,left,y-13,w,26;tone,opacity=a)
        label(pen,"$(gap_label(gap)) ms",1855,y+13,42;face=MONO,tone,align=:right,opacity=a)
    end
end

function prelude!(pen,state,time,config)
    transition = time-config.coupling_start
    transition >= .55 && return
    block(pen,762,139,1115,207;tone=INK,opacity=1-smoothstep(transition/.35))
    block(pen,762,368,1115,281;tone=INK,opacity=1-smoothstep((transition-.20)/.33))
    alpha = 1-smoothstep((transition+.28)/.28)
    entries = state.entries
    current = count(note -> note.time <= time, entries)
    label(pen,"INDEPENDENT PULSES",793,193,19;face=MONO,tone=MAUVE,opacity=alpha)
    label(pen,"K = 0",1856,193,20;face=MONO,tone=FOG,align=:right,opacity=alpha)
    title = current==0 ? "Six voices" : VOICE_TEXT[state.role_rows[entries[current].instrument]]
    label(pen,title,793,319,76;face=MATH_FACE,opacity=alpha)
    if current>0
        event = entries[current]
        label(pen,event.oscillator in (3,5) ? "SECOND PULSE" : "FIRST NOTE",1510,261,16;face=MONO,tone=FOG,opacity=alpha)
        label(pen,pitch_label(event.midi),1510,319,44;face=MATH_FACE,tone=GOLD,opacity=alpha)
        label(pen,"NEW DOT",1855,261,16;face=MONO,tone=FOG,align=:right,opacity=alpha)
        label(pen,@sprintf("%02d",event.oscillator),1855,319,40;face=MONO,align=:right,opacity=alpha)
    end
    alpha = 1-smoothstep((transition+.05)/.25)
    alpha==0 && return
    label(pen,"ORDER OF ENTRY",793,414,17;tone=FOG,face=MONO,opacity=alpha)
    xpos(i) = 839+970*(i-1)/(length(entries)-1)
    y = 487
    segment(pen,xpos(1),y,xpos(length(entries)),y;opacity=.28alpha,width=1.45)
    current>1 && segment(pen,xpos(1),y,xpos(current),y;tone=MAUVE,opacity=.78alpha,width=2.)
    for (i,note) in enumerate(entries)
        x = xpos(i)
        color = i==current ? GOLD : i<current ? MAUVE : FOG
        strength = i<=current ? alpha : .57alpha
        if i==current
            glow(pen,x,y,40,color,2alpha)
            disc(pen,x,y,19+6exp(-4(time-note.time));tone=color,opacity=.68alpha,outline=1.5)
        end
        if i <= current
            disc(pen,x,y,12;tone=color,opacity=alpha)
            label(pen,note.oscillator,x,y+5,15;tone=INK,bold=true,face=MONO,align=:center,opacity=alpha)
        else
            segment(pen,x,y-5,x,y+5;opacity=.5alpha,width=1.4)
        end
        name = note.instrument==:arp ? "Arp" : VOICE_TEXT[state.role_rows[note.instrument]]
        label(pen,name,x,552,22;tone=color,align=:center,opacity=strength)
        label(pen,@sprintf("%.2f s",note.time),x,588,17;tone=FOG,face=MONO,align=:center,opacity=strength)
    end
end

function chapter_starts(c)
    (0.,2.35,4.4,6.25,8.1,10.1,c.coupling_start,17.,22.,27.,31.5,37.,43.,50.,58.,64.45,72.,83.)
end

function subtitle_lines(c,events)
    gaps = chord_gaps(c,events)
    first = gap_label(gaps[4])
    later = gap_label(gaps[8])
    ("The piano lights the gold dot.",
     "Two pads join, a fraction of a second apart.",
     "The bass enters on dot 6.",
     "Two dots share the arpeggio.",
     "The bells enter on dot 4.",
     "The cello completes the circle.",
     "Coupling begins. Each clock now responds\nto the motion of the other seven.",
     "Each dot’s angle is its phase.\nOne full turn is one cycle.",
     "At 0°, the piano can play a note\nor take a rest.",
     "White shows the piano’s natural speed.\nViolet shows the group’s effect.",
     "Listen to Dm7. The bass and two pads\nenter over $first milliseconds.",
     "Each bar measures the time from the first\nto the last of those three entrances.",
     "Each sine compares two angles.\nTheir sum sets the direction of the pull.",
     "As the dots line up, phase coherence R\napproaches one.",
     "Dot 7 plays at 180°, halfway around the circle.",
     "Dm7 returns. The gap has shrunk\nfrom $first to $later milliseconds.",
     "The clocks stay in step\nas the notes grow sparse.",
     "The piano returns to D4.\nThe sound fades as the dots keep moving.")
end

function subtitle_timestamp(t)
    ms = round(Int,1000t)
    @sprintf("%02d:%02d:%02d,%03d",ms÷3600000,ms÷60000%60,ms÷1000%60,ms%1000)
end

function write_subtitles(path,c,events)
    marks = chapter_starts(c)
    lines = subtitle_lines(c,events)
    open(path,"w") do io
        for i in eachindex(marks)
            start = marks[i]+.05
            stop = min(i<length(marks) ? marks[i+1]-.08 : duration(c)-.50,start+6.60)
            println(io,i)
            println(io,subtitle_timestamp(start)," --> ",subtitle_timestamp(stop))
            println(io,lines[i])
            println(io)
        end
    end
end

function draw_frame!(state::VisualState, config, model, audio, time)
    pen = state.ctx
    Cairo.save(pen)
    Cairo.set_source_surface(pen,state.background,0,0)
    Cairo.paint(pen)
    Cairo.scale(pen,state.width/1920,state.height/1080)
    live = live_equation(model,time)
    orbits!(pen,state,live,model,time,lead_status(state,time),config)
    readout!(pen,live,model,time)
    gap_history!(pen,state.gaps,time,time>=config.coupling_start ? 1. : 0.)
    prelude!(pen,state,time,config)
    compare_chord!(pen,state.gaps,config,time)
    Cairo.save(pen)
    roll_transform!(pen)
    tracks!(pen,state,time)
    Cairo.restore(pen)

    waveform!(pen,audio,time,config.sample_rate)
    label(pen,chord_at(time,config),1470,101,35;face=TYPE,tone=MAUVE)
    label(pen,@sprintf("%02d:%04.1f",div(floor(Int,time*10),600),mod(floor(Int,time*10),600)/10),1856,101,32;face=MONO,align=:right)
    marks = chapter_starts(config)
    chapter = findlast(x->x<=time,marks)
    label(pen,@sprintf("%02d / 18",chapter),64,1044,19;face=MONO,tone=GOLD)
    label(pen,time >= config.bars*bar_duration(config) ? "RESONANCE" : @sprintf("BAR  %02d / %02d",1+floor(Int,time/bar_duration(config)),config.bars),
          1855,1044,18;face=MONO,tone=FOG,align=:right)

    for i in eachindex(marks)
        start=marks[i]
        finish=i==length(marks) ? duration(config) : marks[i+1]
        left=202+1473start/duration(config)
        width=1473(finish-start)/duration(config)-5
        block(pen,left,1036,width,3;tone=FOG,opacity=.25)
        block(pen,left,1036,width*clamp((time-start)/(finish-start),0.,1.),3;tone=GOLD)
    end
    Cairo.restore(pen)
    Cairo.flush(state.surface)
    state.surface
end

function render_frame(config,model,events,audio,time; width=config.width,height=config.height)
    state=visual_state(config,events;width,height)
    draw_frame!(state,config,model,audio,time)
    Cairo.destroy(state.ctx)
    Cairo.destroy(state.background)
    state.surface
end

function save_frame(path,config,model,events,audio,time; width=config.width,height=config.height)
    surface=render_frame(config,model,events,audio,time;width,height)
    Cairo.write_to_png(surface,path)
    Cairo.destroy(surface)
    path
end

function render_video(path, wav, c, sim, events, audio)
    state = visual_state(c, events)
    command = `$(FFMPEG.ffmpeg()) -v error -y -f rawvideo -pixel_format bgra -video_size $(c.width)x$(c.height) -framerate $(c.fps) -i pipe:0 -i $wav -c:v libx264 -preset fast -crf 19 -pix_fmt yuv420p -c:a aac -b:a 256k -shortest $path`
    frames = round(Int, duration(c)*c.fps)
    open(command, "w") do pipe
        for frame in 0:frames-1
            surface = draw_frame!(state, c, sim, audio, frame/c.fps)
            GC.@preserve surface unsafe_write(pipe, Ptr{UInt8}(Cairo.image_surface_get_data(surface)), UInt(c.width*c.height*4))
            frame % (10c.fps) == 0 && println("Video: ", frame, " / ", frames)
        end
    end
end

function check_math(c, sim, events)
    error_rhs = 0.0
    for j in 1:240:length(sim.t)
        phase = sim.theta[j,:]
        direct = [sim.omega[i] + sim.K[j]/length(phase)*sum(sin.(phase .- phase[i])) for i in eachindex(phase)]
        error_rhs = max(error_rhs, maximum(abs.(direct .- kuramoto_rhs(phase, sim.omega, sim.K[j]))))
    end
    fine = simulate(Config(dt=c.dt/2, width=c.width, height=c.height, fps=c.fps))
    error_step = maximum(abs.(sim.theta[end,:] .- fine.theta[end,:]))
    pairs = count(clashes(events[i],events[j]) for i in eachindex(events) for j in i+1:length(events))
    @printf("Equation error %.2e | half-step error %.2e | R %.3f -> %.3f | notes %d | second clashes %d\n",
            error_rhs, error_step, sim.R[1], sim.R[end], length(events), pairs)
    error_rhs < 1e-10 && error_step < 1e-7 && pairs == 0 || error("Check failed")
end

function main(args=ARGS)
    out = mkpath(joinpath(@__DIR__, "SYNCHRONIA_output"))
    c = validate_config(Config())
    sim = simulate(c)
    events = sequence(c, sim)
    check_math(c, sim, events)
    write_midi(joinpath(out,"SYNCHRONIA.mid"), events, c)
    "--midi" in args && return println("Finished ", out)
    audio = render_audio(c, events)
    wav = joinpath(out,"SYNCHRONIA.wav")
    write_audio(wav, audio, c)
    write_subtitles(joinpath(out,"SYNCHRONIA.srt"), c, events)
    "--audio" in args || render_video(joinpath(out,"SYNCHRONIA.mp4"), wav, c, sim, events, audio)
    println("Finished ", out)
end

main()