reset_rng() = StableRNG(1234)
reset_rng(seed) = StableRNG(seed)

"""
    common_simulation()

Return parameters common to all scenarios.
"""
function common_simulation()
    modelproj = MVIA.esri_102010() # from SubionosphericInversionAlgorithms.jl

    # Simulation boundaries
    west, east = -136.5, -91
    south, north = 46, 64

    pathstep = 50e3
    lengthscale = 600e3          # obs2grid_distance radius and variogram range
    krig_threshold = 0.2^2
    krig_dr= 20e3
    return (; modelproj, west, east, south, north, pathstep, lengthscale, krig_threshold, krig_dr)
end

"""
    buildpaths()

Return a vector of `(Transmitter, Receiver)` propagation paths used in the scenarios.
"""
function buildpaths()
    transmitters = [TRANSMITTER[:NLK], TRANSMITTER[:NML]]
    receivers = [
        Receiver("Whitehorse", 60.724, -135.043, 0.0, VerticalDipole()),
        Receiver("Churchill", 58.74, -94.085, 0.0, VerticalDipole()),
        Receiver("Stony Rapids", 59.253, -105.834, 0.0, VerticalDipole()),
        Receiver("Fort Smith", 60.006, -111.92, 0.0, VerticalDipole()),
        Receiver("Bella Bella", 52.1675508, -128.1545219, 0.0, VerticalDipole()),
        Receiver("Nahanni Butte", 61.0304412, -123.3926734, 0.0, VerticalDipole()),
        Receiver("Juneau", 58.32, -134.41, 0.0, VerticalDipole()),
        Receiver("Ketchikan", 55.35, -131.673, 0.0, VerticalDipole()),
        Receiver("Winnipeg", 49.8822, -97.1308, 0.0, VerticalDipole()),
        Receiver("IslandLake", 53.8626, -94.6658, 0.0, VerticalDipole()),
        Receiver("Gillam", 56.3477, -94.7093, 0.0, VerticalDipole())
    ]
    paths = [(tx, rx) for tx in transmitters for rx in receivers]

    return paths
end

function buildtruepaths()
    transmitters = [
        Transmitter{VerticalDipole}(TRANSMITTER[:NLK].name, TRANSMITTER[:NLK].latitude, TRANSMITTER[:NLK].longitude, TRANSMITTER[:NLK].antenna, TRANSMITTER[:NLK].frequency,240e3),    
        Transmitter{VerticalDipole}(TRANSMITTER[:NML].name, TRANSMITTER[:NML].latitude, TRANSMITTER[:NML].longitude, TRANSMITTER[:NML].antenna, TRANSMITTER[:NML].frequency, 235e3)
    ]
    receivers = [
        Receiver("Whitehorse", 60.724, -135.043, 0.0, VerticalDipole()),
        Receiver("Churchill", 58.74, -94.085, 0.0, VerticalDipole()),
        Receiver("Stony Rapids", 59.253, -105.834, 0.0, VerticalDipole()),
        Receiver("Fort Smith", 60.006, -111.92, 0.0, VerticalDipole()),
        Receiver("Bella Bella", 52.1675508, -128.1545219, 0.0, VerticalDipole()),
        Receiver("Nahanni Butte", 61.0304412, -123.3926734, 0.0, VerticalDipole()),
        Receiver("Juneau", 58.32, -134.41, 0.0, VerticalDipole()),
        Receiver("Ketchikan", 55.35, -131.673, 0.0, VerticalDipole()),
        Receiver("Winnipeg", 49.8822, -97.1308, 0.0, VerticalDipole()),
        Receiver("IslandLake", 53.8626, -94.6658, 0.0, VerticalDipole()),
        Receiver("Gillam", 56.3477, -94.7093, 0.0, VerticalDipole())
    ]
    paths = [(tx, rx) for tx in transmitters for rx in receivers]

    return paths
end


"""
    buildAVIDpaths()

Return a vector of `(Transmitter, Receiver)` propagation paths from the Array for VLF Imaging of the D-region (AVID).
"""
function buildAVIDpaths()
    transmitters = [
        Transmitter{VerticalDipole}(TRANSMITTER[:NLK].name, TRANSMITTER[:NLK].latitude, TRANSMITTER[:NLK].longitude, TRANSMITTER[:NLK].antenna, TRANSMITTER[:NLK].frequency,240e3),    
        Transmitter{VerticalDipole}(TRANSMITTER[:NML].name, TRANSMITTER[:NML].latitude, TRANSMITTER[:NML].longitude, TRANSMITTER[:NML].antenna, TRANSMITTER[:NML].frequency, 235e3)
    ]
    receivers = [
        Receiver("WHI", 60.751, -135.101, 0.0, VerticalDipole()),
        Receiver("CH", 58.763, -94.080, 0.0, VerticalDipole()),
        Receiver("RAB", 58.222, -103.680, 0.0, VerticalDipole()),
        Receiver("FSM", 60.026, -111.931, 0.0, VerticalDipole()),
        Receiver("CAL", 51.654, -128.133, 0.0, VerticalDipole()),
        Receiver("FSI", 61.757, -121.229, 0.0, VerticalDipole()),
        Receiver("JU", 58.590, -134.904, 0.0, VerticalDipole()),
        Receiver("PRU", 54.310, -130.326, 0.0, VerticalDipole()),
        Receiver("PIN", 50.258, -95.865, 0.0, VerticalDipole()),
        Receiver("ISL", 53.855, -94.660, 0.0, VerticalDipole()),
        Receiver("GIL", 56.377, -94.644, 0.0, VerticalDipole())
    ]
    paths = [(tx, rx) for tx in transmitters for rx in receivers]

    return paths
end

"""
    buildreducedAVIDpaths()

Return a vector of `(Transmitter, Receiver)` propagation paths from the Array for VLF Imaging of the D-region (AVID). This removes CH, JU, and PRU from the array.
"""
function buildreducedAVIDpaths()
    transmitters = [
        Transmitter{VerticalDipole}(TRANSMITTER[:NLK].name, TRANSMITTER[:NLK].latitude, TRANSMITTER[:NLK].longitude, TRANSMITTER[:NLK].antenna, TRANSMITTER[:NLK].frequency,240e3),    
        Transmitter{VerticalDipole}(TRANSMITTER[:NML].name, TRANSMITTER[:NML].latitude, TRANSMITTER[:NML].longitude, TRANSMITTER[:NML].antenna, TRANSMITTER[:NML].frequency, 235e3)
    ]
    receivers = [
        Receiver("WHI", 60.751, -135.101, 0.0, VerticalDipole()),
        Receiver("RAB", 58.222, -103.680, 0.0, VerticalDipole()),
        Receiver("FSM", 60.026, -111.931, 0.0, VerticalDipole()),
        Receiver("CAL", 51.654, -128.133, 0.0, VerticalDipole()),
        Receiver("FSI", 61.757, -121.229, 0.0, VerticalDipole()),
        Receiver("PIN", 50.258, -95.865, 0.0, VerticalDipole()),
        Receiver("ISL", 53.855, -94.660, 0.0, VerticalDipole()),
        Receiver("GIL", 56.377, -94.644, 0.0, VerticalDipole())
    ]
    paths = [(tx, rx) for tx in transmitters for rx in receivers]

    return paths
end

"""
    buildAVIDpluspaths()

Return a vector of `(Transmitter, Receiver)` propagation paths from AVID including an AARDVARK receiver near Edmonton.
"""
function buildAVIDpluspaths()
    transmitters = [
        Transmitter{VerticalDipole}(TRANSMITTER[:NLK].name, TRANSMITTER[:NLK].latitude, TRANSMITTER[:NLK].longitude, TRANSMITTER[:NLK].antenna, TRANSMITTER[:NLK].frequency,240e3),    
        Transmitter{VerticalDipole}(TRANSMITTER[:NML].name, TRANSMITTER[:NML].latitude, TRANSMITTER[:NML].longitude, TRANSMITTER[:NML].antenna, TRANSMITTER[:NML].frequency, 235e3)
    ]
    receivers = [
        Receiver("WHI", 60.751, -135.101, 0.0, VerticalDipole()),
        Receiver("CH", 58.763, -94.080, 0.0, VerticalDipole()),
        Receiver("RAB", 58.222, -103.680, 0.0, VerticalDipole()),
        Receiver("FSM", 60.026, -111.931, 0.0, VerticalDipole()),
        Receiver("CAL", 51.654, -128.133, 0.0, VerticalDipole()),
        Receiver("FSI", 61.757, -121.229, 0.0, VerticalDipole()),
        Receiver("JU", 58.590, -134.904, 0.0, VerticalDipole()),
        Receiver("PRU", 54.310, -130.326, 0.0, VerticalDipole()),
        Receiver("PIN", 50.258, -95.865, 0.0, VerticalDipole()),
        Receiver("ISL", 53.855, -94.660, 0.0, VerticalDipole()),
        Receiver("GIL", 56.377, -94.644, 0.0, VerticalDipole()),
        Receiver("ED", 53.147, -113.343, 0.0, VerticalDipole())
    ]
    paths = [(tx, rx) for tx in transmitters for rx in receivers]

    return paths
end

function txpower(paths, txname::AbstractString)
    for (tx, _) in paths
        tx.name == txname && return tx.power
    end
    error("No transmitter found with name = $txname")
end

#TODO: Why is rng not defaulted to reset_rng()?
function sample_values(A::KeyedArray, n::Int; rng=Random.default_rng())
    data = parent(A)              # raw Array
    idx = sample(rng, eachindex(data), n, replace=false)
    return data[idx]
end

"""
    epp_time_indices(T, D; nsteps=0) → Vector{Int}

Map the `T` samples of a truth file's time axis onto `D` filter epochs.

- `nsteps > 0`: `nsteps` samples at `round(k*T/nsteps)`, `k = 1:nsteps`, each repeated
  `D ÷ nsteps` times (e.g. `T = D = 10`, `nsteps = 5` → `[2,2,4,4,6,6,8,8,10,10]`).
- `nsteps == 0`, `T == D`: `1:T`.
- `nsteps == 0`, `T > D`: `D` samples from `1` to `T` rounded from an even spacing
  (e.g. `T = 10`, `D = 6` → `[1,3,5,6,8,10]`); see `ramp_subsample`.

A warning is issued when the distinct samples are not evenly spaced.
"""
function epp_time_indices(T::Int, D::Int; nsteps::Int=0)
    if nsteps > 0
        D % nsteps == 0 || error("EPP_STEPS = $nsteps must divide DATALENGTH = $D")
        nsteps ≤ T || error("EPP_STEPS = $nsteps exceeds the $T samples in the truth file")
        base = [round(Int, k * T / nsteps) for k in 1:nsteps]
        idx = repeat(base; inner=D ÷ nsteps)
    elseif T == D
        base = idx = collect(1:T)
    elseif T > D
        base = idx = ramp_subsample(T, D)
    else
        error("Truth file has $T samples < DATALENGTH = $D; set EPP_STEPS to duplicate samples")
    end

    length(base) > 1 && !allequal(diff(base)) &&
        @warn "EPP truth samples are not evenly spaced" samples=base spacing=diff(base)
    return idx
end

"""
    ramp_subsample(T, D) → Vector{Int}

`D` indices into `1:T` (`T > D`) nearest to an even spacing from `1` to `T`, so each
selected sample lies within half a sample of a linear ramp.
"""
ramp_subsample(T::Int, D::Int) = round.(Int, range(1, T; length=D))

"""
    observation_truth(name, datatypes; paths, nsteps=0) → Dict{Symbol,Matrix{Float64}}

Noiseless `(path × DATALENGTH)` truth for each field in `datatypes`, read from the
JLD2 file `name` (`obsamp`, `obsphase`: path × component, or path × component × t
for ramped EPP truth; Z₀H amplitudes in dB re 1 µV/m, phases in rad).

- `:amp`   — Hy amplitude converted to B in dB re 1 pT
- `:phase` — Hy phase (rad)
- `:s2`, `:s3` — Cartesian (normalized-Stokes) coordinates of the Hx/Hy ratio via
  `MVIA.polarization_s2s3`. The Z₀H dB reference cancels in the ratio.

A 2-D file is time-constant. A 3-D file is mapped onto the filter epochs by
`epp_time_indices(size(obsamp, 3), DATALENGTH; nsteps)`.
"""
function observation_truth(name, datatypes; paths, nsteps::Int=0)
    obs_fname = joinpath(@__DIR__, "inputs", basename(name) * ".jld2")
    obsamp, obsphase, components = jldopen(obs_fname, "r") do f
        f["obsamp"], f["obsphase"], haskey(f, "components") ? f["components"] : nothing
    end

    npaths = length(paths)
    size(obsamp, 1) == npaths ||
        error("$obs_fname has $(size(obsamp, 1)) paths; expected $npaths")

    if isnothing(components)
        hy = LongwaveModePropagator.index(Fields.Hy)
        hx = LongwaveModePropagator.index(Fields.Hx)
    else
        hy = findfirst(==("Hy"), components)
        hx = findfirst(==("Hx"), components)
    end

    if ndims(obsamp) == 2
        nsteps > 0 && @warn "EPP_STEPS = $nsteps ignored: $obs_fname has no time axis"
        obsamp = reshape(obsamp, size(obsamp)..., 1)
        obsphase = reshape(obsphase, size(obsphase)..., 1)
        tidx = fill(1, DATALENGTH)
    else
        tidx = epp_time_indices(size(obsamp, 3), DATALENGTH; nsteps)
        @info "EPP truth samples" file=basename(obs_fname) ntruth=size(obsamp, 3) tidx
    end

    any(isnan, obsamp[:, [hy, hx], unique(tidx)]) &&
        error("$obs_fname contains NaN at requested samples $(unique(tidx)); the ramp run may be incomplete")

    ahy, phy = obsamp[:, hy, tidx], obsphase[:, hy, tidx]
    ahx, phx = obsamp[:, hx, tidx], obsphase[:, hx, tidx]

    truth = Dict{Symbol,Matrix{Float64}}()
    if :amp in datatypes
        truth[:amp] = ahy .+ MVIA.ZH_DBUVM_TO_B_DBPT  # Z₀Hy dB µV/m → B dB pT
    end
    if :phase in datatypes
        truth[:phase] = phy
    end
    if :s2 in datatypes || :s3 in datatypes
        s2s3 = MVIA.polarization_s2s3.(ahy, phy, ahx, phx)
        truth[:s2] = getindex.(s2s3, 1)
        truth[:s3] = getindex.(s2s3, 2)
    end
    return truth
end

""""
    observations(name, σobs, datatypes; paths=buildpaths(), rng=reset_rng(), nsteps=0)

Noisy observation KeyedArray `(field × path × t)` for the fields in `datatypes`
(canonical order (:amp, :phase, :s2, :s3)), built from `observation_truth`.
`σobs` is either a NamedTuple of per-field σ or a `(field × path)` KeyedArray.

NOTE: independent per-observable Gaussian noise is consistent with the scalar diagonal R. 

For every requested field `f`, a noiseless copy is stored under
`Symbol(f, "_noiseless")`. Each `t` slice is an independent noise realization,
including epochs that repeat the same truth sample.
"""
function observations(name, σobs::NamedTuple, datatypes::Tuple; paths=buildpaths(), rng=reset_rng(), nsteps::Int=0)
    truth = observation_truth(name, datatypes; paths, nsteps)
    npaths = length(paths)

    fields = [collect(datatypes); [Symbol(df, "_noiseless") for df in datatypes]]
    data = KeyedArray(Array{Float64,3}(undef, length(fields), npaths, DATALENGTH);
        field=fields, path=MVIA.pathname.(paths), t=1:DATALENGTH)

    for df in datatypes
        data(field=Symbol(df, "_noiseless")) .= truth[df]
        data(field=df) .= truth[df] .+ σobs[df] .* randn(rng, npaths, DATALENGTH)
    end

    return data
end

function observations(name, σobs::KeyedArray, datatypes::Tuple; paths=buildpaths(), rng=reset_rng(), nsteps::Int=0)
    collect(σobs.path) == MVIA.pathname.(paths) ||
        error("observations: σobs path axis does not match paths")

    truth = observation_truth(name, datatypes; paths, nsteps)
    npaths = length(paths)

    fields = [collect(datatypes); [Symbol(df, "_noiseless") for df in datatypes]]
    data = KeyedArray(Array{Float64,3}(undef, length(fields), npaths, DATALENGTH);
        field=fields, path=MVIA.pathname.(paths), t=1:DATALENGTH)

    for df in datatypes
        data(field=Symbol(df, "_noiseless")) .= truth[df]
        data(field=df) .= truth[df] .+ Array(σobs(field=df)) .* randn(rng, npaths, DATALENGTH)
    end

    return data
end

"""
observations(name, σamp, σphase)

From filename "name" read in a JLD2 file of amp and phase measurments and randomly add noise from provided σamp, σphase.
This selects and converts data from Z0Hy to By in dB re 1 pT.
"""
function observations(name, σamp, σphase; paths=buildpaths(), rng=reset_rng())

    obs_fname = joinpath(@__DIR__, "inputs", basename(name) * ".jld2")
    f = jldopen(obs_fname, "r")
    obsamp, obsphase = f["obsamp"], f["obsphase"]

    npaths = length(paths)
    data = KeyedArray(Array{Float64,3}(undef, 4, npaths, DATALENGTH);
        field=[:amp, :phase, :amp_noiseless, :phase_noiseless], path=MVIA.pathname.(paths), t=1:DATALENGTH)

    amp_pT   = obsamp[:,5] .- (20log10(C0) - 120)   # dB re 1 pT, Z₀Hy column
    phase_Hy = obsphase[:,5] 

    data(:amp_noiseless) .= amp_pT # Convert to dB re 1 pT from dB re 1 uV/m
    data(:phase_noiseless) .= phase_Hy
    data(:amp) .= amp_pT .+ σamp.*randn(rng, npaths, DATALENGTH)
    data(:phase) .= phase_Hy .+ σphase.*randn(rng, npaths, DATALENGTH)

    return data
end

"""
observations(name, σamp, σphase)

From filename "name" read in a JLD2 file of amp and phase measurments and randomly add noise from provided σamp, σphase.
"""
function observations(name)
    
    obs_fname = joinpath(@__DIR__, "inputs", basename(name) * ".jld2")
    f = jldopen(obs_fname, "r")
    data = f["params"].data.contents

    return data
end

bound_sigma(p95, df::Symbol) =
    df === :amp   ? p95.amp_y_dB          :
    df === :phase ? deg2rad(p95.pha_y_deg) :
    df === :s2    ? p95.s2                 :
    df === :s3    ? p95.s3                 :
    error("bound_sigma: no per-path σ for observable :$df")

const FRAME_PREFIX = "worst/"
const FRAME_OBS = (amp="By_amp", phase="By_phase", s2="s2", s3="s3")

function load_frame_sigma(datatypes::Tuple, paths, file)
    isfile(file) || error("load_frame_sigma: $file not found")

    pathnames = MVIA.pathname.(paths)
    σ = jldopen(file, "r") do f
        units, avail, pairkeys = f["units"], f["observables"], f["pairs"]

        for df in datatypes
            haskey(FRAME_OBS, df) ||
                error("load_frame_sigma: no observable mapped for :$df")
            FRAME_OBS[df] in avail ||
                error("load_frame_sigma: $(FRAME_OBS[df]) not in $(basename(file)); \
                       file has $avail")
        end
        for p in pathnames
            p in pairkeys || error("load_frame_sigma: no entry for $p in \
                $(basename(file)); file has $(sort(pairkeys))")
        end

        [let obs = FRAME_OBS[df],
             w = abs(f[FRAME_PREFIX * p * "/" * obs].worst)
            string(units[obs]) == "deg" ? deg2rad(w) : w
         end for df in datatypes, p in pathnames]
    end

    return KeyedArray(σ; field=collect(datatypes), path=pathnames)
end

function construct_R(datatypes, paths; noisefile = "rotated_error_bound.jld2",  framefile  = "avid_worst.jld2")
    npaths = length(paths)

    ### Construct observation-noise parameters.
    σamp_model = parse(Float64, get(ENV, "SIGMA_AMP_MODEL", "0.435"))
    σphase_model = deg2rad(parse(Float64, get(ENV, "SIGMA_PHASE_MODEL", "4.35")))
    σs2_model = parse(Float64, get(ENV, "SIGMA_S2_MODEL", "0.055"))
    σs3_model = parse(Float64, get(ENV, "SIGMA_S3_MODEL", "0.065"))
    σmodel = (amp=σamp_model, phase=σphase_model, s2=σs2_model, s3=σs3_model)

    if parse(Bool, get(ENV, "NOMINAL_NOISE", "true"))
        σamp_meas = parse(Float64, get(ENV, "SIGMA_AMP_MEAS", "0.126"))
        σphase_meas = deg2rad(parse(Float64, get(ENV, "SIGMA_PHASE_MEAS", "0.83")))
        σs2_meas = parse(Float64, get(ENV, "SIGMA_S2_MEAS", "0.0124"))
        σs3_meas = parse(Float64, get(ENV, "SIGMA_S3_MEAS", "0.0129"))
        σmeas_nom = (amp=σamp_meas, phase=σphase_meas, s2=σs2_meas, s3=σs3_meas)
        σmeas = KeyedArray([σmeas_nom[df] for df in datatypes, _ in paths];
            field=collect(datatypes), path=MVIA.pathname.(paths))

        σamp_frame = parse(Float64, get(ENV, "SIGMA_AMP_FRAME", "0.0427"))
        σphase_frame = deg2rad(parse(Float64, get(ENV, "SIGMA_PHASE_FRAME", "0.123")))
        σs2_frame = parse(Float64, get(ENV, "SIGMA_S2_FRAME", "0.0163"))
        σs3_frame = parse(Float64, get(ENV, "SIGMA_S3_FRAME", "0.00226"))
        σframe_nom = (amp=σamp_frame, phase=σphase_frame, s2=σs2_frame, s3=σs3_frame)
        σframe = KeyedArray([σframe_nom[df] for df in datatypes, _ in paths];
            field=collect(datatypes), path=MVIA.pathname.(paths))

    else
        file = joinpath(@__DIR__, "inputs", noisefile)
        isfile(file) || error("construct_R: $file not found")
        bound = load(file, "bound")

        boundkeys = map(paths) do p
            parts = split(MVIA.pathname(p), '-'; limit=2)
            length(parts) == 2 ||
                error("construct_R: cannot parse tx/rx from path name $(MVIA.pathname(p))")
            key = (String(parts[2]), String(parts[1]))
            haskey(bound, key) || error("construct_R: no entry for $key in $(basename(file)); \
                file has $(sort(collect(keys(bound))))")
            key
        end

        σmeas = KeyedArray([bound_sigma(bound[k].p95, df) for df in datatypes, k in boundkeys];
            field=collect(datatypes), path=MVIA.pathname.(paths))

        σframe = load_frame_sigma(datatypes, paths, joinpath(@__DIR__, "inputs", framefile))        
    end

    R_model = KeyedArray(fill(NaN, length(datatypes), npaths, DATALENGTH);
    field=collect(datatypes), path=MVIA.pathname.(paths), t=1:DATALENGTH)
    for df in datatypes
        R_model(field=df) .= σmodel[df]^2
    end

    R_frame = KeyedArray(fill(NaN, length(datatypes), npaths, DATALENGTH);
        field=collect(datatypes), path=MVIA.pathname.(paths), t=1:DATALENGTH)
        for df in datatypes
            R_frame(field=df) .= Array(σframe(field=df)).^2
        end

    R_meas = KeyedArray(fill(NaN, length(datatypes), npaths, DATALENGTH);
    field=collect(datatypes), path=MVIA.pathname.(paths), t=1:DATALENGTH)
    for df in datatypes
        R_meas(field=df) .= Array(σmeas(field=df)).^2
    end

    R = R_model + R_meas + R_frame

    σobs = KeyedArray(hypot.(Array(σmeas), Array(σframe));
    field=collect(datatypes), path=MVIA.pathname.(paths))

    return(R, σmodel, σmeas, σframe, σobs)
end

function init_params()
    ### Read parameters from environment variables, with defaults if not set.
    new_folder = get(ENV, "NEW_FOLDER", "false")

    ens_size = parse(Int, get(ENV, "ENS_SIZE", "4"))
    ntimes = parse(Int, get(ENV, "ITRS", "1"))
    shuffle_xy = parse(Bool, get(ENV, "SHUFFLE_XY", "false"))
    ρ = parse(Float64, get(ENV, "RHO","1.1"))
    xy_file = get(ENV, "XY_FILE","false")
    rng = reset_rng()

    statetypes = ()
    if parse(Bool, get(ENV, "DO_XY", "true")) # Currently, only "true" is supported
        statetypes = (statetypes..., :xy)
    end

    ### Observable selection knobs.
    # Canonical order (:amp, :phase, :s2, :s3) fixes the stacked observation-vector
    # layout [field₁(paths); field₂(paths); ...] shared by data, R, and the LETKF
    # updates (see MVIA.fieldrange). :amp/:phase are the absolute Hy observables;
    # :s2/:s3 are the Cartesian coordinates of the Hx/Hy ratio, invariant to TX
    # power and to trellis phase offsets common to the two loop channels.
    datatypes = ()
    if parse(Bool, get(ENV, "DO_AMP", "true")) 
        datatypes = (datatypes..., :amp)
    end
    if parse(Bool, get(ENV, "DO_PHASE", "true"))
        datatypes = (datatypes..., :phase)
    end
    if parse(Bool, get(ENV, "DO_S2", "false"))
        datatypes = (datatypes..., :s2)
    end
    if parse(Bool, get(ENV, "DO_S3", "false"))
        datatypes = (datatypes..., :s3)
    end
    isempty(datatypes) &&
        error("No observable types selected: at least one of DO_AMP, DO_PHASE, DO_S2, DO_S3 must be true")

    ### Determine which data file to use based on time of day and exact array configuration.
    timeofday = get(ENV,"TOD","day")
    pathset = get(ENV, "PATHS", "AVID")

    if timeofday == "day" && pathset == "Standard"
        dt = DateTime(2020, 3, 1, 20, 00) #using Dates
    elseif timeofday == "day" && (pathset == "AVID" || pathset == "AVIDPLUS" || pathset == "reducedAVID")
        dt = DateTime(2025, 6, 1, 19, 00)
    elseif timeofday == "morning" && (pathset == "AVID" || pathset == "AVIDPLUS" || pathset == "reducedAVID")
        dt = DateTime(2025, 6, 1, 13, 00)
    elseif timeofday == "night" && (pathset == "AVID" || pathset == "AVIDPLUS" || pathset == "reducedAVID")
        dt = DateTime(2025, 6, 2, 7)
    else
        error("Unknown time and pathset combination: ", timeofday, " ", pathset)
    end

    epp = get(ENV, "EPP", "none")
    epp_steps = parse(Int, get(ENV, "EPP_STEPS", "0"))  # 0: use the truth file's samples directly
    epp_steps ≥ 0 || error("EPP_STEPS must be ≥ 0; got $epp_steps")

    if pathset == "Standard"
        paths = buildpaths()
        datafile = "inputs/"*timeofday*"1"
    elseif pathset == "AVID"
        paths = buildAVIDpaths()
        if epp == "none"
            datafile = "inputs/"*timeofday*"1_buildAVIDpaths"
        else
            datafile = "inputs/"*timeofday*"1_"*epp
        end
    elseif pathset == "AVIDPLUS"
        paths = buildAVIDpluspaths()
        datafile = "inputs/"*timeofday*"1_buildAVIDpluspaths"
    elseif pathset == "reducedAVID"
        paths = buildreducedAVIDpaths()
        if epp == "none"
            datafile = "inputs/"*timeofday*"1_buildreducedAVIDpaths"
        else
            datafile = "inputs/"*timeofday*"1_"*epp
        end
    else
        error("Unknown Pathset: ", pathset)
    end

    npaths = length(paths)

    R, σmodel, σmeas, σframe, σobs = construct_R(datatypes, paths)

    ### Create geospatial grid and related parameters

    @unpack west, east, south, north, modelproj,
        pathstep, lengthscale, krig_threshold, krig_dr = common_simulation()

    # Setup Grid
    dr = parse(Float64, get(ENV, "DR_KM", "200")) * 1e3
    modelsteps = ((;dr, lengthscale),)

    x_grid, y_grid = MVIA.build_xygrid(west, east, south, north, MVIA.wgs84(), modelproj; dr) #build_xygrid() & wgs84() defined in MVIA

    trans = Proj.Transformation(modelproj, MVIA.wgs84())
    lola = trans.(parent(parent(MVIA.densify(x_grid, y_grid))))

    localization = MVIA.obs2grid_distance(lola, paths; r=lengthscale, pathstep=pathstep)
    localization_mask = get(ENV, "LOCALIZATION_MASK", "KRIGING")
    if localization_mask == "RECTANGLE"
        filterbounds!(localization, lola, west, east, south, north)
    elseif localization_mask =="KRIGING"
        keep = MVIA.krigingkeep(paths, modelproj, x_grid, y_grid, krig_threshold;
            krig_dr=krig_dr, pathstep=pathstep, range=lengthscale)
        filterbounds!(localization, keep)
    else
        error("Unknown localization mask: "*localization_mask)
    end

    # Build interpolant (needed for plots)
    itppts = MVIA.build_xygrid(MVIA.anylocal(localization), x_grid, y_grid)
    itp = MVIA.ScatteredInterpolant(SI.GeneralizedPolyharmonic(1,1), modelproj, itppts) #MVIA extends SI.ScatteredInterpolant

    ### Build the initial background ensemble parameters. NOTE: for best results, ensure LMPTools.ferguson() has been updated to add 0.15 to Beta. 
    ncells = length(lola)
    σ_h = parse(Float64, get(ENV, "SIGMA_H", "2"))
    σ_B = parse(Float64, get(ENV, "SIGMA_B", "0.04"))
    hB = fill(σ_h, ncells) # σ_h′
    bB = fill(σ_B, ncells) # σ_β

    h_off = parse(Float64, get(ENV, "H_OFF", "0"))
    b_off = parse(Float64, get(ENV, "B_OFF", "0"))
    #These two commands allow brute force testing of initial background ensemble means. Generally should be left at

    estimator_name = get(ENV, "WAIT_ESTIMATOR", "THOMSON")
    if     estimator_name == "FIRI"
        back_estimator = FIRIFit()
    elseif estimator_name == "MCRAETHOMSON" || estimator_name == "THOMSON"
        back_estimator = McRaeThomson()
    elseif estimator_name == "FERGUSON"
        back_estimator = Ferguson()
    else
        throw(ArgumentError(
            "Unknown WAIT_ESTIMATOR='$estimator_name'. " *
            "Options: FERGUSON (default), FIRI, MCRAETHOMSON (alias THOMSON)."))
    end

    hb0 = [hprime_beta(back_estimator, ll, dt) for ll in lola]
    h0 = getindex.(hb0, 1) .+ h_off
    b0 = getindex.(hb0, 2) .+ b_off

    @assert length(h0) == length(hB) == ncells

    return(;new_folder, ens_size, ntimes, shuffle_xy, ρ, xy_file, rng, statetypes, datatypes, 
    timeofday, pathset, dt, epp, epp_steps, paths, datafile, σmodel, σmeas, σframe, σobs, R, pathstep, modelsteps,
    x_grid, y_grid, localization, localization_mask, krig_threshold, itp, σ_h, σ_B, hB, bB, h_off, b_off, estimator_name, h0, b0)
end

function init_rx_params(p)
    statetypes = (p.statetypes..., :rx)
    rx_scenario = parse(Int, get(ENV, "RX_SCENARIO", "0"))

    # Paths whose normalized posterior max exceeds this threshold use the MAP Bϕ
    # deterministically (all members same offset) instead of per-member sampling.
    # Collapses phase-ensemble spread once a path is confident, stabilizing the
    # xy_state update. Set to 1.0 to always sample.
    rx_commit_threshold = parse(Float64, get(ENV, "RX_COMMIT_THRESHOLD", "1.0"))

    # Optional learning rate that tempers per-iteration evidence to prevent
    # overconfidence in early iterations.
    η = parse(Float64, get(ENV, "RX_TEMPER", "1.0"))
    (0 < η ≤ 1) || error("RX_TEMPER (η) must be in (0, 1]; got $η")

    if rx_scenario == 0
        rx_offsets = rx_offsets0(p.paths)
    elseif rx_scenario == 1
        rx_offsets = rx_offsets1(p.paths)
    else
        error("Unknown RX_SCENARIO: ", rx_scenario)
    end
    return merge(p, (; statetypes, rx_scenario, rx_commit_threshold, η, rx_offsets))
end

function init_tx_params(p)
    statetypes = (p.statetypes..., :tx)
    shuffle_tx = parse(Bool, get(ENV, "SHUFFLE_TX", "false"))

    NLKb = parse(Float64, get(ENV, "NLKB","250")) * 1000
    NMLb = parse(Float64, get(ENV, "NMLB","233")) * 1000

    σTX = parse(Float64, get(ENV, "STDDEV_TX_KW", "50")) * 1000 #convert to watts
    σNLK, σNML = σTX, σTX

    TX_range = parse(Float64, get(ENV, "TX_RANGE_KW", "500")) * 1000 #convert to watts

    σTXkw = Int(σTX/1000)
    return merge(p, (; statetypes, shuffle_tx, NLKb, NMLb, σNLK, σNML, TX_range, σTXkw))
end

function init_filter_params(p)
    split_ens_size = parse(Int, get(ENV, "SPLIT_ENS_SIZE", "-1")) # Default value means use ens_size
    if split_ens_size == -1
        split_ens_size = p.ens_size
    end
    split_itrs = parse(Int, get(ENV, "SPLIT_ITRS", "1"))
    filtertype = Symbol(get(ENV, "FILTERTYPE", "stacked")) #Options are stacked, dual, or split for use with MVIA
    return merge(p, (; split_ens_size, split_itrs, filtertype))
end

function name_scenario(scenario, parameters)
    @unpack ntimes, ens_size, ρ, statetypes, datatypes, xy_file, new_folder, 
        timeofday, pathset, modelsteps, localization_mask, krig_threshold, 
        σ_h, σ_B, h_off, b_off, estimator_name = parameters()
    scenario = scenario * "$(ntimes)itr_$(ens_size)ens_$(ρ)_$(estimator_name)"

    if h_off !=0
        scenario = scenario * "_h$(h_off)"
    end
    if b_off !=0
        intb_off = Int(b_off*100)
        scenario = scenario * "_b$(intb_off)"
    end

    if σ_h !=2
        scenario = scenario * "_sigh$(σ_h)"
    end
    if σ_B !=0.04
        intσ_B = Int(σ_B*100)
        scenario = scenario * "_sigb$(intσ_B)"
    end

    shuffle_check = false
    if :tx in statetypes
        @unpack shuffle_tx, TX_range = parameters()
        if shuffle_tx
            shuffle_check=true
        end

        if TX_range != 500*1000.0
            scenario = scenario * "_tx_constrained_$(TX_range/1000)kW"
        else
            scenario = scenario * "_tx"
        end

        scenario = scenario * "_log10"
    end
    if :rx in statetypes
        @unpack rx_scenario = parameters()
        scenario = scenario * "_rx_scen_$rx_scenario"
        η_rx = get(parameters(), :η, 1.0)
        η_rx == 1.0 || (scenario = scenario * "_eta$(η_rx)")
    end
    if :xy in statetypes
        @unpack shuffle_xy = parameters()
        if shuffle_xy
            shuffle_check=true
        end
    end
    if shuffle_check
        scenario = scenario * "_shuffle"
    end

    # Observable-set tag. Legacy names are preserved for the single-field Hy cases;
    # any other non-default combination is tagged with the full datatypes list.
    if datatypes == (:amp,)
        scenario = scenario * "_amp_only"
    elseif datatypes == (:phase,)
        scenario = scenario * "_phase_only"
    elseif datatypes != (:amp, :phase)
        scenario = scenario * "_" * join(String.(datatypes), "_")
    end

    if :tx in statetypes || :rx in statetypes
        @unpack filtertype = parameters()
        if filtertype == :split
            @unpack split_itrs, split_ens_size = parameters()
            scenario = scenario*"_split_$(split_itrs)splititrs_$(split_ens_size)splitens"
        elseif filtertype == :dual
            scenario = scenario*"_dual"
        else
            scenario = scenario*"_stacked"
        end
    end

    if xy_file != "false"
        file_t = parse(Int, get(ENV, "FILE_T","-1"))
        scenario = scenario * "_xy_file_$file_t"
        @info "Background Ionosphere from file"
    end

    epp_steps = get(parameters(), :epp_steps, 0)
    epp_steps > 0 && (scenario = scenario * "_eppsteps$(epp_steps)")

    DATALENGTH != 10 && (scenario = scenario * "_dl$(DATALENGTH)")

    scenario = scenario * "_" * timeofday*"1"*pathset

    if localization_mask == "KRIGING"
        scenario = scenario * "_K$(round(Int, 100*sqrt(krig_threshold)))"
    else
        scenario = scenario * "_" * localization_mask[1]
    end

    if modelsteps[1].dr != 200 * 1e3
        scenario = scenario*"_$(Int(modelsteps[1].dr /1e3))dr"
    end

    if parse(Bool, get(ENV, "NOMINAL_NOISE", "true"))
        scenario = scenario * "_nom_noise"
    else
        scenario = scenario * "_char_noise"
    end

    @info "Scenario: "*scenario
    return scenario
end

function rx_offsets0(paths)
    return [0.0 for _ in paths]
end

function rx_offsets1(paths)
    offsets = Float64[]
    for l in 0:length(paths)-1
        push!(offsets, mod(l, 4))
    end
    offsets
end

function window_start(x::Int, i::Int, w::Int)
    @assert 1 ≤ i ≤ x "Index i out of bounds"
    @assert 1 ≤ w ≤ x "Window width w invalid"

    half = (w - 1) ÷ 2
    start = i - half

    # Clamp to valid range while preserving window width
    start = max(1, min(start, x - w + 1))

    return start
end


"""
    centered_window(i, split_itrs, ntimes) → UnitRange{Int}
 
Return a range of exactly `split_itrs` observation indices centered on `i`,
clamped to `[1, ntimes]`.  At the boundaries the window is **shifted** (not
truncated) so it always contains exactly `split_itrs` steps.
 
# Examples
```julia
centered_window(5,  5, 20)   # → 3:7   (symmetric)
centered_window(1,  5, 20)   # → 1:5   (shifted right at left boundary)
centered_window(20, 5, 20)   # → 16:20 (shifted left at right boundary)
centered_window(3,  7, 20)   # → 1:7   (left-edge shift)
```
"""
function centered_window(i::Int, split_itrs::Int, ntimes::Int)
    half = split_itrs ÷ 2
    lo   = i - half
    hi   = lo + split_itrs - 1
 
    # Shift window to remain inside [1, ntimes]
    if lo < 1
        lo = 1
        hi = split_itrs
    elseif hi > ntimes
        hi = ntimes
        lo = ntimes - split_itrs + 1
    end
 
    # Hard clamp in case ntimes < split_itrs
    lo = max(lo, 1)
    hi = min(hi, ntimes)
 
    return lo:hi
end

"""
    first_t_with_agreement(A::KeyedArray, frac; atol=0.0)

Return the first `t` key such that for every path, at least `frac`
(0–1) of ensemble values at that t are identical.

If none exists, return `nothing`.

`atol` allows approximate matching for floating-point values.
"""
function first_t_with_agreement(A, frac; atol=0.0)
    data = parent(A)
    npath, nens, nt = size(data)

    tkeys = axiskeys(A, :t)

    frac = float(frac)  # allow Int input like 1

    # maximum multiplicity fraction in vector v
    function agreement_fraction(v)
        counts = Dict{Float64,Int}()
        best = 0

        @inbounds for x in v
            key = atol == 0 ? x : round(x / atol) * atol
            c = get!(counts, key, 0) + 1
            counts[key] = c
            best = max(best, c)
        end

        return best / length(v)
    end

    @inbounds for ti in 1:nt
        for p in 1:npath
            v = @view data[p, :, ti]

            if agreement_fraction(v) < frac
                @goto next_t
            end
        end

        return tkeys[ti]

        @label next_t
    end

    return nothing
end